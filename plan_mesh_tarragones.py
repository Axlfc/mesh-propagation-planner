#!/usr/bin/env python3
"""
plan_mesh_tarragones.py
============================================================
Planificador de nodos troncales para red Meshtastic de emergencia
en el Tarragonès (868 MHz EU).

USO CON DATOS REALES (recomendado):
    python3 plan_mesh_tarragones.py --dem ruta/al/dem_tarragones.tif

USO DE PRUEBA (terreno sintético, para validar que el pipeline funciona
sin necesitar aún el DEM real):
    python3 plan_mesh_tarragones.py --synthetic

DE DÓNDE SACAR EL DEM REAL (por orden de preferencia):
  1. ICGC (Institut Cartogràfic i Geològic de Catalunya) - MET 2m o 5m,
     resolución muy superior a SRTM, es EL dato correcto para esto:
     https://www.icgc.cat/Administracio-i-empresa/Descarregues/Elevacions
     -> "Model d'elevacions del terreny" ámbito Tarragonès, formato GeoTIFF/ESRI ASCII.
     Es gratuito, licencia CC-BY 4.0.
  2. Alternativa global si el ICGC no está disponible: Copernicus GLO-30 DEM
     (30m, mejor que SRTM clásico) vía OpenTopography: https://opentopography.org
  3. Recorta al bounding box de la comarca del Tarragonès antes de usarlo aquí
     (gdalwarp -te / rasterio.mask) para que el script no procese toda Catalunya.

Este script NO descarga el DEM por ti: hazlo desde tu máquina (este sandbox
no tiene salida de red hacia ICGC/OpenTopography), coloca el .tif localmente
y pásalo con --dem.
============================================================
"""

import argparse
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LightSource

from optimizer import find_ridge_candidates, build_coverage_grid, visibility_matrix, greedy_select_with_redundancy

FREQ_HZ = 868e6           # banda EU868, Meshtastic/LoRa Europa
MAST_HEIGHT_TRUNK = 15.0  # m -- altura de antena en nodo troncal (mástil/torre)
RX_HEIGHT_TEST = 3.0      # m -- altura de referencia para comprobar cobertura (nodo edge típico)
FRESNEL_CLEARANCE = 0.6   # regla estándar: 60% de la 1a zona de Fresnel debe quedar despejada
MAX_RANGE_M = 15000       # límite razonable de enlace troncal LoRa SF alto + antena de ganancia
MIN_NEIGHBORS = 3         # redundancia objetivo: cada nodo troncal debe ver >=3 nodos vecinos
TARGET_COVERAGE = 0.95


def load_real_dem(path):
    import rasterio
    with rasterio.open(path) as src:
        dem = src.read(1).astype(np.float64)
        transform = src.transform
        crs = src.crs
        nodata = src.nodata
        if nodata is not None:
            dem[dem == nodata] = np.nanmin(dem[dem != nodata])
    print(f"[DEM real] {path} | shape={dem.shape} | CRS={crs} | "
          f"elev min/max = {dem.min():.0f}/{dem.max():.0f} m")
    return dem, transform


def make_synthetic_tarragones_dem(size=300, cell_m=100):
    """
    Terreno sintético SOLO para validar el pipeline sin el DEM real.
    Aproxima muy groseramente la geografía real del Tarragonès: llano costero
    al sur/este, relieve creciente hacia el interior/noroeste (zona Mussara/Prades),
    para que el algoritmo tenga picos y valles con los que trabajar.
    NO USAR PARA DECISIONES REALES DE UBICACIÓN.
    """
    rng = np.random.default_rng(42)
    y, x = np.mgrid[0:size, 0:size]
    # gradiente base: sube hacia esquina superior-izquierda (interior/Prades)
    base = (size - x) * 0.9 + (size - y) * 0.5
    base = base / base.max() * 500

    # varios "picos" tipo sierra de Prades / Mussara
    peaks_xy = [(60, 50, 480), (90, 30, 620), (40, 90, 350), (150, 40, 400),
                (200, 100, 250), (250, 60, 300), (110, 150, 380)]
    terrain = base.copy()
    for px, py, height in peaks_xy:
        d2 = (x - px) ** 2 + (y - py) ** 2
        terrain += height * np.exp(-d2 / (2 * 25 ** 2))

    # llano costero (sur-este) se aplana
    coastal_mask = (x + y) > size * 1.1
    terrain[coastal_mask] *= 0.15

    # ruido de rugosidad
    terrain += rng.normal(0, 8, size=(size, size))
    terrain = np.clip(terrain, 0, None)

    import rasterio
    from rasterio.transform import from_origin
    # origen arbitrario en UTM 31N (zona real de Tarragona), celda = cell_m metros
    transform = from_origin(340000, 4560000, cell_m, cell_m)
    print(f"[DEM SINTÉTICO -- SOLO PRUEBA] shape={terrain.shape}, celda={cell_m}m, "
          f"elev min/max={terrain.min():.0f}/{terrain.max():.0f}m")
    return terrain, transform


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--dem', type=str, default=None, help='Ruta a GeoTIFF DEM real')
    ap.add_argument('--synthetic', action='store_true', help='Usa terreno sintético de prueba')
    ap.add_argument('--out-prefix', type=str, default='/home/claude/mesh_planner/output/tarragones_mesh')
    args = ap.parse_args()

    import os
    os.makedirs(os.path.dirname(args.out_prefix), exist_ok=True)

    if args.dem:
        dem, transform = load_real_dem(args.dem)
    elif args.synthetic:
        dem, transform = make_synthetic_tarragones_dem()
    else:
        raise SystemExit("Especifica --dem <archivo.tif> (real) o --synthetic (prueba). Ver --help.")

    print("\n1) Buscando candidatos a nodo troncal (máximos locales del DEM)...")
    candidates = find_ridge_candidates(dem, transform, min_prominence_m=15,
                                        neighborhood_px=5, max_candidates=40)
    print(f"   {len(candidates)} candidatos encontrados.")

    print("2) Generando rejilla de cobertura sobre el territorio...")
    grid = build_coverage_grid(dem, transform, spacing_px=6)
    print(f"   {len(grid)} puntos de rejilla de prueba.")

    print("3) Calculando visibilidad candidato -> rejilla (esto es lo que tarda)...")
    vis_cov = visibility_matrix(dem, transform, candidates, grid,
                                 h_a=MAST_HEIGHT_TRUNK, h_b=RX_HEIGHT_TEST,
                                 freq_hz=FREQ_HZ, fresnel_frac=FRESNEL_CLEARANCE,
                                 max_range_m=MAX_RANGE_M, n_samples=60)

    print("4) Calculando visibilidad candidato <-> candidato (para redundancia)...")
    vis_inter = visibility_matrix(dem, transform, candidates, candidates,
                                   h_a=MAST_HEIGHT_TRUNK, h_b=MAST_HEIGHT_TRUNK,
                                   freq_hz=FREQ_HZ, fresnel_frac=FRESNEL_CLEARANCE,
                                   max_range_m=MAX_RANGE_M, n_samples=60)

    print("5) Selección greedy con redundancia...")
    result = greedy_select_with_redundancy(vis_cov, vis_inter, min_neighbors=MIN_NEIGHBORS,
                                            target_coverage_frac=TARGET_COVERAGE, max_nodes=40)

    selected = result['selected_idx']
    print(f"\n=== RESULTADO ===")
    print(f"Nodos troncales seleccionados: {len(selected)}")
    print(f"Cobertura de la rejilla de territorio: {result['coverage_frac']*100:.1f}%")
    print(f"Nodos añadidos solo por redundancia (no por cobertura): {len(result['added_for_redundancy_idx'])}")

    # --- salida CSV con coordenadas ---
    import rasterio
    from rasterio.warp import transform as warp_transform
    src_crs = 'EPSG:25831'  # UTM 31N ETRS89, el CRS típico del ICGC para Catalunya
    rows_out = []
    for rank, idx in enumerate(selected):
        c = candidates[idx]
        lon, lat = warp_transform(src_crs, 'EPSG:4326', [c['x']], [c['y']])
        neighbor_count = sum(1 for j in selected if j != idx and vis_inter[idx, j])
        rows_out.append({
            'id': f'TRUNK-{rank+1:02d}',
            'lat': round(lat[0], 6),
            'lon': round(lon[0], 6),
            'elev_m': round(c['elev_m'], 1),
            'x_utm31n': round(c['x'], 1),
            'y_utm31n': round(c['y'], 1),
            'vecinos_visibles': neighbor_count,
            'añadido_por_redundancia': idx in result['added_for_redundancy_idx'],
        })

    csv_path = args.out_prefix + '_nodos.csv'
    with open(csv_path, 'w') as f:
        f.write("id,lat,lon,elev_m,x_utm31n,y_utm31n,vecinos_visibles,añadido_por_redundancia\n")
        for r in rows_out:
            f.write(f"{r['id']},{r['lat']},{r['lon']},{r['elev_m']},{r['x_utm31n']},"
                    f"{r['y_utm31n']},{r['vecinos_visibles']},{r['añadido_por_redundancia']}\n")
    print(f"\nCSV de nodos -> {csv_path}")

    json_path = args.out_prefix + '_resultado.json'
    with open(json_path, 'w') as f:
        json.dump({
            'n_nodos_troncales': len(selected),
            'cobertura_pct': round(result['coverage_frac'] * 100, 1),
            'min_vecinos_objetivo': MIN_NEIGHBORS,
            'freq_mhz': FREQ_HZ / 1e6,
            'nodos': rows_out,
        }, f, indent=2, ensure_ascii=False)
    print(f"JSON de resultado -> {json_path}")

    # --- mapa ---
    fig, ax = plt.subplots(figsize=(10, 9))
    ls = LightSource(azdeg=315, altdeg=45)
    hillshade = ls.hillshade(dem, vert_exag=1.5)
    ax.imshow(hillshade, cmap='gray', alpha=0.7)
    ax.imshow(dem, cmap='terrain', alpha=0.35)

    grid_rows = [g['row'] for g in grid]
    grid_cols = [g['col'] for g in grid]
    covered_mask = result['covered_mask']
    ax.scatter(np.array(grid_cols)[covered_mask], np.array(grid_rows)[covered_mask],
                s=3, c='#2ecc71', alpha=0.4, label='Cobertura')
    ax.scatter(np.array(grid_cols)[~covered_mask], np.array(grid_rows)[~covered_mask],
                s=3, c='#e74c3c', alpha=0.5, label='Sin cobertura')

    for rank, idx in enumerate(selected):
        c = candidates[idx]
        is_redundancy = idx in result['added_for_redundancy_idx']
        ax.scatter(c['col'], c['row'], s=180, marker='^',
                    c='#f39c12' if is_redundancy else '#2c3e50',
                    edgecolors='white', linewidths=1.5, zorder=5)
        ax.annotate(f"T{rank+1}", (c['col'], c['row']), textcoords="offset points",
                     xytext=(6, 6), fontsize=9, fontweight='bold', color='#2c3e50')

    ax.set_title(f"Nodos troncales Meshtastic 868MHz -- Tarragonès\n"
                 f"{len(selected)} nodos | cobertura {result['coverage_frac']*100:.1f}% | "
                 f"redundancia objetivo ≥{MIN_NEIGHBORS} vecinos")
    ax.legend(loc='lower right', fontsize=8)
    ax.set_xticks([]); ax.set_yticks([])
    plt.tight_layout()
    map_path = args.out_prefix + '_mapa.png'
    plt.savefig(map_path, dpi=150)
    print(f"Mapa -> {map_path}")


if __name__ == '__main__':
    main()
