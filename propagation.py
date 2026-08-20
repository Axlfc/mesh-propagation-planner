"""
propagation.py
Física de propagación LoRa 868MHz sobre terreno real (DEM).
Line-of-sight con curvatura terrestre + despeje de zona de Fresnel (regla del 60%).
"""

import numpy as np

C = 299_792_458.0  # m/s
EARTH_R_EFFECTIVE = 8_495_000.0  # radio terrestre efectivo (k=4/3) en metros, corrige refracción atmosférica


def fresnel_radius(d1_m: float, d2_m: float, freq_hz: float) -> float:
    """Radio de la 1a zona de Fresnel (m) en el punto situado a d1 del emisor / d2 del receptor."""
    d1_km, d2_km = d1_m / 1000.0, d2_m / 1000.0
    wavelength = C / freq_hz
    total_d_km = d1_km + d2_km
    if total_d_km <= 0:
        return 0.0
    return np.sqrt(wavelength * d1_m * d2_m / (d1_m + d2_m))


def earth_curvature_drop(dist_from_point_m: float, total_dist_m: float) -> float:
    """Caída aparente (m) por curvatura terrestre en un punto intermedio del enlace."""
    d2 = total_dist_m - dist_from_point_m
    return (dist_from_point_m * d2) / (2 * EARTH_R_EFFECTIVE)


def free_space_path_loss_db(dist_m: float, freq_hz: float) -> float:
    if dist_m <= 0:
        return 0.0
    return 20 * np.log10(dist_m) + 20 * np.log10(freq_hz) - 147.55


def sample_profile(dem, transform, inv_transform, p1_xy, p2_xy, n_samples=200):
    """
    Muestrea la elevación del DEM a lo largo de la línea recta p1->p2 (coords del CRS del raster).
    Devuelve (distancias_m, elevaciones_m).
    """
    x1, y1 = p1_xy
    x2, y2 = p2_xy
    dist_total = np.hypot(x2 - x1, y2 - y1)
    ts = np.linspace(0, 1, n_samples)
    xs = x1 + ts * (x2 - x1)
    ys = y1 + ts * (y2 - y1)

    rows, cols = [], []
    for x, y in zip(xs, ys):
        col, row = ~transform * (x, y) if inv_transform is None else inv_transform * (x, y)
        rows.append(row)
        cols.append(col)
    rows = np.clip(np.array(rows), 0, dem.shape[0] - 1)
    cols = np.clip(np.array(cols), 0, dem.shape[1] - 1)

    r0 = np.floor(rows).astype(int)
    c0 = np.floor(cols).astype(int)
    r1 = np.clip(r0 + 1, 0, dem.shape[0] - 1)
    c1 = np.clip(c0 + 1, 0, dem.shape[1] - 1)
    fr = rows - r0
    fc = cols - c0

    elev = (dem[r0, c0] * (1 - fr) * (1 - fc) +
            dem[r0, c1] * (1 - fr) * fc +
            dem[r1, c0] * fr * (1 - fc) +
            dem[r1, c1] * fr * fc)

    dists = ts * dist_total
    return dists, elev


def line_of_sight_check(dem, transform, p1_xy, p2_xy, h1_agl, h2_agl,
                         freq_hz=868e6, fresnel_clearance_frac=0.6, n_samples=200):
    """
    Comprueba si hay línea de vista con despeje de Fresnel entre dos puntos.

    p1_xy, p2_xy: coordenadas (x,y) en el CRS del raster (normalmente UTM, metros)
    h1_agl, h2_agl: altura de antena sobre el suelo (m) en cada extremo
    fresnel_clearance_frac: fracción mínima de la 1a zona de Fresnel que debe quedar libre (0.6 = regla estándar)

    Devuelve dict: {'clear': bool, 'margin_m': float (mínimo despeje, negativo = obstruido),
                     'distance_m': float, 'fspl_db': float}
    """
    inv_transform = ~transform
    dists, elev = sample_profile(dem, transform, inv_transform, p1_xy, p2_xy, n_samples)
    dist_total = dists[-1]
    if dist_total < 1:
        return {'clear': True, 'margin_m': 999, 'distance_m': dist_total, 'fspl_db': 0}

    elev1 = elev[0] + h1_agl
    elev2 = elev[-1] + h2_agl

    # línea de visión directa (altura de la línea recta entre antenas en cada punto)
    los_height = elev1 + (elev2 - elev1) * (dists / dist_total)

    # corrección por curvatura terrestre (resta altura efectiva del terreno)
    curvature_drop = np.array([earth_curvature_drop(d, dist_total) for d in dists])
    terrain_effective = elev - curvature_drop

    # despeje disponible en cada punto del perfil
    clearance = los_height - terrain_effective

    # radio de Fresnel requerido en cada punto
    fresnel_r = np.array([fresnel_radius(d, dist_total - d, freq_hz) for d in dists])
    required_clearance = fresnel_clearance_frac * fresnel_r

    margin = clearance - required_clearance
    min_margin = float(np.min(margin[1:-1])) if len(margin) > 2 else float(np.min(margin))

    return {
        'clear': min_margin >= 0,
        'margin_m': min_margin,
        'distance_m': float(dist_total),
        'fspl_db': free_space_path_loss_db(dist_total, freq_hz),
    }
