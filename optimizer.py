"""
optimizer.py
Genera candidatos de nodo troncal a partir de máximos locales del DEM,
calcula el grafo de visibilidad (line-of-sight) entre ellos y sobre una rejilla
de cobertura del territorio, y selecciona el subconjunto de nodos que:
  1) cubre el % de territorio objetivo, y
  2) da a cada nodo seleccionado >= MIN_NEIGHBORS vecinos visibles (redundancia).
"""

import numpy as np
from scipy.ndimage import maximum_filter
from propagation import line_of_sight_check


def find_ridge_candidates(dem, transform, min_prominence_m=15, neighborhood_px=5, max_candidates=60):
    """
    Encuentra máximos locales del DEM (picos/crestas) como candidatos naturales
    para nodos troncales -- altura = alcance en LoRa.
    """
    local_max = maximum_filter(dem, size=neighborhood_px)
    is_peak = (dem == local_max)
    rows, cols = np.where(is_peak)
    elevs = dem[rows, cols]

    order = np.argsort(-elevs)
    rows, cols, elevs = rows[order], cols[order], elevs[order]

    # filtra por prominencia mínima respecto al entorno inmediato para descartar ruido del DEM
    keep_rows, keep_cols, keep_elevs = [], [], []
    for r, c, e in zip(rows, cols, elevs):
        r0, r1 = max(0, r - neighborhood_px), min(dem.shape[0], r + neighborhood_px + 1)
        c0, c1 = max(0, c - neighborhood_px), min(dem.shape[1], c + neighborhood_px + 1)
        local_patch = dem[r0:r1, c0:c1]
        if e - np.mean(local_patch) >= min_prominence_m:
            keep_rows.append(r)
            keep_cols.append(c)
            keep_elevs.append(e)
        if len(keep_rows) >= max_candidates * 3:
            break

    keep_rows, keep_cols, keep_elevs = np.array(keep_rows), np.array(keep_cols), np.array(keep_elevs)

    # de-duplicar candidatos demasiado próximos entre sí (mismo cerro detectado varias veces)
    xs, ys = [], []
    for r, c in zip(keep_rows, keep_cols):
        x, y = transform * (c, r)
        xs.append(x); ys.append(y)
    xs, ys = np.array(xs), np.array(ys)

    selected = []
    min_sep_m = 800
    for i in range(len(xs)):
        too_close = False
        for j in selected:
            if np.hypot(xs[i] - xs[j], ys[i] - ys[j]) < min_sep_m:
                too_close = True
                break
        if not too_close:
            selected.append(i)
        if len(selected) >= max_candidates:
            break

    return [{'row': int(keep_rows[i]), 'col': int(keep_cols[i]),
             'x': float(xs[i]), 'y': float(ys[i]), 'elev_m': float(keep_elevs[i])}
            for i in selected]


def build_coverage_grid(dem, transform, aoi_mask=None, spacing_px=6):
    """Rejilla de puntos de prueba de cobertura sobre el territorio (subsample para rendimiento)."""
    rows = np.arange(0, dem.shape[0], spacing_px)
    cols = np.arange(0, dem.shape[1], spacing_px)
    pts = []
    for r in rows:
        for c in cols:
            if aoi_mask is not None and not aoi_mask[r, c]:
                continue
            x, y = transform * (c, r)
            pts.append({'row': int(r), 'col': int(c), 'x': x, 'y': y, 'elev_m': float(dem[r, c])})
    return pts


def visibility_matrix(dem, transform, points_a, points_b, h_a=15.0, h_b=3.0,
                       freq_hz=868e6, fresnel_frac=0.6, max_range_m=15000, n_samples=80):
    """
    Matriz booleana de visibilidad (LOS con Fresnel) entre dos conjuntos de puntos.
    points_a = candidatos a nodo (altura de mástil h_a)
    points_b = candidatos u objetivos de cobertura (altura de recepción h_b)
    """
    n_a, n_b = len(points_a), len(points_b)
    vis = np.zeros((n_a, n_b), dtype=bool)
    for i, pa in enumerate(points_a):
        for j, pb in enumerate(points_b):
            if points_a is points_b and i == j:
                vis[i, j] = True
                continue
            dist = np.hypot(pa['x'] - pb['x'], pa['y'] - pb['y'])
            if dist > max_range_m or dist < 1:
                continue
            result = line_of_sight_check(dem, transform, (pa['x'], pa['y']), (pb['x'], pb['y']),
                                          h_a, h_b, freq_hz, fresnel_frac, n_samples)
            vis[i, j] = result['clear']
    return vis


def greedy_select_with_redundancy(vis_coverage, vis_intercandidate, min_neighbors=3,
                                   target_coverage_frac=0.95, max_nodes=40):
    """
    Selección greedy de nodos troncales:
      - en cada paso añade el candidato que cubre más puntos de rejilla aún no cubiertos
      - al final, fuerza min_neighbors de redundancia entre nodos seleccionados añadiendo
        nodos puente donde haga falta
    """
    n_candidates, n_grid = vis_coverage.shape
    covered = np.zeros(n_grid, dtype=bool)
    selected = []
    remaining = set(range(n_candidates))

    while remaining and covered.sum() < target_coverage_frac * n_grid and len(selected) < max_nodes:
        best_idx, best_gain = None, -1
        for idx in remaining:
            gain = np.sum(vis_coverage[idx] & ~covered)
            if gain > best_gain:
                best_gain = gain
                best_idx = idx
        if best_gain <= 0:
            break
        selected.append(best_idx)
        covered |= vis_coverage[best_idx]
        remaining.discard(best_idx)

    # segunda pasada: garantizar redundancia (>= min_neighbors nodos troncales visibles entre sí)
    added_for_redundancy = []
    for _ in range(max_nodes - len(selected)):
        deficient = []
        for s in selected:
            neighbor_count = sum(1 for t in selected if t != s and vis_intercandidate[s, t])
            if neighbor_count < min_neighbors:
                deficient.append(s)
        if not deficient:
            break
        # busca el candidato no seleccionado que más nodos deficientes conecta
        best_idx, best_score = None, -1
        for idx in remaining:
            score = sum(1 for s in deficient if vis_intercandidate[idx, s])
            if score > best_score:
                best_score = score
                best_idx = idx
        if best_idx is None or best_score <= 0:
            break
        selected.append(best_idx)
        added_for_redundancy.append(best_idx)
        remaining.discard(best_idx)
        covered |= vis_coverage[best_idx]

    coverage_frac = covered.sum() / n_grid
    return {
        'selected_idx': selected,
        'added_for_redundancy_idx': added_for_redundancy,
        'coverage_frac': float(coverage_frac),
        'covered_mask': covered,
    }
