"""Independent check of the D8 flow-accumulation field (P1 in CROSS_REVIEW_ISSUES.md).

This script deliberately does NOT import the pipeline. It re-implements only the two
steps under suspicion -- priority-flood depression filling and D8 steepest-descent
routing -- so the result is independent of the pipeline's own bookkeeping.

Reports, on the DEM the pipeline actually reads:
  1. how many cells are "stuck" (no strictly lower neighbour after filling)
  2. statistics of the unit-count D8 accumulation field
  3. the implied runoff scale, to compare against the pipeline's discharge maximum

Run from the repository root:  python CODE_script_verify_accumulation.py
"""
from __future__ import annotations

import heapq
from pathlib import Path

import numpy as np
import rasterio

HERE = Path(__file__).resolve().parent
DEM_CANDIDATES = [
    "INPUT_dem_fuzhou-srtm30m-utm50n.tif",
    "input/dem.tif",
    "DATA_DEM_fuzhou-srtm30m-utm50n.tif",
]

# Config values taken from CODE_sffs_config.yml + the rainfall construction in the pipeline.
RAIN_MODE_MM_H = 50.0
RAIN_GAIN = 2.0
EVENT_SECONDS = 3600.0

OFFSETS = ((-1, 0), (1, 0), (0, -1), (0, 1),
           (-1, -1), (-1, 1), (1, -1), (1, 1))


def priority_flood(dem: np.ndarray) -> np.ndarray:
    """Minimal priority-flood depression fill (same algorithm as the pipeline)."""
    rows, cols = dem.shape
    filled = dem.copy()
    nodata = np.isnan(filled)
    processed = np.zeros_like(filled, dtype=bool)
    pq: list[tuple[float, int, int]] = []

    for i in range(rows):
        for j in range(cols):
            if nodata[i, j]:
                processed[i, j] = True
                continue
            if i == 0 or j == 0 or i == rows - 1 or j == cols - 1:
                heapq.heappush(pq, (filled[i, j], i, j))
                processed[i, j] = True

    while pq:
        elev, i, j = heapq.heappop(pq)
        for di, dj in OFFSETS:
            ni, nj = i + di, j + dj
            if 0 <= ni < rows and 0 <= nj < cols and not processed[ni, nj]:
                processed[ni, nj] = True
                new_elev = max(elev, filled[ni, nj])
                filled[ni, nj] = new_elev
                heapq.heappush(pq, (new_elev, ni, nj))
    return filled


def d8_downstream(dem: np.ndarray, mask: np.ndarray, dx: float) -> tuple[np.ndarray, np.ndarray]:
    """Steepest-descent neighbour per cell. Returns (down_i, down_j), -1 where none."""
    rows, cols = dem.shape
    down_i = np.full((rows, cols), -1, dtype=np.int64)
    down_j = np.full((rows, cols), -1, dtype=np.int64)
    diag = dx * np.sqrt(2.0)

    for i in range(rows):
        for j in range(cols):
            if not mask[i, j]:
                continue
            zc = dem[i, j]
            best = 0.0
            for di, dj in OFFSETS:
                ni, nj = i + di, j + dj
                if not (0 <= ni < rows and 0 <= nj < cols) or not mask[ni, nj]:
                    continue
                dz = zc - dem[ni, nj]
                if dz <= 0.0:  # strictly lower required, as in the pipeline
                    continue
                dist = dx if (di == 0 or dj == 0) else diag
                s = dz / dist
                if s > best:
                    best = s
                    down_i[i, j], down_j[i, j] = ni, nj
    return down_i, down_j


def accumulate(source: np.ndarray, dem: np.ndarray, mask: np.ndarray,
               down_i: np.ndarray, down_j: np.ndarray) -> np.ndarray:
    """Descending-elevation D8 accumulation, matching the pipeline's approach."""
    accum = np.array(source, dtype=np.float64)
    rows, cols = dem.shape
    order = np.argsort(dem.ravel())[::-1]
    for flat in order:
        i, j = divmod(int(flat), cols)
        if not mask[i, j]:
            continue
        ni, nj = down_i[i, j], down_j[i, j]
        if ni >= 0:
            accum[ni, nj] += accum[i, j]
    return accum


def main() -> None:
    dem_path = next((HERE / c for c in DEM_CANDIDATES if (HERE / c).is_file()), None)
    if dem_path is None:
        raise SystemExit(f"No DEM found among {DEM_CANDIDATES}")
    print(f"DEM: {dem_path.name}")

    with rasterio.open(dem_path) as src:
        raw = src.read(1).astype(np.float64)
        dx = abs(src.transform.a)
        nodata = src.nodata
        if nodata is not None:
            raw[raw == nodata] = np.nan

    raw[raw < 0.0] = np.nan  # pipeline masks sub-sea cells (min_dem_elevation: 0.0)
    mask = np.isfinite(raw)
    n_valid = int(mask.sum())
    print(f"grid {raw.shape[1]} x {raw.shape[0]} @ {dx:.1f} m | valid cells {n_valid} | masked {raw.size - n_valid}")

    # ---- before filling ------------------------------------------------------
    d0i, d0j = d8_downstream(np.nan_to_num(raw, nan=-1e9), mask, dx)
    stuck_raw = int(np.sum(mask & (d0i < 0)))
    print(f"\n[before filling] cells with no strictly lower neighbour: {stuck_raw} "
          f"({100.0 * stuck_raw / n_valid:.2f} % of valid)")

    # ---- after priority-flood filling ---------------------------------------
    filled = priority_flood(np.where(mask, raw, np.nan))
    d1i, d1j = d8_downstream(np.nan_to_num(filled, nan=-1e9), mask, dx)
    stuck_fill = int(np.sum(mask & (d1i < 0)))

    # cells raised by the fill, and cells now sitting exactly level with a neighbour
    raised = mask & (filled > raw + 1e-9)
    flat_eq = np.zeros_like(mask)
    fz = np.where(mask, filled, np.nan)
    for di, dj in OFFSETS:
        shifted = np.full_like(fz, np.inf)
        si = slice(max(0, di), raw.shape[0] + min(0, di))
        sj = slice(max(0, dj), raw.shape[1] + min(0, dj))
        ti = slice(max(0, -di), raw.shape[0] + min(0, -di))
        tj = slice(max(0, -dj), raw.shape[1] + min(0, -dj))
        shifted[ti, tj] = fz[si, sj]
        flat_eq |= mask & np.isfinite(shifted) & (np.abs(fz - shifted) < 1e-9)

    print(f"[after filling ] cells with no strictly lower neighbour: {stuck_fill} "
          f"({100.0 * stuck_fill / n_valid:.2f} % of valid)")
    print(f"                 cells raised by the fill: {int(raised.sum())}")
    print(f"                 cells exactly level with a neighbour: {int(flat_eq.sum())}")
    print(f"                 of those, stuck (cannot route): {int((flat_eq & (d1i < 0) & mask).sum())}")

    # ---- accumulation scale --------------------------------------------------
    unit = np.where(mask, 1.0, 0.0)
    acc_cells = accumulate(unit, np.nan_to_num(filled, nan=-1e9), mask, d1i, d1j)

    rain_m_s = RAIN_MODE_MM_H * RAIN_GAIN / 1000.0 / 3600.0
    cell_area = dx * dx
    source = np.where(mask, rain_m_s * cell_area, 0.0)
    acc_q = accumulate(source, np.nan_to_num(filled, nan=-1e9), mask, d1i, d1j)

    valid_acc = acc_cells[mask]
    total_runoff = rain_m_s * cell_area * n_valid

    print("\n--- unit-count D8 accumulation (upstream cells per cell) ---")
    for p in (50, 90, 95, 99, 99.9, 100):
        print(f"  p{p:<5}: {np.percentile(valid_acc, p):10.1f}")
    print(f"  cells with zero upstream contribution: {int(np.sum(valid_acc == 1.0))} "
          f"({100.0 * np.sum(valid_acc == 1.0) / n_valid:.1f} % of valid)")

    print("\n--- runoff scale ---")
    print(f"  runoff generated across domain : {total_runoff:12.2f} m3/s")
    print(f"  max accumulated discharge      : {acc_q[mask].max():12.2f} m3/s "
          f"({100.0 * acc_q[mask].max() / total_runoff:.3f} % of domain runoff)")
    print(f"  runoff per cell                : {source[mask].max():12.4f} m3/s")
    print(f"  max upstream cell count        : {valid_acc.max():12.0f} cells "
          f"({100.0 * valid_acc.max() / n_valid:.3f} % of domain)")

    # ---- what a minimum elevation increment would change ---------------------
    print("\n--- contrast: same routing on the RAW (unfilled) DEM ---")
    unit_raw = np.where(mask, 1.0, 0.0)
    acc_raw = accumulate(unit_raw, np.nan_to_num(raw, nan=-1e9), mask, d0i, d0j)
    print(f"  max upstream cell count (raw)  : {acc_raw[mask].max():12.0f} cells "
          f"({100.0 * acc_raw[mask].max() / n_valid:.3f} % of domain)")


if __name__ == "__main__":
    main()
