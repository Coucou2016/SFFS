"""Quantify blob/patch patterns in SFFS flow_height vs drivers."""
from __future__ import annotations

import pathlib
import sys

import numpy as np
import rasterio
from scipy import ndimage
from scipy.ndimage import uniform_filter, median_filter

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

OUT = ROOT / "output"
INPUT = ROOT / "input"


def morans_i(x: np.ndarray, mask: np.ndarray) -> float:
    """Global Moran's I on valid cells (queen contiguity weights)."""
    vals = x[mask].astype(np.float64)
    if vals.size < 20:
        return float("nan")
    n = vals.size
    mean = vals.mean()
    z = vals - mean
    var = np.sum(z ** 2)
    if var < 1e-20:
        return 0.0
    rows, cols = x.shape
    w_sum = 0.0
    num = 0.0
    for i in range(rows):
        for j in range(cols):
            if not mask[i, j]:
                continue
            zi = x[i, j] - mean
            for di, dj in ((-1, 0), (1, 0), (0, -1), (0, 1)):
                ni, nj = i + di, j + dj
                if 0 <= ni < rows and 0 <= nj < cols and mask[ni, nj]:
                    zj = x[ni, nj] - mean
                    num += zi * zj
                    w_sum += 1.0
    if w_sum < 1:
        return float("nan")
    return (n / w_sum) * (num / var)


def connected_stats(h: np.ndarray, mask: np.ndarray, thresh_pct: float = 50) -> dict:
    valid = h[mask & np.isfinite(h) & (h > 0)]
    if valid.size == 0:
        return {"n_components": 0, "mean_area": 0, "max_area": 0}
    thr = np.percentile(valid, thresh_pct)
    binary = (h >= thr) & mask
    labeled, n = ndimage.label(binary)
    if n == 0:
        return {"n_components": 0, "mean_area": 0, "max_area": 0}
    sizes = ndimage.sum(binary, labeled, range(1, n + 1))
    return {
        "n_components": int(n),
        "mean_area": float(np.mean(sizes)),
        "max_area": float(np.max(sizes)),
        "median_area": float(np.median(sizes)),
    }


def speckle_index(h: np.ndarray, mask: np.ndarray) -> float:
    """Fraction of high cells removed by median-3 vs original."""
    hm = np.where(mask, h, 0)
    med = median_filter(hm, size=3, mode="nearest")
    orig = (hm > 0) & mask
    if orig.sum() == 0:
        return 0.0
    changed = orig & (np.abs(hm - med) > 0.02 * np.maximum(hm, 1e-6))
    return float(changed.sum() / orig.sum())


def grid_artifact_corr(h: np.ndarray, mask: np.ndarray, dx: float) -> float:
    """Correlation of h with checkerboard at 30 m (row+col parity)."""
    rows, cols = h.shape
    yy, xx = np.mgrid[0:rows, 0:cols]
    checker = ((yy + xx) % 2).astype(np.float64)
    v = h[mask & np.isfinite(h)]
    c = checker[mask & np.isfinite(h)]
    if v.size < 10:
        return float("nan")
    return float(np.corrcoef(v, c)[0, 1])


def rain_correlation(h: np.ndarray, rain: np.ndarray, mask: np.ndarray) -> float:
    v = h[mask & np.isfinite(h) & (h > 0)]
    r = rain[mask & np.isfinite(h) & (h > 0)]
    if v.size < 10:
        return float("nan")
    return float(np.corrcoef(v, r)[0, 1])


def analyze(label: str) -> dict:
    with rasterio.open(OUT / "flow_height.tif") as ds:
        h = ds.read(1).astype(np.float64)
        h[h <= -9998] = np.nan
        dx = abs(ds.transform.a)
    with rasterio.open(INPUT / "dem.tif") as ds:
        dem = ds.read(1).astype(np.float64)
        dem[dem <= -9998] = np.nan
    rain = None
    rp = INPUT / "rainfall.tif"
    if rp.exists():
        with rasterio.open(rp) as ds:
            rain = ds.read(1).astype(np.float64)
    q = None
    if (OUT / "discharge.tif").exists():
        with rasterio.open(OUT / "discharge.tif") as ds:
            q = ds.read(1).astype(np.float64)
            q[q <= -9998] = np.nan
    acc = None
    if (OUT / "flow_accumulation.tif").exists():
        with rasterio.open(OUT / "flow_accumulation.tif") as ds:
            acc = ds.read(1).astype(np.float64)
            acc[acc <= -9998] = np.nan

    mask = np.isfinite(dem)
    hm = np.where(mask, np.nan_to_num(h, nan=0.0), 0.0)
    metrics = {
        "label": label,
        "morans_i": morans_i(hm, mask),
        "speckle_frac": speckle_index(hm, mask),
        "grid_corr": grid_artifact_corr(hm, mask, dx),
        **{f"cc_{k}": v for k, v in connected_stats(hm, mask).items()},
    }
    if rain is not None:
        metrics["rain_corr"] = rain_correlation(hm, rain, mask)
    if q is not None:
        v = mask & (hm > 0) & np.isfinite(q) & (q > 0)
        if v.sum() > 10:
            metrics["log_h_q_corr"] = float(
                np.corrcoef(np.log1p(hm[v]), np.log1p(q[v]))[0, 1]
            )
    metrics["h_p95_m"] = float(np.nanpercentile(h[mask & (h > 0)], 95)) if np.any(h[mask] > 0) else 0
    metrics["wet_frac"] = float(np.sum((h > 0.002) & mask) / mask.sum())
    return metrics


if __name__ == "__main__":
    m = analyze("current")
    for k, v in m.items():
        print(f"{k}: {v}")
