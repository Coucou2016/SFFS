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
    # 8-connectivity (queen): D8 routing connects diagonally, so the network
    # structure must be measured with 8-connectivity to avoid artificial splits.
    labeled, n = ndimage.label(binary, structure=np.ones((3, 3), int))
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
    """Fraction of wet cells altered by a 3x3 median filter.

    NOTE (known metric artifact): this is a *raw* speckle measure. A thin
    dendritic drainage network is only ~1 cell wide, so a 3x3 median filter
    legitimately changes most of its cells even when the network is physically
    correct. A high value here (e.g. 0.755 on the verified fixed run) therefore
    does NOT indicate noise - it mostly reflects thin channel structure. Use
    ``channel_aware_speckle_index`` to flag only *isolated* non-channel pixels.
    """
    hm = np.where(mask, h, 0)
    med = median_filter(hm, size=3, mode="nearest")
    orig = (hm > 0) & mask
    if orig.sum() == 0:
        return 0.0
    changed = orig & (np.abs(hm - med) > 0.02 * np.maximum(hm, 1e-6))
    return float(changed.sum() / orig.sum())


def channel_aware_speckle_index(h: np.ndarray, mask: np.ndarray,
                                q: np.ndarray | None = None) -> float:
    """Speckle fraction restricted to isolated NON-channel pixels.

    The raw ``speckle_index`` over-counts on a correct dendritic network because
    thin (1-cell-wide) channels are always modified by a 3x3 median filter. This
    structure-aware variant only flags a wet cell as speckle if it is *not* part
    of the drainage network, i.e. it has few wet 8-neighbours (isolated) and is
    not a high-discharge channel cell.

    A wet cell is considered legitimate network (and excluded from the speckle
    count) when either:
      * it has >= 2 wet 8-neighbours (it lies on a connected line), or
      * it carries high discharge (q >= p75 of wet cells) - a real channel.

    Returns the fraction of wet cells that are isolated speckle.
    """
    wet = (h > 0.02) & mask & np.isfinite(h)
    if wet.sum() == 0:
        return 0.0
    # Count wet 8-neighbours for each wet cell.
    kernel = np.ones((3, 3), dtype=int)
    kernel[1, 1] = 0
    neigh = ndimage.convolve(wet.astype(int), kernel, mode="constant", cval=0)
    connected = neigh >= 2  # part of a connected line/network

    if q is not None:
        qv = q[mask & np.isfinite(q) & (q > 0)]
        if qv.size >= 10:
            thr = np.percentile(qv, 75)
            channel = mask & (q >= thr)
        else:
            channel = np.zeros_like(wet)
    else:
        channel = np.zeros_like(wet)

    legitimate = connected | channel
    speckle = wet & ~legitimate
    return float(speckle.sum() / wet.sum())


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


def valley_mask(dem: np.ndarray, mask: np.ndarray, window: int = 15, pct: float = 40) -> np.ndarray:
    """Cells in the lowest `pct`% of local relative elevation (valley floors)."""
    demf = np.where(mask, dem, np.nanmax(dem))
    locmin = ndimage.minimum_filter(demf, size=window)
    relief = np.where(mask, dem - locmin, np.nan)
    thr = np.nanpercentile(relief[mask], pct)
    return mask & (relief < thr)


def network_connectivity(h: np.ndarray, mask: np.ndarray, thresh_pct: float = 50) -> dict:
    """Fraction of the wet network in the largest connected component, and whether
    a connected wet path exists from headwaters to the domain edge (outlet)."""
    valid = h[mask & np.isfinite(h) & (h > 0)]
    if valid.size == 0:
        return {"net_largest_frac": 0.0, "net_components": 0, "outlet_connected": False}
    thr = np.percentile(valid, thresh_pct)
    binary = (h >= thr) & mask
    labeled, n = ndimage.label(binary, structure=np.ones((3, 3), int))
    if n == 0:
        return {"net_largest_frac": 0.0, "net_components": 0, "outlet_connected": False}
    sizes = ndimage.sum(binary, labeled, range(1, n + 1))
    largest = int(np.max(sizes))
    largest_frac = float(largest / np.sum(binary))
    # outlet connectivity: does the largest component touch the domain edge?
    edge = np.zeros_like(mask)
    edge[0, :] = edge[-1, :] = edge[:, 0] = edge[:, -1] = True
    largest_label = int(np.argmax(sizes)) + 1
    outlet_connected = bool(np.any((labeled == largest_label) & edge))
    return {
        "net_largest_frac": largest_frac,
        "net_components": int(n),
        "outlet_connected": outlet_connected,
    }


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
        # Raw speckle: high on ANY thin dendritic network (known artifact).
        "speckle_frac_raw": speckle_index(hm, mask),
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
    # Wet fraction with a physically meaningful flood-depth threshold (2 cm):
    # below this a cell only carries its own local-rain film, not routed flow.
    wet_depth_threshold = 0.02
    metrics["wet_frac"] = float(np.sum((h > wet_depth_threshold) & mask) / mask.sum())

    # --- Structure-aware metrics (P7) ---
    wet = mask & (h > wet_depth_threshold)
    # 1. fraction of total water depth in high-drainage-area cells (Q >= p90)
    if q is not None:
        qp = q[mask & (q > 0)]
        if qp.size >= 10:
            thr90 = np.percentile(qp, 90)
            hiq = mask & (q >= thr90)
            htot = float(np.nansum(np.where(mask & (h > 0), h, 0)))
            hhi = float(np.nansum(np.where(hiq & (h > 0), h, 0)))
            metrics["depth_in_highQ_frac"] = (hhi / htot) if htot > 0 else 0.0
    # 2. wet-cell / valley-floor agreement
    vm = valley_mask(dem, mask)
    metrics["valley_frac_of_domain"] = float(np.sum(vm) / mask.sum())
    metrics["wet_in_valley_frac"] = (
        float(np.sum(wet & vm) / np.sum(wet)) if np.sum(wet) > 0 else 0.0
    )
    # 3. network connectivity (largest component + headwaters->outlet path)
    metrics.update(network_connectivity(hm, mask))
    # 4. structure-aware speckle: isolated non-channel pixels only (excludes
    #    legitimate thin channels; the raw speckle_frac_raw over-counts these).
    metrics["speckle_frac_channel_aware"] = channel_aware_speckle_index(hm, mask, q)
    return metrics


if __name__ == "__main__":
    m = analyze("current")
    for k, v in m.items():
        print(f"{k}: {v}")
