"""Clip a flatter subset of the Copernicus GLO-30 DEM and reproject to UTM 50N.

Task B exploratory setup
=========================
The default SFFS test tile is the steep 6.8 km SRTM tile (median slope ~0.05),
on which the paper's diffusive-wave solver (step 4) collapses the channel to a
near-dry state. The reviewer flagged that this steep, short tile is exactly the
regime the 2018 Bout & Jetten paper warns about.

The larger Copernicus GLO-30 tile (``data/dem/copernicus_fuzhou_dem_wgs84.tif``,
~42 x 37 km) is overall *steeper* (median slope ~0.25) because it is dominated
by mountainous terrain, but it contains low-relief valley-floor windows. This
script clips the flattest such window and reprojects it to EPSG:32650 at 30 m
so ``dx`` is in metres, giving a flatter testbed on which to evaluate whether
the diffusive solver can hold a bounded deep steady state.

The default pipeline config is untouched; this writes a *separate* DEM and a
matching config (``sffs_config_copernicus_subset.yml``) that selects it.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import rasterio
from rasterio.crs import CRS
from rasterio.enums import Resampling
from rasterio.warp import calculate_default_transform, reproject
from rasterio.windows import Window

ROOT = Path(__file__).resolve().parents[1]
DEM_DIR = ROOT / "data" / "dem"
SRC = DEM_DIR / "copernicus_fuzhou_dem_wgs84.tif"
OUT = DEM_DIR / "copernicus_flat_subset_utm50n.tif"

# Flattest 200x200 window found by scanning median gradient (see task B notes):
# row 400, col 400 on the source WGS84 grid, median slope ~0.034.
WIN_ROW, WIN_COL, WIN_SIZE = 400, 400, 220


def main() -> None:
    with rasterio.open(SRC) as ds:
        src_crs = ds.crs
        src_transform = ds.transform
        win = Window(WIN_COL, WIN_ROW, WIN_SIZE, WIN_SIZE)
        arr = ds.read(1, window=win).astype(np.float32)
        win_transform = ds.window_transform(win)
    arr[arr <= -9998] = np.nan

    # Approximate metre spacing on the WGS84 degree grid (lat ~26.1 N).
    lat = 26.0 + (WIN_ROW / 836.0) * 0.25
    dy = abs(src_transform.e) * 110600.0
    dx = abs(src_transform.a) * 101500.0 * np.cos(np.radians(lat))
    gy, gx = np.gradient(np.where(np.isfinite(arr), arr, np.nanmedian(arr)), dy, dx)
    med_slope = float(np.nanmedian(np.hypot(gx, gy)))
    print(f"Subset window row{WIN_ROW} col{WIN_COL} size{WIN_SIZE}; median slope ~{med_slope:.3f}")

    # Reproject to UTM 50N at 30 m so dx is in metres.
    dst_crs = CRS.from_epsg(32650)
    left = win_transform.c
    top = win_transform.f
    right = left + WIN_SIZE * win_transform.a
    bottom = top + WIN_SIZE * win_transform.e
    dst_transform, dst_w, dst_h = calculate_default_transform(
        src_crs, dst_crs, WIN_SIZE, WIN_SIZE,
        left=left, bottom=bottom, right=right, top=top, resolution=30.0,
    )
    dem_utm = np.full((dst_h, dst_w), np.nan, dtype=np.float32)
    reproject(
        source=np.where(np.isnan(arr), -9999.0, arr).astype(np.float32),
        destination=dem_utm,
        src_transform=win_transform,
        src_crs=src_crs,
        dst_transform=dst_transform,
        dst_crs=dst_crs,
        src_nodata=-9999.0,
        dst_nodata=-9999.0,
        resampling=Resampling.bilinear,
    )
    dem_utm[dem_utm <= -9998] = np.nan

    meta = {
        "driver": "GTiff",
        "height": dem_utm.shape[0],
        "width": dem_utm.shape[1],
        "count": 1,
        "dtype": "float32",
        "crs": dst_crs,
        "transform": dst_transform,
        "nodata": -9999.0,
        "compress": "deflate",
    }
    with rasterio.open(OUT, "w", **meta) as dst:
        dst.write(np.where(np.isnan(dem_utm), -9999.0, dem_utm).astype(np.float32), 1)
        dst.update_tags(
            source="Copernicus DEM GLO-30 (2021), flattest valley window of the Fuzhou tile",
            window=f"row{WIN_ROW} col{WIN_COL} size{WIN_SIZE} on WGS84 source",
            crs_note="EPSG:32650 UTM zone 50N, 30 m cells",
        )
    valid = dem_utm[np.isfinite(dem_utm)]
    print(f"Wrote {OUT}")
    print(
        f"  shape {dem_utm.shape}, elev min={valid.min():.1f} max={valid.max():.1f} "
        f"std={valid.std():.1f} m"
    )


if __name__ == "__main__":
    main()
