"""Download SRTM 30 m, clip Fuzhou urban bbox, write DEM + synthetic rainfall rasters."""
from __future__ import annotations

import gzip
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
import rasterio
from rasterio.crs import CRS
from rasterio.enums import Resampling
from rasterio.transform import from_bounds
from rasterio.warp import calculate_default_transform, reproject
from rasterio.windows import from_bounds as window_from_bounds

ROOT = Path(__file__).resolve().parents[1]
DEM_DIR = ROOT / "data" / "dem"
INPUT_DIR = ROOT / "input"

# Fuzhou (Min River / urban fringe): ~6.8 km test tile (dendritic channels at 30 m)
BBOX = (119.275, 26.045, 119.335, 26.105)  # west, south, east, north (WGS84)

SRTM_URL = "https://s3.amazonaws.com/elevation-tiles-prod/skadi/N26/N26E119.hgt.gz"
SRTM_SOURCE = (
    "NASA SRTM GL1 (~30 m), via Mapzen/Skadi mirror on AWS Open Data; "
    f"tile N26E119 — {SRTM_URL}"
)


def _read_hgt_gz(path: Path, lat: int, lon: int) -> tuple[np.ndarray, rasterio.Affine]:
    with gzip.open(path, "rb") as f:
        raw = f.read()
    n = int(np.sqrt(len(raw) / 2))
    if n * n * 2 != len(raw):
        raise ValueError(f"Unexpected HGT size {len(raw)} bytes")
    arr = np.frombuffer(raw, dtype=">i2").reshape(n, n).astype(np.float32)
    arr[arr <= -32760] = np.nan
    west, north = float(lon), float(lat + 1)
    east, south = float(lon + 1), float(lat)
    transform = from_bounds(west, south, east, north, n, n)
    return arr, transform


def _clip_to_bbox(arr: np.ndarray, transform, bbox) -> tuple[np.ndarray, rasterio.Affine]:
    west, south, east, north = bbox
    win = window_from_bounds(west, south, east, north, transform)
    row_start = max(0, int(np.floor(win.row_off)))
    col_start = max(0, int(np.floor(win.col_off)))
    row_stop = min(arr.shape[0], int(np.ceil(win.row_off + win.height)))
    col_stop = min(arr.shape[1], int(np.ceil(win.col_off + win.width)))
    clipped = arr[row_start:row_stop, col_start:col_stop]
    clipped_transform = transform * rasterio.Affine.translation(col_start, row_start)
    return clipped, clipped_transform


def main() -> None:
    DEM_DIR.mkdir(parents=True, exist_ok=True)
    INPUT_DIR.mkdir(parents=True, exist_ok=True)

    gz_path = DEM_DIR / "N26E119.hgt.gz"
    if not gz_path.exists() or gz_path.stat().st_size < 1000:
        print("Downloading", SRTM_URL)
        urllib.request.urlretrieve(SRTM_URL, gz_path)

    dem_arr, dem_transform = _read_hgt_gz(gz_path, lat=26, lon=119)
    dem_arr, dem_transform = _clip_to_bbox(dem_arr, dem_transform, BBOX)

    # Project to UTM 50N (meters) so SFFS dx/res are in metres (Bout et al. kinematic scaling)
    dst_crs = CRS.from_epsg(32650)
    west, south, east, north = BBOX
    dst_transform, dst_w, dst_h = calculate_default_transform(
        CRS.from_epsg(4326),
        dst_crs,
        dem_arr.shape[1],
        dem_arr.shape[0],
        west,
        south,
        east,
        north,
        resolution=30.0,
    )
    dem_utm = np.full((dst_h, dst_w), np.nan, dtype=np.float32)
    reproject(
        source=np.where(np.isnan(dem_arr), -9999.0, dem_arr).astype(np.float32),
        destination=dem_utm,
        src_transform=dem_transform,
        src_crs=CRS.from_epsg(4326),
        dst_transform=dst_transform,
        dst_crs=dst_crs,
        src_nodata=-9999.0,
        dst_nodata=-9999.0,
        resampling=Resampling.bilinear,
    )
    dem_utm[dem_utm <= -9998] = np.nan

    dem_path = DEM_DIR / "fuzhou_srtm30m_dem.tif"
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
    out = np.where(np.isnan(dem_utm), meta["nodata"], dem_utm)
    with rasterio.open(dem_path, "w", **meta) as dst:
        dst.write(out.astype(np.float32), 1)
        dst.update_tags(
            source=SRTM_SOURCE,
            area="Fuzhou urban fringe, Fujian, China",
            bbox=str(BBOX),
            crs_note="EPSG:32650 UTM zone 50N, ~30 m cells",
        )
    dem_arr = dem_utm

    (DEM_DIR / "SOURCES.txt").write_text(
        f"DEM: {dem_path.name}\n"
        f"Source: {SRTM_SOURCE}\n"
        f"Clip bbox (WGS84): {BBOX}\n"
        f"Grid: {dem_arr.shape[1]} x {dem_arr.shape[0]} cells, "
        f"~{abs(dem_transform.a):.1f} m resolution\n",
        encoding="utf-8",
    )

    # Synthetic design storm: 50 mm/hr core, taper at edges (documented)
    ny, nx = dem_utm.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    cy, cx = ny / 2.0, nx / 2.0
    dist = np.sqrt((yy - cy) ** 2 + (xx - cx) ** 2)
    r0 = 0.35 * min(ny, nx)
    rate_mm_h = np.where(dist < r0, 50.0, np.where(dist < 0.55 * min(ny, nx), 25.0, 5.0))
    rainfall_ms = (rate_mm_h / 1000.0 / 3600.0).astype(np.float32)

    rain_path = INPUT_DIR / "rainfall.tif"
    with rasterio.open(rain_path, "w", **meta) as dst:
        dst.write(rainfall_ms, 1)
        dst.update_tags(
            source="Synthetic design storm for SFFS test (not observed rainfall)",
            peak_rate_mm_h="50",
            notes="Uniform-ish blob: 50 mm/h center, 25 mm/h mid, 5 mm/h outer",
        )

    # Copy DEM into input/ for resolve_dem_path
    input_dem = INPUT_DIR / "dem.tif"
    with rasterio.open(dem_path) as src:
        data = src.read(1)
        profile = src.profile
        profile.update(nodata=-9999.0)
        with rasterio.open(input_dem, "w", **profile) as dst:
            dst.write(data, 1)
            dst.update_tags(**src.tags())

    print("Wrote", dem_path)
    print("Wrote", rain_path)
    print("Wrote", input_dem)
    valid = dem_arr[np.isfinite(dem_arr)]
    print(
        f"Elevation m: min={valid.min():.1f} max={valid.max():.1f} "
        f"std={valid.std():.1f} shape={dem_arr.shape}"
    )


if __name__ == "__main__":
    main()
