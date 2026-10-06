"""Download and clip Copernicus DEM 30m for the Fuzhou study bbox (WGS84)."""
from __future__ import annotations

import pathlib

import numpy as np
import rasterio
from rasterio.enums import Resampling
from rasterio.warp import calculate_default_transform, reproject, transform_bounds

# Study extent aligned with legacy Flood.tif footprint (Fuzhou area, ~42 km)
WGS84_BOUNDS = (119.057055, 25.896901, 119.433337, 26.232447)

COG_URL = (
    "https://copernicus-dem-30m.s3.amazonaws.com/"
    "Copernicus_DSM_COG_10_N26_00_E119_00_DEM/"
    "Copernicus_DSM_COG_10_N26_00_E119_00_DEM.tif"
)
LICENSE = (
    "Copernicus DEM (GLO-30 Public, 2021). "
    "https://registry.opendata.aws/copernicus-dem/ — "
    "Copernicus Programme free use with attribution."
)

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "data" / "dem"
OUT_WGS84 = OUT_DIR / "copernicus_fuzhou_dem_wgs84.tif"
OUT_3857 = OUT_DIR / "copernicus_fuzhou_dem.tif"
META = OUT_DIR / "DEM_SOURCE.txt"


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    west, south, east, north = WGS84_BOUNDS

    with rasterio.open(f"/vsicurl/{COG_URL}") as src:
        win = rasterio.windows.from_bounds(west, south, east, north, src.transform)
        data = src.read(1, window=win).astype("float32")
        nodata = src.nodata if src.nodata is not None else -9999
        if nodata is not None:
            data[data == nodata] = np.nan
        transform = rasterio.windows.transform(win, src.transform)
        meta = src.meta.copy()
        meta.update(
            height=data.shape[0],
            width=data.shape[1],
            transform=transform,
            dtype="float32",
            nodata=np.nan,
            count=1,
        )

    with rasterio.open(OUT_WGS84, "w", **meta) as dst:
        dst.write(np.where(np.isnan(data), meta.get("nodata", -9999), data), 1)

    dst_crs = "EPSG:3857"
    with rasterio.open(OUT_WGS84) as src:
        left, bottom, right, top = transform_bounds(
            src.crs, dst_crs, *src.bounds, densify_pts=21
        )
        transform, width, height = calculate_default_transform(
            src.crs,
            dst_crs,
            src.width,
            src.height,
            *src.bounds,
            resolution=30.0,
        )
        out = np.zeros((height, width), dtype="float32")
        reproject(
            source=rasterio.band(src, 1),
            destination=out,
            src_transform=src.transform,
            src_crs=src.crs,
            dst_transform=transform,
            dst_crs=dst_crs,
            resampling=Resampling.bilinear,
        )
        out_meta = src.meta.copy()
        out_meta.update(
            crs=dst_crs,
            transform=transform,
            width=width,
            height=height,
            dtype="float32",
            nodata=-9999,
        )

    out[out < -500] = np.nan
    with rasterio.open(OUT_3857, "w", **out_meta) as dst:
        band = out.copy()
        band[np.isnan(band)] = -9999
        dst.write(band.astype("float32"), 1)

    META.write_text(
        f"source_url: {COG_URL}\n"
        f"license: {LICENSE}\n"
        f"wgs84_bounds: {WGS84_BOUNDS}\n"
        f"outputs: {OUT_WGS84.name}, {OUT_3857.name}\n",
        encoding="utf-8",
    )
    print("Wrote", OUT_WGS84)
    print("Wrote", OUT_3857)
    print("min/max m:", float(np.nanmin(out)), float(np.nanmax(out)))
    print(LICENSE)


if __name__ == "__main__":
    main()
