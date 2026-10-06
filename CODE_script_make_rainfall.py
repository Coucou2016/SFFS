"""Create a uniform rainfall GeoTIFF (m/s) aligned to the project DEM."""
from __future__ import annotations

import pathlib

import numpy as np
import rasterio

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEM_PATH = ROOT / "data" / "dem" / "copernicus_fuzhou_dem_wgs84.tif"
OUT_PATH = ROOT / "data" / "input" / "rainfall.tif"

# 50 mm/hr — default used in test_sffs.py and Bout et al. demos
RATE_MM_H = 50.0
RATE_M_S = RATE_MM_H / 1000.0 / 3600.0


def main() -> None:
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    with rasterio.open(DEM_PATH) as dem:
        arr = np.full((dem.height, dem.width), RATE_M_S, dtype="float32")
        meta = dem.meta.copy()
        meta.update(dtype="float32", nodata=-9999, count=1)
        if dem.nodata is not None:
            band = dem.read(1)
            arr[band == dem.nodata] = -9999
        with rasterio.open(OUT_PATH, "w", **meta) as dst:
            dst.write(arr, 1)
    print(f"Wrote {OUT_PATH} at {RATE_MM_H} mm/h ({RATE_M_S:.3e} m/s)")


if __name__ == "__main__":
    main()
