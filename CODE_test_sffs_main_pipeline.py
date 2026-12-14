# Corrected Super-Fast Flood Simulation (SFFS) Script for Google Colab
# Implements the method from "A breakthrough in fast flood simulation" paper
# Usage: Upload dem.tif (required), rainfall.tif, manning.tif (optional) to Google Drive input directory
# Outputs: flow_height.tif, arrival_time.tif, discharge.tif in output directory

# Google Colab specific – comment out if running locally
try:
    from google.colab import drive
    drive.mount('/content/drive', force_remount=True)
except ModuleNotFoundError:
    pass

# 2. Import libraries
import rasterio
from rasterio.enums import Resampling
from rasterio.warp import reproject
import numpy as np
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import heapq  # Added for depression filling algorithm
import yaml, pathlib, subprocess, shutil
from scipy.ndimage import uniform_filter, median_filter

# ---- NEW: optional acceleration ---------------------------------------------
try:
    from numba import njit
    NUMBA_AVAILABLE = True
except ImportError:  # numba not installed – keep code fully functional
    NUMBA_AVAILABLE = False
    def njit(*args, **kwargs):
        def decorator(func):
            return func
        return decorator

# -----------------------------------------------------------------------------
# Fast Sweeping Eikonal solver (global) – needs to be defined *before* SFFS class
# -----------------------------------------------------------------------------

def _fast_sweeping_eikonal(mask: np.ndarray, speed: np.ndarray, dx: float, max_iter: int = 20) -> np.ndarray:
    """Fast sweeping solver for |∇T| = 1 / speed (Zhao 2005).

    Parameters
    ----------
    mask : 2-D bool array – computational domain.
    speed : 2-D float array (>0 inside domain). speed<=0 treated as barrier/outlet.
    dx : float – grid spacing (m).
    max_iter : int – number of global 4-direction sweeps.

    Returns
    -------
    T : 2-D float array of travel times (s), np.nan outside mask.
    """
    rows, cols = mask.shape
    inf = 1e12
    T = np.full_like(speed, inf, dtype=np.float64)
    boundary = (speed <= 0) & mask
    T[boundary] = 0.0

    def sweep(code: int):
        if code == 0:
            it_i, it_j = range(rows), range(cols)
        elif code == 1:
            it_i, it_j = range(rows-1, -1, -1), range(cols)
        elif code == 2:
            it_i, it_j = range(rows-1, -1, -1), range(cols-1, -1, -1)
        else:  # 3
            it_i, it_j = range(rows), range(cols-1, -1, -1)

        for i in it_i:
            for j in it_j:
                if not mask[i, j] or boundary[i, j]:
                    continue
                a = min(T[i-1, j] if i > 0 else inf, T[i+1, j] if i < rows-1 else inf)
                b = min(T[i, j-1] if j > 0 else inf, T[i, j+1] if j < cols-1 else inf)
                s = 1.0 / max(speed[i, j], 1e-12)
                diff = abs(a - b)
                if diff >= s * dx:
                    t_new = min(a, b) + s * dx
                else:
                    rad = max(0.0, 2 * (s * dx) ** 2 - diff ** 2)
                    t_new = 0.5 * (a + b + np.sqrt(rad))
                if t_new < T[i, j]:
                    T[i, j] = t_new

    for _ in range(max_iter):
        for d in range(4):
            sweep(d)

    T[~mask] = np.nan
    return T

# -----------------------------------------------------------------------------
# JIT-compiled top-down flow accumulation (Algorithm 1 of van den Bout et al.)
# -----------------------------------------------------------------------------
@njit(cache=False)
def _d8_flow_accumulation_jit(dem, source, mask, dx, diag_dist):
    """D8 steepest-descent accumulation (single downstream cell per pixel)."""
    rows, cols = dem.shape
    accum = source.copy()
    flat_idx = dem.ravel().argsort()
    offsets = ((-1, 0), (1, 0), (0, -1), (0, 1),
               (-1, -1), (-1, 1), (1, -1), (1, 1))
    for n in range(flat_idx.shape[0] - 1, -1, -1):
        flat = flat_idx[n]
        i = flat // cols
        j = flat - i * cols
        if not mask[i, j]:
            continue
        zc = dem[i, j]
        best_slope = 0.0
        bi = -1
        bj = -1
        for k in range(8):
            di = offsets[k][0]
            dj = offsets[k][1]
            ni = i + di
            nj = j + dj
            if ni < 0 or ni >= rows or nj < 0 or nj >= cols:
                continue
            if not mask[ni, nj]:
                continue
            dz = zc - dem[ni, nj]
            if dz <= 0.0:
                continue
            dist = dx if (di == 0 or dj == 0) else diag_dist
            slope = dz / dist
            if slope > best_slope:
                best_slope = slope
                bi = ni
                bj = nj
        if bi >= 0:
            accum[bi, bj] += accum[i, j]
    return accum


@njit(cache=False)
def _topdown_flow_accumulation_jit(dem, source, mask, dx, diag_dist, min_slope_connect):
    """Vectorised & JIT-compiled version of the top-down multi-directional
    accumulation described in the SFFS paper. Works on a *hydrologically
    corrected* DEM (no sinks). The implementation closely mirrors the Python
    version but is ~10-100× faster thanks to numba.

    Parameters
    ----------
    dem : 2-D float64 array
        Hydrologically corrected elevation.
    source : 2-D float64 array
        Source term (e.g. rainfall volume per cell).
    mask : 2-D boolean array
        True where the cell is inside the computational domain.
    dx : float
        Grid spacing (m).
    diag_dist : float
        Diagonal distance between cell centres (m).
    min_slope_connect : float
        Minimum slope that still allows connectivity (-).

    Returns
    -------
    2-D float64 array with accumulated flow (same shape as *dem*).
    """
    rows, cols = dem.shape
    accum = source.copy()

    # Flatten indices sorted by elevation high → low
    flat_idx = dem.ravel().argsort()  # ascending order

    # Neighbour offsets (8-directions)
    offsets = ((-1, 0), (1, 0), (0, -1), (0, 1),
               (-1, -1), (-1, 1), (1, -1), (1, 1))

    for n in range(flat_idx.shape[0]-1, -1, -1):
        flat = flat_idx[n]
        i = flat // cols
        j = flat - i * cols  # faster than modulo inside njit
        if not mask[i, j]:
            continue

        zc = dem[i, j]
        total_pos_slope = 0.0
        neigh_count = 0
        slopes = np.empty(8, dtype=np.float64)
        nis = np.empty(8, dtype=np.int64)
        njs = np.empty(8, dtype=np.int64)

        # gather lower neighbours and their slopes
        for k, (di, dj) in enumerate(offsets):
            ni = i + di
            nj = j + dj
            if ni < 0 or ni >= rows or nj < 0 or nj >= cols:
                continue
            if not mask[ni, nj]:
                continue
            dz = zc - dem[ni, nj]
            if dz <= 0.0:
                continue  # neighbour not lower
            dist = dx if (di == 0 or dj == 0) else diag_dist
            slope = dz / dist
            if slope <= min_slope_connect:
                continue

            total_pos_slope += slope
            slopes[neigh_count] = slope
            nis[neigh_count] = ni
            njs[neigh_count] = nj
            neigh_count += 1

        if total_pos_slope == 0.0:
            continue  # pit / outlet

        # distribute discharge proportionally to slopes
        for idx in range(neigh_count):
            w = slopes[idx] / total_pos_slope
            accum[nis[idx], njs[idx]] += accum[i, j] * w

    return accum

# 3. GeoTIFF reading and writing utilities
def read_and_resample_tif(src_path, ref_meta, ref_shape, ref_transform, nodata_value=None):
    """Read and resample a GeoTIFF to match reference metadata, handling NoData."""
    with rasterio.open(src_path) as src:
        arr = src.read(1)
        if src.shape != ref_shape or src.transform != ref_transform:
            arr_resampled = np.zeros(ref_shape, dtype=arr.dtype)
            reproject(
                source=arr,
                destination=arr_resampled,
                src_transform=src.transform,
                src_crs=src.crs,
                dst_transform=ref_transform,
                dst_crs=ref_meta['crs'],
                resampling=Resampling.bilinear if arr.dtype in [np.float32, np.float64] else Resampling.nearest
            )
            arr = arr_resampled
        nodata = src.nodata if src.nodata is not None else nodata_value
        arr = arr.astype('float32')
        if nodata is not None:
            arr[arr == nodata] = np.nan
    return arr

def write_tif_with_nodata(path, arr, meta, nodata_value=-9999):
    """Write array to GeoTIFF, converting NaN to specified NoData value."""
    arr_out = arr.copy()
    arr_out[np.isnan(arr)] = nodata_value
    # Clip extreme values to prevent overflow
    arr_out = np.clip(arr_out, -1e6, 1e6)
    meta.update(dtype='float32', count=1, nodata=nodata_value)
    with rasterio.open(path, 'w', **meta) as dst:
        dst.write(arr_out.astype('float32'), 1)

# NEW UTILITY: Hydrological correction of DEM ---------------------------------

def fill_depressions(dem, nodata=np.nan):
    """Fill depressions in a DEM (classic priority-flood, exactly-level plateaus).

    Retained for reference/comparison. Produces zero-gradient plateaus on
    filled terrain; prefer `hydro_correct_dem` for routing (paper Eq. 21).

    Parameters
    ----------
    dem : np.ndarray
        2-D array with elevation values (meters).
    nodata : float, optional
        Nodata value; defaults to NaN.

    Returns
    -------
    np.ndarray with identical shape where all internally-drained depressions
    are raised to the lowest spill elevation.
    """
    import numpy as _np
    rows, cols = dem.shape
    filled = dem.copy()
    # Identify nodata
    if _np.isnan(nodata):
        nodata_mask = _np.isnan(filled)
    else:
        nodata_mask = filled == nodata

    processed = _np.zeros_like(filled, dtype=bool)
    pq = []  # priority queue with (elev, i, j)

    # Seed the queue with boundary cells
    for i in range(rows):
        for j in range(cols):
            if nodata_mask[i, j]:
                processed[i, j] = True
                continue
            if i == 0 or j == 0 or i == rows - 1 or j == cols - 1:
                heapq.heappush(pq, (filled[i, j], i, j))
                processed[i, j] = True

    # 8-directional neighbourhood
    directions = [(-1, 0), (1, 0), (0, -1), (0, 1),
                  (-1, -1), (-1, 1), (1, -1), (1, 1)]

    while pq:
        elev, i, j = heapq.heappop(pq)
        for di, dj in directions:
            ni, nj = i + di, j + dj
            if 0 <= ni < rows and 0 <= nj < cols and not processed[ni, nj]:
                processed[ni, nj] = True
                new_elev = max(elev, filled[ni, nj])
                filled[ni, nj] = new_elev
                heapq.heappush(pq, (new_elev, ni, nj))
    return filled


def hydro_correct_dem(dem, delta=1e-4, nodata=np.nan):
    """Monotone DEM reconstruction per Bout et al. (2023) Eq. 21.

    Priority-flood seeded at the domain boundary, but every cell processed is
    raised to at least ``spill_elevation + delta``. This realises the modified
    slope S_mod = max(delta, S(x)): the corrected surface is strictly
    monotonically increasing away from the boundary, so every interior cell is
    guaranteed at least one strictly-lower neighbour. Unlike the classic
    priority-flood (which leaves exactly-level plateaus where D8 routing
    terminates), this keeps the full drainage network connected.

    Parameters
    ----------
    dem : np.ndarray
        2-D elevation (m), NaN outside the domain.
    delta : float, optional
        Minimum elevation increment per grid-cell step (m). Must be positive.
        1e-4 m/cell adds at most ~5 mm across a 46k-cell tile: hydraulically
        negligible but sufficient for exact flow-direction determination.
    nodata : float, optional
        Nodata value; defaults to NaN.

    Returns
    -------
    np.ndarray, same shape, strictly drainable towards the boundary.
    """
    import numpy as _np
    if delta <= 0:
        raise ValueError('delta must be positive for strict monotonicity')
    rows, cols = dem.shape
    filled = dem.copy()
    if _np.isnan(nodata):
        nodata_mask = _np.isnan(filled)
    else:
        nodata_mask = filled == nodata

    processed = _np.zeros_like(filled, dtype=bool)
    pq = []  # priority queue with (elev, i, j)

    for i in range(rows):
        for j in range(cols):
            if nodata_mask[i, j]:
                processed[i, j] = True
                continue
            if i == 0 or j == 0 or i == rows - 1 or j == cols - 1:
                heapq.heappush(pq, (filled[i, j], i, j))
                processed[i, j] = True

    directions = [(-1, 0), (1, 0), (0, -1), (0, 1),
                  (-1, -1), (-1, 1), (1, -1), (1, 1)]

    while pq:
        elev, i, j = heapq.heappop(pq)
        for di, dj in directions:
            ni, nj = i + di, j + dj
            if 0 <= ni < rows and 0 <= nj < cols and not processed[ni, nj]:
                processed[ni, nj] = True
                # Eq. 21: S_mod = max(delta, S) -> strictly monotone surface
                new_elev = max(filled[ni, nj], elev + delta)
                filled[ni, nj] = new_elev
                heapq.heappush(pq, (new_elev, ni, nj))
    return filled

# -----------------------------------------------------------------------------
# 4. 全局配置（可选 sffs_config.yml）
# -----------------------------------------------------------------------------

ROOT = pathlib.Path(__file__).resolve().parent

# The default config is sffs_config.yml (the verified 6.8 km SRTM tile, solver
# OFF). An alternative config (e.g. the flatter Copernicus subset used to
# evaluate the diffusive solver, task B) can be selected without touching the
# default by setting the SFFS_CONFIG environment variable to the config path.
_env_cfg = os.environ.get('SFFS_CONFIG')
cfg_path = pathlib.Path(_env_cfg) if _env_cfg else (ROOT / 'sffs_config.yml')
if not cfg_path.is_absolute():
    cfg_path = ROOT / cfg_path
if cfg_path.exists():
    cfg = yaml.safe_load(cfg_path.read_text()) or {}
    print(f'Using config: {cfg_path}')
else:
    cfg = {}

base_dir   = cfg.get('base_dir', str(ROOT))
input_dir  = cfg.get('input_dir', str(pathlib.Path(base_dir) / 'input'))
output_dir = cfg.get('output_dir', str(pathlib.Path(base_dir) / 'output'))


def resolve_dem_path(input_directory: str, config: dict) -> str:
    """Locate DEM GeoTIFF: config name, then common names in input_dir and project root."""
    names = [
        config.get('dem_name'),
        'dem.tif',
        '30m_dem_no_building_wgs84.tif',
        'fuzhou_srtm30m_dem.tif',
    ]
    for name in names:
        if not name:
            continue
        search_dirs = (
            pathlib.Path(input_directory),
            ROOT,
            ROOT / 'data' / 'dem',
        )
        for folder in search_dirs:
            candidate = folder / name
            if candidate.is_file():
                return str(candidate)
    raise FileNotFoundError(
        'No DEM GeoTIFF found. Place dem.tif (or set dem_name in sffs_config.yml) '
        f'in {input_directory} or {ROOT}.'
    )

use_taudem = cfg.get('use_taudem', False)
nproc_taudem = int(cfg.get('nproc', 4))

os.makedirs(input_dir,  exist_ok=True)
os.makedirs(output_dir, exist_ok=True)

# -----------------------------------------------------------------------------
# 4.a TauDEM helper (optional)
# -----------------------------------------------------------------------------

def taudem_pit_fill(src_dem:str, fel_path:str, nproc:int=4):
    """Call TauDEM pitremove to fill depressions; return filled DEM array."""
    if not shutil.which('mpiexec') or not shutil.which('pitremove'):
        raise RuntimeError('TauDEM not available in PATH')
    if not os.path.exists(fel_path):
        cmd = ['mpiexec', '-n', str(nproc), 'pitremove', '-z', src_dem, '-fel', fel_path]
        print('[TauDEM] running:', ' '.join(cmd))
        subprocess.run(cmd, check=True)
    with rasterio.open(fel_path) as ds:
        return ds.read(1).astype('float32')

# Read DEM (optionally pit-filled with TauDEM)
dem_path = resolve_dem_path(input_dir, cfg)
print(f'Using DEM: {dem_path}')

if use_taudem:
    try:
        fel_path = dem_path.replace('.tif','_fel.tif')
        dem_arr = taudem_pit_fill(dem_path, fel_path, nproc=nproc_taudem)
        with rasterio.open(dem_path) as src_r:
            dem_meta = src_r.meta.copy()
            dx,dy = src_r.res
            ref_transform = src_r.transform
    except Exception as e:
        print('TauDEM pitremove failed, fallback to raw DEM:', e)
        with rasterio.open(dem_path) as dem_src:
            dem_arr = dem_src.read(1).astype('float32')
            dem_meta = dem_src.meta.copy(); dx,dy = dem_src.res; ref_transform = dem_src.transform
else:
    with rasterio.open(dem_path) as dem_src:
        dem_arr = dem_src.read(1).astype('float32')
        dem_meta = dem_src.meta.copy(); dx,dy = dem_src.res; ref_transform = dem_src.transform

dem_nodata = dem_meta.get('nodata', None)
if dem_nodata is not None:
    dem_arr[dem_arr == dem_nodata] = np.nan
# Mask sub-sea / invalid elevations (common in SRTM coastal tiles)
min_dem_elev = float(cfg.get('min_dem_elevation', 0.0))
below = dem_arr < min_dem_elev
if np.any(below & ~np.isnan(dem_arr)):
    n_below = int(np.sum(below & ~np.isnan(dem_arr)))
    dem_arr[below] = np.nan
    print(f"Masked {n_below} cells below {min_dem_elev:.1f} m elevation")
dem = dem_arr
ref_shape = dem.shape

# Display spatial resolution information
print(f"=== Spatial Resolution Information ===")
print(f"Grid cell size: dx = {dx:.1f}m, dy = {dy:.1f}m")
print(f"Grid dimensions: {ref_shape[0]} x {ref_shape[1]} cells")
print(f"Domain size: {ref_shape[0]*dx/1000:.1f} x {ref_shape[1]*dx/1000:.1f} km")
print(f"Cell area: {dx*dy/1e6:.3f} km2 per cell")
print(f"=== DEM Statistics ===")

# Validate DEM
print(f"DEM min: {np.nanmin(dem):.2f}m, max: {np.nanmax(dem):.2f}m, std: {np.nanstd(dem):.2f}m")
if np.nanstd(dem) < 1e-6:
    raise ValueError("DEM is nearly flat, please check input data for terrain variability.")

# --- Parameter setup from input files ---

# Define land use codes and their corresponding physical parameters
# This table is used if 'landuse.tif' is provided instead of direct manning/infiltration maps.
# Users should modify these values based on their specific land use classification.
# Land Use Code: {'manning': Manning's n, 'infiltration': Infiltration rate in m/s}
# To convert mm/hr to m/s, use: value_in_m_s = (value_in_mm_hr) / 3600 / 1000
land_use_params = {
    0: {'manning': 0.06,  'infiltration': 1e-6},     # Bare Soil or Unused Land
    1: {'manning': 0.12,  'infiltration': 1e-5},     # Urban / Impervious Surface
    2: {'manning': 0.10,  'infiltration': 5e-6},     # Cropland
    3: {'manning': 0.03,  'infiltration': 1e-5},     # Grassland / Park
    4: {'manning': 0.05,  'infiltration': 1e-6},     # Shrubland
    5: {'manning': 0.02,  'infiltration': 1e-7},     # Road / Pavement
    6: {'manning': 0.01,  'infiltration': 1e-5},     # Wetland
    7: {'manning': 0.01,  'infiltration': 1e-6},     # Sand / Desert
    8: {'manning': 0.01,  'infiltration': 1e-4},     # Open Water / Lake
    9: {'manning': 0.09,  'infiltration': 1e-5},     # Orchard / Mixed Agriculture
    10:{'manning': 0.14,  'infiltration': 1e-5},     # Dense Forest
    11:{'manning': 0.07,  'infiltration': 5e-6},     # Residential Suburban / Mixed
}

# Paths to input files
rainfall_path = os.path.join(input_dir, 'rainfall.tif')
manning_path = os.path.join(input_dir, 'manning.tif')
landuse_path = os.path.join(input_dir, 'landuse.tif')
infiltration_path = os.path.join(input_dir, 'infiltration.tif')

# Read Rainfall (must align with DEM grid/CRS; regenerate via scripts/prepare_fuzhou_dem.py if needed)
if os.path.exists(rainfall_path):
    with rasterio.open(rainfall_path) as rain_src:
        if rain_src.crs != dem_meta.get('crs'):
            print(
                f"Warning: rainfall CRS ({rain_src.crs}) differs from DEM ({dem_meta.get('crs')}); "
                "reprojecting to DEM grid."
            )
    rainfall = read_and_resample_tif(rainfall_path, dem_meta, ref_shape, ref_transform)
    print(f"Rainfall data loaded - range: {np.nanmin(rainfall):.2e} to {np.nanmax(rainfall):.2e} m/s")
else:
    rainfall = np.full(ref_shape, 1.39e-5, dtype='float32') # Default: 50 mm/hr
    print(f"Using default rainfall: 50 mm/hr = {1.39e-5:.2e} m/s")

# Optional rainfall pattern override.
# NOTE: 'uniform'/'valley' REPLACE the raster on disk. Set to 'spatial' to use
# input/rainfall.tif as-is (currently a documented 50/25/5 mm/h synthetic storm).
_rain_mode = str(cfg.get('rainfall_mode', 'spatial')).lower()
if _rain_mode in ('uniform', 'valley'):
    ny, nx = ref_shape
    rate_mm_h = 50.0
    if _rain_mode == 'uniform':
        rainfall = np.full(ref_shape, rate_mm_h / 1000.0 / 3600.0, dtype='float32')
        print(f"Rainfall mode=uniform: OVERRIDING rainfall.tif with {rate_mm_h:.0f} mm/hr everywhere")
    else:
        yy, xx = np.mgrid[0:ny, 0:nx]
        cy, cx = ny / 2.0, nx / 2.0
        dist = np.sqrt(((yy - cy) / 1.4) ** 2 + ((xx - cx) * 0.55) ** 2)
        r0 = 0.42 * min(ny, nx)
        rate_mm_h_arr = np.where(
            dist < r0, 50.0, np.where(dist < 0.6 * min(ny, nx), 30.0, 10.0)
        )
        rainfall = (rate_mm_h_arr / 1000.0 / 3600.0).astype('float32')
        print("Rainfall mode=valley: OVERRIDING rainfall.tif with elongated synthetic storm")
else:
    print("Rainfall mode=spatial: using rainfall.tif as-is")

# 可选降雨放大因子 (default 1.0)
rain_gain = float(cfg.get('rain_gain', 1.0))
if rain_gain != 1.0:
    rainfall *= rain_gain

# Determine Manning's n (Hierarchy: manning.tif > landuse.tif > default)
if os.path.exists(manning_path):
    print("Loading Manning's n from manning.tif...")
    manning_n = read_and_resample_tif(manning_path, dem_meta, ref_shape, ref_transform)
elif os.path.exists(landuse_path):
    print("Generating Manning's n from landuse.tif...")
    landuse = read_and_resample_tif(landuse_path, dem_meta, ref_shape, ref_transform, nodata_value=0)
    manning_n = np.full(ref_shape, 0.03, dtype='float32') # Default fallback value
    for code, params in land_use_params.items():
        manning_n[landuse == code] = params['manning']
    print(f"Manning's n generated from land use data.")
else:
    default_n = float(cfg.get('default_manning',0.10))
    print(f"Using default uniform Manning's n: {default_n:.2f}")
    manning_n = np.full(ref_shape, default_n, dtype='float32')

# Determine Infiltration (Hierarchy: infiltration.tif > landuse.tif > default)
if os.path.exists(infiltration_path):
    print("Loading infiltration rate from infiltration.tif...")
    infiltration = read_and_resample_tif(infiltration_path, dem_meta, ref_shape, ref_transform)
elif os.path.exists(landuse_path):
    print("Generating infiltration rate from landuse.tif...")
    # Check if landuse is already loaded
    if 'landuse' not in locals():
        landuse = read_and_resample_tif(landuse_path, dem_meta, ref_shape, ref_transform, nodata_value=0)
    infiltration = np.full(ref_shape, 0.0, dtype='float32') # Default fallback value
    for code, params in land_use_params.items():
        infiltration[landuse == code] = params['infiltration']
    print(f"Infiltration rate generated from land use data.")
else:
    print("Using default uniform infiltration rate: 0.0 m/s")
    infiltration = np.full(ref_shape, 0.0, dtype='float32')

# Align NoData masks and ensure valid parameter ranges
nan_mask = np.isnan(dem)
rainfall[nan_mask] = np.nan
manning_n[nan_mask] = np.nan
infiltration[nan_mask] = np.nan

manning_n = np.maximum(manning_n, 0.01) # Ensure minimum physical value
infiltration = np.maximum(infiltration, 0.0) # Infiltration cannot be negative

# 5. SFFS Simulation Class implementing the paper's method with proper resolution handling
class SFFS:
    def __init__(self, dem, rainfall, manning_n, dx, event_duration, infiltration=0.0):
        self.dem = np.array(dem, dtype=np.float64)
        self.rainfall = np.array(rainfall, dtype=np.float64)
        self.manning_n = np.array(manning_n, dtype=np.float64)
        self.dx = float(dx)
        self.event_duration = float(event_duration)
        self.infiltration = np.array(infiltration, dtype=np.float64)
        # Net rainfall after immediate infiltration loss (used for initial discharge)-------------
        self.net_rainfall = np.maximum(self.rainfall - self.infiltration, 0.0)
        self.g = 9.81
        self.shape = self.dem.shape
        self.mask = ~np.isnan(self.dem)

        # Calculate resolution-dependent parameters
        self.cell_area = self.dx**2  # Cell area in m²
        self.diagonal_distance = self.dx * np.sqrt(2)  # Diagonal distance between cells

        # Adjust parameters based on resolution
        if self.dx >= 200:  # Coarse resolution (≥200m)
            self.min_slope = 1e-4  # Minimum slope for coarse resolution
            self.min_slope_connect = 1e-6  # permissive connectivity threshold
            self.max_flow_height = 20.0  # Reasonable max flow height for large cells
            self.max_velocity = 5.0  # Maximum velocity
            self.damping_factor = 0.05  # Stronger damping for stability
            print(f"Configured for coarse resolution ({self.dx:.0f}m): enhanced stability mode")
        else:  # Fine resolution (<200m)
            self.min_slope = float(cfg.get('manning_min_slope', 0.005))
            self.min_slope_connect = 1e-6
            self.max_flow_height = 8.0  # allow up to 8 m ponding
            self.max_velocity = 10.0
            self.damping_factor = 0.1
            print(f"Configured for fine resolution ({self.dx:.0f}m): standard mode")

        # Initialize outputs
        self.dem_corrected = None
        self.flow_accum = None
        self.flow_height = None
        self.velocity = None
        self.discharge = None
        self.b_parameter = None
        self.s_max = None
        # Distance‐based partial steady-state parameters
        self.dist_to_outlet = None  # distance along flow network (m)
        self.f_ss = None  # compensation factor
        self.drainage_area = None  # D8 cell count upstream (for channel masking)

        print(f"SFFS initialized with cell area: {self.cell_area/1e6:.6f} km2")

    def compute_gradients(self, field):
        """Compute gradients using central differences with proper spatial scaling."""
        grad_x = np.zeros_like(field, dtype=np.float64)
        grad_y = np.zeros_like(field, dtype=np.float64)
        valid = ~np.isnan(field)

        # Central differences with proper dx scaling
        grad_x[:, 1:-1] = np.where(
            valid[:, 1:-1] & valid[:, 2:] & valid[:, :-2],
            (field[:, 2:] - field[:, :-2]) / (2 * self.dx),
            0
        )
        grad_y[1:-1, :] = np.where(
            valid[1:-1, :] & valid[2:, :] & valid[:-2, :],
            (field[2:, :] - field[:-2, :]) / (2 * self.dx),
            0
        )
        return grad_x, grad_y

    def _compute_steepest_descent_flow(self):
        """D8 steepest-descent direction and downslope magnitude (matches accumulation routing)."""
        rows, cols = self.shape
        slope = np.full(self.shape, self.min_slope, dtype=np.float64)
        down_i = np.full(self.shape, -1, dtype=np.int32)
        down_j = np.full(self.shape, -1, dtype=np.int32)
        neighbour_offsets = [(-1, 0), (1, 0), (0, -1), (0, 1),
                             (-1, -1), (-1, 1), (1, -1), (1, 1)]

        for i in range(rows):
            for j in range(cols):
                if not self.mask[i, j]:
                    continue
                zc = self.dem_corrected[i, j]
                best_slope = 0.0
                best = (-1, -1)
                for di, dj in neighbour_offsets:
                    ni, nj = i + di, j + dj
                    if 0 <= ni < rows and 0 <= nj < cols and self.mask[ni, nj]:
                        dz = zc - self.dem_corrected[ni, nj]
                        if dz > 0:
                            dist = self.dx if di == 0 or dj == 0 else self.diagonal_distance
                            s = dz / dist
                            if s > best_slope:
                                best_slope = s
                                best = (ni, nj)
                if best_slope > self.min_slope_connect:
                    # Use true bed slope; floor only via manning_min_slope at inversion
                    slope[i, j] = best_slope
                    down_i[i, j], down_j[i, j] = best

        self.flow_slope = slope
        self.down_i = down_i
        self.down_j = down_j

        # Bed-slope components (downslope vector) for diffusive solver Eq. 15–17
        sx = np.zeros(self.shape, dtype=np.float64)
        sy = np.zeros(self.shape, dtype=np.float64)
        for i in range(rows):
            for j in range(cols):
                ni, nj = down_i[i, j], down_j[i, j]
                if ni < 0:
                    continue
                dz = self.dem_corrected[i, j] - self.dem_corrected[ni, nj]
                step_x = (nj - j) * self.dx
                step_y = (ni - i) * self.dx
                dist = np.hypot(step_x, step_y)
                if dist > 0:
                    sx[i, j] = dz * step_x / (dist * dist)
                    sy[i, j] = dz * step_y / (dist * dist)
        self.bed_slope_x = sx
        self.bed_slope_y = sy

    def _compute_flow_path_distance(self):
        """Catchment length s along the flow network (paper §2.3), not geometric edge distance."""
        rows, cols = self.shape
        dist = np.zeros(self.shape, dtype=np.float64)
        flat_idx = np.argsort(self.dem_corrected.ravel())  # low → high elevation
        for flat in flat_idx:
            i, j = divmod(int(flat), cols)
            if not self.mask[i, j]:
                continue
            ni, nj = self.down_i[i, j], self.down_j[i, j]
            if ni >= 0:
                step = self.dx if ni == i or nj == j else self.diagonal_distance
                dist[i, j] = dist[ni, nj] + step
        self.dist_to_outlet = np.where(self.mask, dist, np.nan)

    def _flow_accumulation(self, input_data):
        """Helper function for multi-directional sweeping flow accumulation."""
        accum = np.array(input_data, dtype=np.float64)
        accum[~self.mask] = 0

        max_iterations = 15
        tolerance = self.cell_area * 1e-9 if self.cell_area > 0 else 1e-12

        for iteration in range(max_iterations):
            accum_old = accum.copy()

            directions = [
                (range(1, self.shape[0]-1), range(1, self.shape[1]-1)),
                (range(self.shape[0]-2, 0, -1), range(self.shape[1]-2, 0, -1)),
                (range(1, self.shape[0]-1), range(self.shape[1]-2, 0, -1)),
                (range(self.shape[0]-2, 0, -1), range(1, self.shape[1]-1))
            ]

            for i_range, j_range in directions:
                for i in i_range:
                    for j in j_range:
                        if not self.mask[i, j]:
                            continue

                        local_contrib = input_data[i, j]
                        upstream_contrib = 0.0
                        current_elev = self.dem_corrected[i, j]
                        flow_from_cells = []

                        for di in [-1, 0, 1]:
                            for dj in [-1, 0, 1]:
                                if di == 0 and dj == 0: continue
                                ni, nj = i + di, j + dj
                                if (0 <= ni < self.shape[0] and 0 <= nj < self.shape[1] and self.mask[ni, nj]):
                                    neighbor_elev = self.dem_corrected[ni, nj]
                                    if neighbor_elev > current_elev:
                                        distance = self.dx if (di == 0 or dj == 0) else self.diagonal_distance
                                        raw_slope = (neighbor_elev - current_elev) / distance
                                        slope = raw_slope if raw_slope > 0 else self.min_slope_connect
                                        flow_from_cells.append((ni, nj, slope))

                        if flow_from_cells:
                            total_slope = sum(slope for _, _, slope in flow_from_cells)
                            if total_slope > 1e-9:
                                for ni, nj, slope in flow_from_cells:
                                    weight = slope / total_slope
                                    upstream_contrib += accum[ni, nj] * weight

                        accum[i, j] = local_contrib + upstream_contrib

            if np.nanmax(np.abs(accum - accum_old)) < tolerance:
                break

        return np.where(self.mask, accum, np.nan)

    def _flow_accumulation_topdown(self, input_data):
        """Efficient flow accumulation by processing cells in descending elevation order.
        Each cell distributes its runoff to all lower neighbours proportional to
        positive slope. Assumes DEM has been hydrologically corrected so that
        at least one lower neighbour exists except at outlets.
        """
        rows, cols = self.shape
        accum = np.array(input_data, dtype=np.float64)
        # Pre-compute lists of lower neighbours and weights ------------------
        neighbour_offsets = [(-1, 0), (1, 0), (0, -1), (0, 1),
                             (-1, -1), (-1, 1), (1, -1), (1, 1)]
        # Flatten indices sorted by elevation high→low
        flat_idx = np.argsort(self.dem_corrected.ravel())[::-1]
        for flat in flat_idx:
            i, j = divmod(int(flat), cols)
            if not self.mask[i, j]:
                continue
            zc = self.dem_corrected[i, j]
            total_pos_slope = 0.0
            neigh_list = []
            for di, dj in neighbour_offsets:
                ni, nj = i + di, j + dj
                if 0 <= ni < rows and 0 <= nj < cols and self.mask[ni, nj]:
                    dz = zc - self.dem_corrected[ni, nj]
                    if dz > 0:  # lower neighbour
                        dist = self.dx if di == 0 or dj == 0 else self.diagonal_distance
                        slope = dz / dist
                        if slope > self.min_slope_connect:
                            total_pos_slope += slope
                            neigh_list.append((ni, nj, slope))
            if total_pos_slope == 0:
                continue  # pit/outlet
            # distribute
            for ni, nj, slope in neigh_list:
                w = slope / total_pos_slope
                accum[ni, nj] += accum[i, j] * w
        return np.where(self.mask, accum, np.nan)

    def _d8_flow_accumulation_topdown(self, input_data):
        """D8 accumulation: all upstream flow to single steepest-descent neighbour."""
        rows, cols = self.shape
        accum = np.array(input_data, dtype=np.float64)
        neighbour_offsets = [(-1, 0), (1, 0), (0, -1), (0, 1),
                             (-1, -1), (-1, 1), (1, -1), (1, 1)]
        flat_idx = np.argsort(self.dem_corrected.ravel())[::-1]
        for flat in flat_idx:
            i, j = divmod(int(flat), cols)
            if not self.mask[i, j]:
                continue
            zc = self.dem_corrected[i, j]
            best_slope = 0.0
            best = None
            for di, dj in neighbour_offsets:
                ni, nj = i + di, j + dj
                if 0 <= ni < rows and 0 <= nj < cols and self.mask[ni, nj]:
                    dz = zc - self.dem_corrected[ni, nj]
                    if dz > 0:
                        dist = self.dx if di == 0 or dj == 0 else self.diagonal_distance
                        slope = dz / dist
                        if slope > best_slope:
                            best_slope = slope
                            best = (ni, nj)
            if best is not None:
                accum[best[0], best[1]] += accum[i, j]
        return np.where(self.mask, accum, np.nan)

    def _report_routing_conservation(self):
        """Report routability (cells with no lower neighbour) and runoff conservation."""
        if not hasattr(self, 'down_i'):
            return
        interior = self.mask.copy()
        interior[0, :] = interior[-1, :] = interior[:, 0] = interior[:, -1] = False
        no_lower = interior & (self.down_i < 0)
        n_no_lower = int(np.sum(no_lower))
        n_interior = int(np.sum(interior))
        local_q = np.where(self.mask, np.maximum(self.net_rainfall, 0) * self.cell_area, 0.0)
        total_runoff = float(np.nansum(local_q))
        max_q = float(np.nanmax(self.flow_accum)) if self.flow_accum is not None else 0.0
        conserved = (max_q / total_runoff * 100.0) if total_runoff > 0 else 0.0
        max_cells = (max_q / (np.nanmax(local_q[local_q > 0]) if np.any(local_q > 0) else 1.0))
        print(
            f"Routing check: {n_no_lower}/{n_interior} interior cells without lower neighbour "
            f"({n_no_lower / max(n_interior, 1) * 100:.2f}%); "
            f"max accumulated Q = {max_q:.1f} m3/s of {total_runoff:.1f} m3/s total runoff "
            f"({conserved:.1f}% conserved at peak cell, ~{max_cells:.0f} upstream cells)"
        )
        self.n_cells_no_lower = n_no_lower
        self.runoff_total_m3s = total_runoff
        self.runoff_conserved_frac = conserved / 100.0

    def _compute_topographic_drainage_area(self):
        """D8 upslope cell count (1 per cell); used to mask hillslope ponding."""
        unit = np.where(self.mask, 1.0, 0.0)
        if NUMBA_AVAILABLE:
            acc = _d8_flow_accumulation_jit(
                self.dem_corrected, unit, self.mask, self.dx, self.diagonal_distance
            )
        else:
            acc = self._d8_flow_accumulation_topdown(unit)
        self.drainage_area = np.where(self.mask, acc, np.nan)

    def _stream_burn(self):
        """Carve minimum channel depth along high D8 accumulation (dendritic routing)."""
        burn_depth = float(cfg.get('stream_burn_depth', 0.0))
        if burn_depth <= 0:
            return
        pct = float(cfg.get('stream_burn_percentile', 92))
        unit = np.where(self.mask, self.cell_area, 0.0)
        if NUMBA_AVAILABLE:
            acc = _d8_flow_accumulation_jit(
                self.dem_corrected, unit, self.mask, self.dx, self.diagonal_distance
            )
        else:
            acc = self._d8_flow_accumulation_topdown(unit)
        finite = acc[self.mask & np.isfinite(acc)]
        if finite.size < 10:
            return
        thr = float(np.percentile(finite, pct))
        channel = (acc >= thr) & self.mask
        n_ch = int(np.sum(channel))
        if n_ch == 0:
            return
        self.dem_corrected = np.where(
            channel,
            self.dem_corrected - burn_depth,
            self.dem_corrected,
        )
        print(f"Stream burn: {n_ch} cells (>= p{pct:.0f} unit acc), depth={burn_depth:.2f} m")
        self._compute_steepest_descent_flow()

    def fast_flow_accumulation_sweep(self):
        """
        Multi-directional sweeping flow accumulation with proper area scaling.
        """
        print("Computing flow accumulation using fast sweeping...")

        # Flow accumulation in m³/s: rainfall (m/s) × cell_area (m²)
        rainfall_volume = np.where(np.isnan(self.net_rainfall), 0, self.net_rainfall)
        # Use slightly lower upper-bound to curb unrealistically large per-cell source
        rainfall_volume = np.clip(rainfall_volume, 0, 1e-4) * self.cell_area

        use_d8 = bool(cfg.get('use_d8_accumulation', True))
        if use_d8:
            print("Computing D8 steepest-descent flow accumulation...")
            if NUMBA_AVAILABLE:
                self.flow_accum = _d8_flow_accumulation_jit(
                    self.dem_corrected,
                    rainfall_volume,
                    self.mask,
                    self.dx,
                    self.diagonal_distance,
                )
            else:
                self.flow_accum = self._d8_flow_accumulation_topdown(rainfall_volume)
        elif NUMBA_AVAILABLE:
            self.flow_accum = _topdown_flow_accumulation_jit(
                self.dem_corrected,
                rainfall_volume,
                self.mask,
                self.dx,
                self.diagonal_distance,
                self.min_slope_connect,
            )
        else:
            self.flow_accum = self._flow_accumulation_topdown(rainfall_volume)

        print(f"Final accumulation statistics - min: {np.nanmin(self.flow_accum):.2e}, "
              f"max: {np.nanmax(self.flow_accum):.2e}, std: {np.nanstd(self.flow_accum):.2e} m3/s")
        return self.flow_accum

    def invert_flow_accumulation(self):
        """
        Invert flow accumulation to flow height using Manning's equation with proper scaling.
        Manning equation: Q = (1/n) * A * R^(2/3) * S^(1/2)
        For wide channels: R ≈ h, A = h * width
        Rearranging: h = (Q * n / (width * S^(1/2)))^(3/5)
        """
        print("Inverting flow accumulation to flow height...")

        # Downslope magnitude along the flow-direction network (paper §2.2, Manning inversion)
        if hasattr(self, 'flow_slope') and self.flow_slope is not None:
            slope = self.flow_slope.copy()
        elif hasattr(self, 'external_slope') and self.external_slope is not None:
            slope = self.external_slope.copy()
        else:
            self._compute_steepest_descent_flow()
            slope = self.flow_slope.copy()
        slope = np.maximum(slope, self.min_slope)

        if cfg.get('smooth_discharge', False) and self.flow_accum is not None:
            q_size = int(cfg.get('smooth_discharge_size', 3))
            q_smooth = uniform_filter(
                np.where(self.mask, self.flow_accum, 0), size=q_size, mode='nearest'
            )
            self.flow_accum = np.where(self.mask, q_smooth, np.nan)

        # Convert total discharge to discharge per unit width
        # For a grid cell, assume flow width = dx (cell width)
        discharge_per_width = np.where(self.flow_accum > 0, self.flow_accum / self.dx, 0)

        # Tighter cap reduces overshoot in narrow cells
        max_discharge_per_width = 1000 if self.dx >= 200 else 500
        discharge_per_width = np.clip(discharge_per_width, 0, max_discharge_per_width)

        # Manning's equation inversion with numerical stability
        manning_term = self.manning_n / np.sqrt(slope)
        manning_term = np.clip(manning_term, 1e-3, 200)  # Allow higher Manning term for coarse resolution

        # h = (q * n / sqrt(s))^(3/5) where q is discharge per unit width
        base_term = discharge_per_width * manning_term
        base_term = np.clip(base_term, 0, 1e3)

        self.flow_height = base_term ** (3/5)
        self.flow_height = np.where(self.mask & (self.flow_height > 0), self.flow_height, 0)
        self.flow_height = np.clip(self.flow_height, 0, self.max_flow_height)
        if cfg.get('smooth_flow_height', False):
            h_size = int(cfg.get('smooth_flow_height_size', 3))
            h_med = median_filter(
                np.where(self.mask, self.flow_height, 0), size=h_size, mode='nearest'
            )
            self.flow_height = np.where(self.mask, h_med, np.nan)
        self.flow_height[~self.mask] = np.nan
        self._mask_hillslope_by_discharge()

        print(f"Flow height statistics - min: {np.nanmin(self.flow_height):.4f}, "
              f"max: {np.nanmax(self.flow_height):.4f}, mean: {np.nanmean(self.flow_height):.4f}m")
        return self.flow_height

    def _mask_hillslope_by_discharge(self):
        """Reduce hillslope ponding: hard drainage mask and/or soft slope taper."""
        pct = float(cfg.get('drainage_area_percentile', 0))
        if pct > 0 and self.drainage_area is not None:
            da = self.drainage_area[self.mask & np.isfinite(self.drainage_area)]
            if da.size >= 10:
                thr = float(np.percentile(da, pct))
                dry = self.mask & (self.drainage_area < thr)
                n_dry = int(np.sum(dry & (self.flow_height > 0)))
                self.flow_height = np.where(dry, 0.0, self.flow_height)
                if n_dry:
                    print(
                        f"Drainage mask: dry {n_dry} cells with upstream area < p{pct:.0f} "
                        f"({thr:.0f} cells)"
                    )

        taper = float(cfg.get('hillslope_slope_taper', 0))
        if taper > 0 and hasattr(self, 'flow_slope'):
            w = np.clip(self.flow_slope / taper, 0.0, 1.0)
            self.flow_height = np.where(self.mask, self.flow_height * w, self.flow_height)
            print(f"Slope taper: scale h by min(1, slope/{taper}) on hillslopes")

        factor = float(cfg.get('channel_upstream_factor', 0))
        if factor > 0 and self.flow_accum is not None:
            local_q = np.maximum(self.net_rainfall, 0) * self.cell_area
            dry = self.mask & (self.flow_accum < factor * np.maximum(local_q, 1e-12))
            n_dry = int(np.sum(dry & (self.flow_height > 0)))
            self.flow_height = np.where(dry, 0.0, self.flow_height)
            if n_dry:
                print(
                    f"Upstream mask: dry {n_dry} cells with Q < {factor:.1f}x local rainfall"
                )

    def adaptive_diffusive_solver(self, max_iterations=None):
        """
        Adaptive diffusive wave solver (paper §2.4, Eq. 15–19).
        Velocity from the momentum balance (friction u|u|/h^(2/3) -> u ∝ h^(2/3)),
        mass update on h^(5/3) so that discharge (not depth) is conserved.
        Time stepping follows the paper's gradually-decreasing artificial
        velocity: the advective fraction is ramped linearly from a large
        initial value down to the physical one.
        """
        if not cfg.get('use_diffusive_solver', True):
            print("Skipping diffusive solver (use_diffusive_solver=false)")
            self.velocity = None
            self._mask_hillslope_by_discharge()
            return self.flow_height

        print("Running adaptive diffusive solver for final inundation...")
        if max_iterations is None:
            max_iterations = int(cfg.get('diffusive_max_iterations', 120))
        min_iterations = int(cfg.get('diffusive_min_iterations', 30))

        # CFL-based initial step; the artificial-velocity ramp starts large.
        initial_dt = min(0.01, self.dx / (self.max_velocity * 10))
        print(f"Using initial time step: {initial_dt:.4f}s (based on {self.dx:.0f}m resolution)")

        # Initialize with the Manning-inverted flow heights.
        h = np.where(self.mask & (self.flow_height > 0), self.flow_height, 1e-3)
        h = np.where(self.mask, np.clip(h, 1e-3, self.max_flow_height * 0.5), np.nan)
        h = h.astype(np.float64)

        # Bed slope components along the D8 network (gravity term of Eq. 15/16)
        if not hasattr(self, 'bed_slope_x'):
            self._compute_steepest_descent_flow()

        u_x = u_y = np.zeros(self.shape, dtype=np.float64)
        for iteration in range(max_iterations):
            h_prev = h.copy()

            h_limited = np.clip(h, 1e-6, self.max_flow_height)
            h_squared_limited = np.clip(h_limited**2, 1e-12, self.max_flow_height**2)
            grad_h2x, grad_h2y = self.compute_gradients(0.5 * h_squared_limited)

            # Driving gradient: -dz/dx - d(h^2/2)/dx (Eq. 17 term in brackets)
            term_x = np.clip(self.bed_slope_x - grad_h2x, -5, 5)
            term_y = np.clip(self.bed_slope_y - grad_h2y, -5, 5)

            manning_limited = np.clip(self.manning_n, 0.01, 1.0)
            # Physically consistent exponent: friction u|u|/h^(2/3) (Eq. 15/16)
            # implies u = sqrt(h^(2/3)/n * grad), i.e. q ∝ h^(7/3). The h^(3/2)
            # printed in Eq. 17 is inconsistent with the friction term.
            h_vel = np.clip(h_limited**(2.0 / 3.0), 1e-9, 1e4)

            vel_factor_x = h_vel / manning_limited * np.maximum(term_x, 0)
            vel_factor_y = h_vel / manning_limited * np.maximum(term_y, 0)
            vel_factor_x = np.clip(vel_factor_x, 0, self.max_velocity**2)
            vel_factor_y = np.clip(vel_factor_y, 0, self.max_velocity**2)
            u_x = np.clip(np.sqrt(np.where(self.mask, vel_factor_x, 0)), 0, self.max_velocity)
            u_y = np.clip(np.sqrt(np.where(self.mask, vel_factor_y, 0)), 0, self.max_velocity)

            # Discharge per unit width carried on h^(5/3) (Eq. 19)
            h_pow = np.clip(h_limited**(5.0 / 3.0), 1e-15, 1e8)
            q_x = h_pow * u_x
            q_y = h_pow * u_y

            div_qx = np.zeros_like(h)
            div_qy = np.zeros_like(h)
            div_qx[:, 1:-1] = np.where(
                self.mask[:, 1:-1], (q_x[:, 2:] - q_x[:, :-2]) / (2 * self.dx), 0
            )
            div_qy[1:-1, :] = np.where(
                self.mask[1:-1, :], (q_y[2:, :] - q_y[:-2, :]) / (2 * self.dx), 0
            )
            max_div = 2.0 / self.dx
            div_qx = np.clip(div_qx, -max_div, max_div)
            div_qy = np.clip(div_qy, -max_div, max_div)

            source = np.where(self.mask, np.maximum(0, self.rainfall - self.infiltration), 0)
            source = np.clip(source, 0, 1e-5)

            # Gradually decreasing artificial velocity (paper §2.4): ramp the
            # advective time step linearly from `boost` x down to the physical dt.
            boost0 = float(cfg.get('diffusive_dt_boost', 20.0))
            frac = iteration / max(max_iterations - 1, 1)
            dt = initial_dt * (1.0 + (boost0 - 1.0) * (1.0 - frac))

            h_update = dt * (div_qx + div_qy + source)
            max_update = self.max_flow_height * 0.05
            h_update = np.clip(h_update, -max_update, max_update)

            h_new_pow = np.clip(h_pow + h_update, 1e-15, 1e8)
            h_new = np.clip(h_new_pow**(3.0 / 5.0), 1e-6, self.max_flow_height)
            h = np.where(self.mask, h_new, np.nan)

            valid_mask = self.mask & ~np.isnan(h) & ~np.isnan(h_prev)
            if iteration >= min_iterations and np.any(valid_mask):
                max_change = np.max(np.abs(h[valid_mask] - h_prev[valid_mask]))
                if max_change < 5e-5:
                    print(f"Diffusive solver converged after {iteration + 1} iterations")
                    break

        self.flow_height = np.where(self.mask, np.clip(h, 0, self.max_flow_height), np.nan)
        self.velocity = np.stack([np.clip(u_x, 0, self.max_velocity),
                                 np.clip(u_y, 0, self.max_velocity)], axis=-1)
        self.velocity[~self.mask] = np.nan
        self._mask_hillslope_by_discharge()

        print(f"Final flow height - min: {np.nanmin(self.flow_height):.4f}, "
              f"max: {np.nanmax(self.flow_height):.4f}, mean: {np.nanmean(self.flow_height):.4f}m")

        return self.flow_height

    def compute_arrival_time(self):
        """Travel time from headwaters along D8 flow paths (Bout et al. Fig. 6B).

        Propagates downstream using Manning velocity from peak flow height and
        bed slope, or diffusive-solver velocity when available.
        """
        print("Computing flood arrival times (upstream routing)...")

        if not hasattr(self, 'down_i'):
            self._compute_steepest_descent_flow()

        h = np.where(self.mask, np.clip(self.flow_height, 1e-3, self.max_flow_height), 0.0)
        slope = np.maximum(self.flow_slope, self.min_slope)
        manning = np.clip(self.manning_n, 0.01, 1.0)
        v = (1.0 / manning) * np.power(h, 2.0 / 3.0) * np.sqrt(slope)
        if hasattr(self, 'velocity') and self.velocity is not None:
            v_solver = np.sqrt(self.velocity[..., 0] ** 2 + self.velocity[..., 1] ** 2)
            v = np.where(v_solver > 1e-4, v_solver, v)
        min_speed = 0.1 if self.dx >= 200 else 0.05
        v = np.clip(np.where(self.mask, v, 0.0), min_speed, self.max_velocity)

        rows, cols = self.shape
        arrival = np.zeros(self.shape, dtype=np.float64)
        neighbour_offsets = [(-1, 0), (1, 0), (0, -1), (0, 1),
                             (-1, -1), (-1, 1), (1, -1), (1, 1)]

        # Headwaters → outlets: process high elevation first
        flat_idx = np.argsort(self.dem_corrected.ravel())[::-1]
        for flat in flat_idx:
            i, j = divmod(int(flat), cols)
            if not self.mask[i, j]:
                arrival[i, j] = np.nan
                continue

            max_t = 0.0
            has_upstream = False
            for di, dj in neighbour_offsets:
                ni, nj = i + di, j + dj
                if 0 <= ni < rows and 0 <= nj < cols and self.mask[ni, nj]:
                    if self.down_i[ni, nj] == i and self.down_j[ni, nj] == j:
                        step = self.dx if (di == 0 or dj == 0) else self.diagonal_distance
                        max_t = max(max_t, arrival[ni, nj] + step / v[ni, nj])
                        has_upstream = True

            arrival[i, j] = max_t if has_upstream else 0.0

        arrival[~self.mask] = np.nan
        finite = arrival[np.isfinite(arrival)]
        if finite.size:
            print(
                f"Arrival time - min: {np.min(finite):.1f}s, max: {np.max(finite):.1f}s, "
                f"p95: {np.percentile(finite, 95):.1f}s"
            )
        return np.clip(arrival, 0, 86400)

    def run(self):
        """Execute the complete SFFS simulation with resolution-aware processing."""
        print(f"Starting SFFS simulation for {self.dx:.0f}m resolution data...")

        # Step 1: Hydrological DEM correction (monotone reconstruction; paper §2.1, Eq. 21)
        if use_taudem:
            print("Hydrological DEM correction: already done via TauDEM")
            self.dem_corrected = self.dem.copy()
        else:
            delta = float(cfg.get('dem_epsilon_delta', 1e-4))
            print(f"Applying monotone DEM reconstruction (Eq. 21, delta={delta:.0e} m/cell)...")
            corrected = hydro_correct_dem(
                np.where(self.mask, self.dem, np.nan), delta=delta, nodata=np.nan
            )
            self.dem_corrected = np.where(self.mask, corrected, np.nan)

        # Step 2: Flow-direction network (shared by accumulation, Manning, f_ss)
        self._compute_steepest_descent_flow()
        self._compute_topographic_drainage_area()

        # Step 2a: Optional stream burning before rainfall-driven accumulation
        self._stream_burn()

        # Step 2b: Fast steady-state flow accumulation
        self.fast_flow_accumulation_sweep()

        # Verification: routability and runoff conservation after Eq. 21 correction
        self._report_routing_conservation()

        # Step 2b: Apply partial steady-state compensation (paper §2.3)
        self._apply_partial_steady_state_compensation()

        # Step 3: Invert flow accumulation to get an initial flow height
        # This serves as a starting guess for the diffusive solver.
        self.invert_flow_accumulation()

        # Step 4: Adaptive diffusive solver for pressure-driven inundation (paper §2.4, Eq. 19)
        self.adaptive_diffusive_solver()

        # Step 5: Compute arrival time
        arrival_time = self.compute_arrival_time()

        print("SFFS simulation completed successfully!")

        return {
            'flow_height': self.flow_height,
            'velocity': self.velocity,
            'discharge': self.flow_accum,
            'arrival_time': arrival_time,
            'flow_accumulation': self.flow_accum,
            'manning_n': self.manning_n,
            'f_ss': self.f_ss,
            'dem_corrected': self.dem_corrected,
            'spatial_resolution': self.dx
        }

    def _apply_partial_steady_state_compensation(self):
        """Compensation factor f_ss per paper §2.3, Eq. 4–14.

        For each cell the catchment shape parameter b is solved from the two
        conditions on the unit-count accumulation AF(1):
          <s>   = dx * AF(AF(1)) / AF(1)          (Eq. 5)
          1     = AF(1) * (dx / s_max)^(1+b)      (Eq. 6)
        giving b = ln(AF(1)) / ln(s_max / dx) - 1  (per cell).
        With s_ss the steady-state travel distance (v * T),
          f_ss = CDF(s_ss / s_max) = (s_ss / s_max)^(1+b)   when s_max > s_ss
          f_ss = 1                                            otherwise
        and the compensated peak discharge q_c = f_ss * AF(dx^2 * R)  (Eq. 14).
        """
        # Flow-path distance to outlet s (needed for s_max and the report)
        if self.dist_to_outlet is None:
            if not hasattr(self, 'down_i'):
                self._compute_steepest_descent_flow()
            self._compute_flow_path_distance()

        # Per-cell b from the unit-count accumulation (already in drainage_area)
        unit_count = self.drainage_area  # AF(1) in cell counts, >=1 inside mask
        if unit_count is None:
            print("Skipping partial steady-state compensation (no unit accumulation)")
            return

        d = self.dist_to_outlet
        d_finite = d[np.isfinite(d) & self.mask]
        if d_finite.size == 0:
            print("Skipping partial steady-state compensation (empty distance field)")
            return
        s_pct = float(cfg.get('s_max_percentile', 99))
        s_max = float(np.percentile(d_finite, min(max(s_pct, 0), 100)))
        if s_pct >= 99.5:
            s_max = max(s_max, float(np.nanmax(d_finite)))
        if not np.isfinite(s_max) or s_max < self.dx:
            s_max = float(np.nanmax(d_finite))
        if not np.isfinite(s_max) or s_max <= 0:
            print("Skipping partial steady-state compensation (invalid distance field)")
            return
        self.s_max = s_max

        v_mean = float(cfg.get('steady_state_velocity', 0.5))
        s_ss = v_mean * self.event_duration
        self.s_ss = s_ss

        # Per-cell catchment shape parameter b (Eq. 6); AF(1) >= 1
        af1 = np.maximum(unit_count, 1.0)
        with np.errstate(divide='ignore', invalid='ignore'):
            b_cell = np.log(af1) / np.log(s_max / self.dx) - 1.0
        b_cell = np.where(self.mask & np.isfinite(b_cell), b_cell, 0.0)
        b_cell = np.clip(b_cell, -0.99, 5.0)
        self.b_parameter = np.where(self.mask, b_cell, np.nan)

        if s_max <= s_ss:
            f_ss = np.ones(self.shape, dtype=np.float64)
            print(
                f"Partial steady-state: s_max={s_max:.0f}m <= s_ss={s_ss:.0f}m "
                f"(v={v_mean:.2f} m/s, T={self.event_duration:.0f}s) -> f_ss=1 (full steady state)"
            )
        else:
            ratio = np.clip(s_ss / s_max, 0.0, 1.0)
            f_ss = np.power(ratio, 1.0 + b_cell)  # CDF(s_ss/s_max) = ratio^(1+b)
            f_ss = np.clip(f_ss, 0.05, 1.0)
            print(
                f"Partial steady-state: per-cell b (median "
                f"{np.nanmedian(self.b_parameter):.2f}), s_max={s_max:.0f}m, "
                f"s_ss={s_ss:.0f}m -> f_ss=CDF(s_ss/s_max), "
                f"median f_ss={np.nanmedian(f_ss[self.mask]):.3f}"
            )
        self.f_ss = np.where(self.mask, f_ss, np.nan)

        # Compensated peak discharge (Eq. 14)
        self.flow_accum *= np.where(self.mask, self.f_ss, 1.0)

def _hillshade(dem: np.ndarray, mask: np.ndarray, dx: float) -> np.ndarray:
    z = np.where(mask, dem, np.nanmedian(dem[mask]))
    gy, gx = np.gradient(z, dx, dx)
    slope = np.pi / 2.0 - np.arctan(np.hypot(gx, gy))
    aspect = np.arctan2(-gx, gy)
    hs = (np.sin(45 * np.pi / 180) * np.sin(slope) +
          np.cos(45 * np.pi / 180) * np.cos(slope) *
          np.cos(225 * np.pi / 180 - aspect))
    hs = (hs - np.nanmin(hs)) / max(np.nanmax(hs) - np.nanmin(hs), 1e-9)
    return np.clip(hs, 0, 1)


def visualize_results(results, output_directory, dem_arr=None, mask=None, dx=30.0, aspect='equal'):
    """2×3 summary plus channel overlay on DEM hillshade.

    Panels: linear depth, flood surface draped on hillshade (visual flood-map
    check), discharge, compensation factor f_ss, Manning n, arrival time.
    """
    fig, axes = plt.subplots(2, 3, figsize=(16, 10))
    ax_flat = axes.ravel()
    event_dur = float(cfg.get('event_duration', 3600))

    panels = [
        ('flow_height', 'Peak Flow Height (m)', 'Blues',
         lambda a: np.where(a > 1e-4, a, np.nan), 'flow_height'),
        ('discharge', 'Discharge D (log10 m³/s)', 'viridis',
         lambda a: np.where(a > 0, np.log10(np.maximum(a, 1e-10)), np.nan), None),
        ('f_ss', 'Partial steady-state f_ss (-)', 'cividis',
         lambda a: np.where(np.isfinite(a), a, np.nan), None),
        ('manning_n', "Manning n (s m$^{-1/3}$)", 'YlOrBr',
         lambda a: a, None),
        ('arrival_time', 'Flood Arrival Time (s)', 'plasma',
         lambda a: np.where(np.isfinite(a), a, np.nan), 'arrival'),
    ]

    # Panel 1: linear flow height
    ax = ax_flat[0]
    key, title, cmap, transform, kind = panels[0]
    data = transform(results[key])
    vmax = np.nanpercentile(data, 95) if np.any(np.isfinite(data)) else None
    vmin = np.nanpercentile(data, 5) if np.any(np.isfinite(data)) else None
    im = ax.imshow(data, cmap=cmap, vmin=vmin, vmax=vmax, aspect=aspect)
    ax.set_title(title); ax.set_xticks([]); ax.set_yticks([])
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)

    # Panel 2: flood surface draped over DEM hillshade (the "does it look like
    # a flood" check the user cares about).
    ax = ax_flat[1]
    if dem_arr is not None and mask is not None and 'flow_height' in results:
        hs = _hillshade(dem_arr, mask, dx)
        ax.imshow(hs, cmap='gray', vmin=0, vmax=1, aspect=aspect)
        h = results['flow_height']
        ov = np.ma.masked_where(~(mask & (h > 0.02)), h)
        hv = h[mask & (h > 0.02)]
        vmax_h = np.nanpercentile(hv, 98) if hv.size else 1.0
        im = ax.imshow(ov, cmap='Blues', vmin=0, vmax=max(vmax_h, 1e-3),
                       aspect=aspect, alpha=0.85)
        ax.set_title('Flood surface on hillshade (h > 2 cm)')
        plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label='h (m)')
    else:
        ax.set_visible(False)
    ax.set_xticks([]); ax.set_yticks([])

    # Panels 3-6
    for ax, (key, title, cmap, transform, kind) in zip(ax_flat[2:], panels[1:]):
        if key not in results or results[key] is None:
            ax.set_visible(False)
            continue
        data = transform(results[key])
        if kind == 'arrival':
            vmax, vmin = event_dur, 0
        elif key == 'manning_n':
            vmax = vmin = None
        else:
            vmax = np.nanpercentile(data, 95) if np.any(np.isfinite(data)) else None
            vmin = 0
        im = ax.imshow(data, cmap=cmap, vmin=vmin, vmax=vmax, aspect=aspect)
        ax.set_title(title); ax.set_xticks([]); ax.set_yticks([])
        plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    plt.tight_layout()
    fig_path = os.path.join(output_directory, 'sffs_results.png')
    plt.savefig(fig_path, dpi=150, bbox_inches='tight')
    plt.close()
    print('Saved summary figure to:', fig_path)

    if dem_arr is not None and mask is not None and 'flow_height' in results:
        h = results['flow_height']
        q = results.get('discharge')
        hs = _hillshade(dem_arr, mask, dx)
        if q is not None and np.any(q[mask] > 0):
            q_thr = np.nanpercentile(q[mask & (q > 0)], 75)
            channel = mask & (q >= q_thr) & (h > 0)
            overlay_title = 'DEM hillshade + discharge network (Q ≥ p75, h colour)'
        else:
            ch_thr = np.nanpercentile(h[mask & (h > 0)], 85) if np.any(h[mask] > 0) else 0
            channel = mask & (h >= ch_thr) & (h > 0)
            overlay_title = 'DEM hillshade + channel mask (h ≥ p85)'
        fig2, ax = plt.subplots(1, 1, figsize=(8, 7))
        ax.imshow(hs, cmap='gray', vmin=0, vmax=1, aspect=aspect)
        ov = np.ma.masked_where(~channel, h)
        h_ch = h[channel]
        vmax_h = np.nanpercentile(h_ch, 98) if h_ch.size else 1.0
        im = ax.imshow(ov, cmap='YlOrRd', vmin=0, vmax=max(vmax_h, 1e-3),
                       aspect=aspect, alpha=0.85)
        ax.set_title(overlay_title)
        ax.set_xticks([])
        ax.set_yticks([])
        plt.colorbar(im, ax=ax, fraction=0.046, label='h (m)')
        ch_path = os.path.join(output_directory, 'sffs_channel_overlay.png')
        plt.savefig(ch_path, dpi=150, bbox_inches='tight')
        plt.close()
        print('Saved channel overlay to:', ch_path)

    return fig_path


def main():
    event_duration = int(cfg.get('event_duration', 3600))
    print(f"Event duration: {event_duration} seconds")

    sffs = SFFS(dem, rainfall, manning_n, dx, event_duration, infiltration)
    return sffs, sffs.run()


if __name__ == '__main__':
    sffs, results = main()

    # Restore NaN mask for outputs
    for k in ['flow_height', 'arrival_time', 'discharge', 'flow_accumulation', 'manning_n', 'f_ss']:
        if k in results and results[k] is not None:
            arr = results[k]
            arr[nan_mask] = np.nan
            results[k] = arr

    if results.get('velocity') is not None:
        results['velocity'][nan_mask] = np.nan

    # 8. Mass Balance Validation (consistent units: m3)
    print("\n=== Mass Balance Validation (m3) ===")
    # In: integral of net rainfall rate over domain and event duration.
    total_rainfall_volume = np.nansum(sffs.net_rainfall) * sffs.event_duration * sffs.cell_area
    # Stored: integral of peak flow height over domain (upper bound on residence).
    total_stored_volume = np.nansum(results['flow_height']) * sffs.cell_area
    # Out: integral of steady-state discharge leaving the domain over the event.
    # At a steady state the flux through the outlet equals the accumulated
    # upstream runoff, so sum the (un-clipped) accumulation on edge cells that
    # have no lower interior neighbour, times duration.
    edge = np.zeros(sffs.shape, dtype=bool)
    edge[0, :] = edge[-1, :] = edge[:, 0] = edge[:, -1] = True
    edge_outlet = edge & sffs.mask
    outlet_volume = np.nansum(results['flow_accumulation'][edge_outlet]) * sffs.event_duration

    print(f"Rainfall input volume (R*T*A):              {total_rainfall_volume:,.0f} m3")
    print(f"Peak stored surface volume (h*A):           {total_stored_volume:,.0f} m3")
    print(f"Steady-state outlet volume (Q_edge*T):      {outlet_volume:,.0f} m3")

    if total_rainfall_volume > 0:
        closure = (total_stored_volume + outlet_volume) / total_rainfall_volume * 100.0
        print(f"Closure (stored + outlet) / input:          {closure:.1f}%")
        resid = total_rainfall_volume - total_stored_volume - outlet_volume
        print(f"Residual (input - stored - outlet):         {resid:,.0f} m3 "
              f"({resid / total_rainfall_volume * 100:.1f}%)")
        # The two terms measure different things and need not sum to 100%:
        # 'stored' is the instantaneous peak surface volume (upper bound on what
        # is ponded at peak), while 'outlet' integrates the *steady-state* edge
        # discharge over the whole event. A closure below 100% means part of the
        # rain either had not yet reached the outlet within the event duration
        # (partial steady state, f_ss < 1) or is stored on hillslopes that never
        # route; above 100% would mean stored and routed volume overlap.
        print("Note: stored = instantaneous peak ponded volume; outlet = steady-state "
              "edge discharge x T. Closure <100% reflects partial steady state "
              "(f_ss<1) plus non-routing hillslope storage; >100% would indicate overlap.")
    else:
        print("No rainfall input volume.")

    # 9. Write results to GeoTIFF
    print("\nWriting results to GeoTIFF files...")
    write_tif_with_nodata(os.path.join(output_dir, 'flow_height.tif'), results['flow_height'], dem_meta)
    write_tif_with_nodata(os.path.join(output_dir, 'arrival_time.tif'), results['arrival_time'], dem_meta)
    write_tif_with_nodata(os.path.join(output_dir, 'discharge.tif'), results['discharge'], dem_meta)
    write_tif_with_nodata(os.path.join(output_dir, 'flow_accumulation.tif'), results['flow_accumulation'], dem_meta)

    print("Results saved successfully!")

    # 10. Display summary statistics
    print("\n=== SFFS Simulation Results Summary ===")
    print(f"Flow Height - Min: {np.nanmin(results['flow_height']):.4f}m, "
          f"Max: {np.nanmax(results['flow_height']):.4f}m, "
          f"Mean: {np.nanmean(results['flow_height']):.4f}m")
    print(f"Arrival Time - Min: {np.nanmin(results['arrival_time']):.1f}s, "
          f"Max: {np.nanmax(results['arrival_time']):.1f}s")
    print(f"Discharge - Min: {np.nanmin(results['discharge']):.2e} m3/s, "
          f"Max: {np.nanmax(results['discharge']):.2e} m3/s")

    fh = results['flow_height']
    qd = results['discharge']
    valid = sffs.mask & np.isfinite(fh) & np.isfinite(qd) & (fh > 0) & (qd > 0)
    if np.sum(valid) > 10:
        corr = float(np.corrcoef(np.log1p(fh[valid]), np.log1p(qd[valid]))[0, 1])
        print(f"Spatial correlation log(h+1) vs log(Q+1): {corr:.3f}")

    visualize_results(results, output_dir, dem_arr=dem, mask=sffs.mask, dx=dx)

    print("\nSFFS simulation completed! All outputs saved to:", output_dir)