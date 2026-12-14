"""Task B: evaluate the diffusive-wave solver on the flatter Copernicus subset.

Runs the SFFS pipeline twice on ``data/dem/copernicus_flat_subset_utm50n.tif``
(median slope ~0.03, flatter than the default steep tile) via the alternative
config ``sffs_config_copernicus_subset.yml``:

  1. solver OFF  -> kinematic baseline (Manning inversion only)
  2. solver ON   -> paper step 4 diffusive-wave refinement

and compares channel volume / peak depth between the two. On the default steep
SRTM tile the solver drains ~95% of the Manning-inverted volume (3.1M -> ~170K
m3) and collapses peak depth to ~0. The question here is whether the flatter
valley floor lets the solver hold a bounded deep steady state instead.

This script only *reads* config files and writes to ``output_copernicus_subset/``;
it never touches the default outputs. The default pipeline is unchanged.
"""
from __future__ import annotations

import importlib.util
import os
import pathlib
import sys

import numpy as np
import rasterio

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

CFG = ROOT / "sffs_config_copernicus_subset.yml"
OUTDIR = ROOT / "output_copernicus_subset"


def run_pipeline(diffusive: bool):
    """Execute test_sffs.py's main() with the subset config, solver toggled."""
    os.environ["SFFS_CONFIG"] = str(CFG)
    # Re-import fresh each call so module-level cfg/env are re-read.
    for mod in list(sys.modules):
        if mod == "test_sffs":
            del sys.modules[mod]
    spec = importlib.util.spec_from_file_location("test_sffs", ROOT / "test_sffs.py")
    ts = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ts)
    ts.cfg["use_diffusive_solver"] = diffusive
    sffs = ts.SFFS(ts.dem, ts.rainfall, ts.manning_n, ts.dx,
                   int(ts.cfg.get("event_duration", 3600)), ts.infiltration)
    results = sffs.run()
    return ts, sffs, results


def summarize(tag, sffs, results):
    h = np.where(sffs.mask, np.nan_to_num(results["flow_height"], nan=0.0), 0.0)
    vol = float(np.nansum(h) * sffs.cell_area)
    peak_h = float(np.nanmax(h))
    wet = float(np.sum((h > 0.02) & sffs.mask) / sffs.mask.sum())
    print(f"  [{tag}] volume={vol:,.0f} m3  peak_h={peak_h:.3f} m  wet_frac={wet:.3f}")
    return vol, peak_h, wet


def main():
    OUTDIR.mkdir(parents=True, exist_ok=True)
    print("=== Task B: diffusive solver on flatter Copernicus subset ===\n")

    print("--- Run 1: diffusive solver OFF (kinematic baseline) ---")
    ts, sffs_off, res_off = run_pipeline(diffusive=False)
    v_off, h_off, w_off = summarize("OFF", sffs_off, res_off)

    print("\n--- Run 2: diffusive solver ON (paper step 4) ---")
    ts, sffs_on, res_on = run_pipeline(diffusive=True)
    v_on, h_on, w_on = summarize("ON", sffs_on, res_on)

    # Persist a small GeoTIFF pair for visual inspection.
    for tag, sffs, res in (("off", sffs_off, res_off), ("on", sffs_on, res_on)):
        meta = dict(ts.dem_meta)
        meta.update(dtype="float32", count=1, nodata=-9999.0)
        arr = np.where(sffs.mask, res["flow_height"], -9999.0).astype("float32")
        with rasterio.open(OUTDIR / f"flow_height_{tag}.tif", "w", **meta) as dst:
            dst.write(arr, 1)

    print("\n=== Comparison ===")
    print(f"  volume ratio  ON/OFF = {v_on / v_off:.3f}" if v_off else "  n/a")
    print(f"  peak_h ratio  ON/OFF = {h_on / h_off:.3f}" if h_off else "  n/a")
    collapse = v_on < 0.5 * v_off
    print(
        f"\n  Interpretation: solver {'STILL COLLAPSES the channel' if collapse else 'RETAINS volume'}"
        f" (ON/OFF volume {v_on / v_off:.2f})" if v_off else ""
    )
    print(
        "  => diffusive solver "
        + ("does NOT hold a bounded deep steady state even on this flatter tile."
           if collapse else
           "holds substantially more volume on this flatter tile than on the steep default.")
    )


if __name__ == "__main__":
    main()
