# README — SFFS (Super-Fast Flood Simulation), Fuzhou SRTM 30 m test case

This repository is a **flat, folder-free snapshot** of a project that implements the *Super-Fast Flood
Simulation* (SFFS / FastFlood) method for rapid flood forecasting, and evaluates it on a real 30 m
SRTM elevation tile near Fuzhou, China.

Everything — code, papers, data, results, and reports — sits **directly in the repository root**.
That is deliberate. See [`FLAT_LAYOUT.md`](FLAT_LAYOUT.md) for the rationale, the naming convention,
and a note on how to reverse the flattening if you want the original directory structure back.

---

## What this project is

The method is described in three papers, all included in this repository:

| File | Paper |
|---|---|
| `PAPER_Bout2022_eartharxiv_breakthrough-in-fast-flood-simulation.{md,html}` | van den Bout et al., *A breakthrough in fast flood simulation* (EarthArXiv preprint) — the SFFS/FastFlood method |
| `PAPER_Bout2023_breakthrough-in-fast-flood-simulation.{md,html}` | van den Bout et al. (2023), journal version — same method, numbered equations |
| `PAPER_Bout2018_validity-of-flow-approximations.{md,html}` | Bout & Jetten (2018) — when kinematic / diffusive / dynamic flow approximations are valid, and how they break down at fine resolution |

The algorithm as coded follows four steps from the 2022/2023 papers:

1. **Steady-state flow accumulation** on a hydrologically corrected DEM (§2.1)
2. **Inversion of flow accumulation** to flow height via Manning's law, `h = (q/Δx · n/√s)^(3/5)` (§2.2)
3. **Compensation for partial steady state**, `f_ss` (§2.3)
4. **Adaptive diffusive-wave solver** to refine pressure-driven inundation (§2.4)

## Study area and data

The DEM is NASA **SRTM GL1** (~30 m), tile `N26E119`, clipped to a ~6.8 × 6.2 km box on the
urban fringe of **Fuzhou, Fujian, China**, then reprojected to **EPSG:32650 (UTM 50N)** so that cell
sizes are in metres (the WGS84 degree grid made `dx ≈ 0` and broke the kinematic scaling).

| File | Role |
|---|---|
| `DATA_SRTM-GL1_N26E119_raw.hgt.gz` | Raw downloaded SRTM tile (source data) |
| `DATA_DEM_fuzhou-srtm30m-utm50n.tif` | Clipped + reprojected DEM, 205 × 225 cells, −3.7 to 101.7 m |
| `INPUT_dem_fuzhou-srtm30m-utm50n.tif` | The DEM actually read by the code at runtime |
| `DATA_DEM_copernicus-glo30-fuzhou-wgs84.tif` | Larger-area Copernicus GLO-30 backup DEM (WGS84, not wired into the pipeline) |
| `INPUT_rainfall-aligned-utm50n.tif` | Rainfall raster aligned to the DEM grid |
| `DATA_DEM_SOURCES.txt` | Provenance and licensing notes for the elevation data |

Rainfall in the current configuration is a **synthetic design storm** (not observed data). The
config uses `rainfall_mode: uniform` with `rain_gain: 2.0`, i.e. an effective **100 mm/h** over a
3600 s event.

## Reproducing the run

The pipeline is a plain Python script; there is no package to install beyond the dependencies below.

```bash
python CODE_script_prepare_fuzhou_dem.py      # download SRTM, clip, reproject, write DEM + rainfall
python CODE_test_sffs_main_pipeline.py        # run SFFS, write results
python CODE_script_verify_accumulation.py     # independent check of the flow-accumulation field
python CODE_script_diagnose_blobbiness.py     # optional: spatial-pattern diagnostics
```

> The scripts in this repository reference the paths of the **original** project layout
> (`input/`, `output/`, `data/dem/`). See `FLAT_LAYOUT.md` for the two-line change needed to run
> them directly from this flat snapshot.

**Dependencies:** Python 3.13, `numpy`, `scipy`, `rasterio`, `matplotlib`, `pyyaml`.
`numba` is optional (the code falls back to pure Python if it is unavailable — see `CROSS_REVIEW_ISSUES.md`).

## Results

`OUTPUT_figure_2x3-panels.png` shows six panels: flow accumulation, flow height (linear and log),
discharge, Manning's *n*, and arrival time. `OUTPUT_figure_dem-hillshade-channel-overlay.png`
overlays the discharge network on a DEM hillshade.

Latest verified run:

| Quantity | Value |
|---|---|
| Peak flow height | 0.004 – 0.559 m (mean 0.025 m) |
| Peak discharge | 0.025 – 3.60 m³/s |
| Arrival time | 0 – 2715 s (p95 ≈ 903 s) |
| Domain | 225 × 205 cells @ 30 m (~6.8 × 6.2 km) |
| Mass-balance "gap" | 75.3 % of rainfall volume not stored on surface |

The raster outputs are `OUTPUT_flow-height.tif`, `OUTPUT_discharge.tif`,
`OUTPUT_flow-accumulation.tif`, and `OUTPUT_arrival-time.tif`.

## Current status — please read this before drawing conclusions

**The pipeline runs end to end and produces every output listed above.** However, an independent
review found that the **flow-accumulation field does not conserve mass**. The depression-filling step
leaves 38.9 % of cells with no strictly lower neighbour (up from 4.7 % before filling), so D8 routing
terminates there and the network gathers only **0.32 %** of the runoff generated across the domain —
a peak of 3.60 m³/s against 1,118 m³/s of generated runoff.

This is the direct cause of the "patchy / blobby" appearance of the flow-height map that motivated
the review: depth degenerates into a thin local-runoff sheet scaled by slope, rather than a
channelised flood surface.

The claim is reproducible without the pipeline — `CODE_script_verify_accumulation.py` re-implements
only the filling and routing steps and prints the diagnostics above. A full, evidence-backed problem
list with line-level references is in [`CROSS_REVIEW_ISSUES.md`](CROSS_REVIEW_ISSUES.md), and a
round-by-round record of the ten optimisation cycles that preceded it is in
[`REPORT_iteration-log-10-rounds.txt`](REPORT_iteration-log-10-rounds.txt).

## Repository contents

All files are in the root. Grouping is by filename prefix:

| Prefix | Meaning |
|---|---|
| `CODE_` | Executable source and configuration |
| `PAPER_` | Reference papers (full text, Markdown + HTML) |
| `DATA_` | Source and backup datasets, plus data provenance notes |
| `INPUT_` | The exact rasters the pipeline reads at runtime |
| `OUTPUT_` | Result rasters and figures produced by the pipeline |
| `REPORT_` | Human-readable run logs and diagnostic records |
| `RESULT_` | Figures produced by the standalone synthetic demo |
| *(no prefix)* | Orientation documents: this README, `FLAT_LAYOUT.md`, `FILE_INDEX.md`, `CROSS_REVIEW_ISSUES.md` |

`FILE_INDEX.md` lists every file with its original path and a one-line description.

## Notes for automated reviewers

This snapshot is laid out flat specifically so that an agent or tool can read the **entire**
repository in one pass without walking a directory tree, and thereby cross-check the
implementation against the papers. Concretely:

- The three papers are present as Markdown **and** HTML, so equations and figures survive either parsing path.
- The exact input rasters and the resulting output rasters are both present, so a reviewer can re-derive or falsify the reported numbers.
- The ten-round optimisation log and the before/after diagnostic numbers are present, so the *history* of the tuning is auditable, not just the final state.
- `CROSS_REVIEW_ISSUES.md` states the known problems up front, so a reviewer can confirm or dispute them rather than rediscovering them.

## Licensing and attribution

- **Elevation data:** NASA SRTM is a US Government product in the public domain. The Copernicus GLO-30 DEM is free to use with attribution to the Copernicus Programme. See `DATA_DEM_SOURCES.txt`.
- **Papers:** see the note in `FLAT_LAYOUT.md` — the `PAPER_*.html` files are publisher/preprint versions redistributed here for review convenience.
- **Project code and results:** no separate license is declared in this snapshot.

This repository is a research snapshot for method verification and cross-review. It is **not**
validated for operational flood forecasting.
