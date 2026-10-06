# FILE_INDEX.md — every file, its original path, and what it is

All files are in the repository root (no folders). Columns:

- **Flat name** — the filename in this repository.
- **Original path** — where the file lived in the project this snapshot was taken from.
- **Description** — what the file is.

Start with `README.md`, then `FLAT_LAYOUT.md` (why there are no folders), then
`CROSS_REVIEW_ISSUES.md` (the known problems, with evidence).

---

## Orientation documents

| Flat name | Original path | Description |
|---|---|---|
| `README.md` | *(new)* | Project overview: method, data, how to run, results, current status. |
| `FLAT_LAYOUT.md` | *(new)* | Rationale for the folder-free layout, naming convention, exclusions, and how to reconstruct the original tree. |
| `FILE_INDEX.md` | *(new)* | This file. Full listing with original paths. |
| `CROSS_REVIEW_ISSUES.md` | *(new)* | Ten documented problems (P1–P10) with reproducible evidence, plus what is sound and a suggested repair order. |

---

## Papers (`PAPER_`)

| Flat name | Original path | Description |
|---|---|---|
| `PAPER_Bout2022_eartharxiv_breakthrough-in-fast-flood-simulation.md` | `boutetal2022_eartharxiv (1).md` | van den Bout et al., *A breakthrough in fast flood simulation* — EarthArXiv preprint, Markdown. Defines the four-step SFFS/FastFlood method. |
| `PAPER_Bout2022_eartharxiv_breakthrough-in-fast-flood-simulation.html` | `boutetal2022_eartharxiv.html` | Same paper, HTML with rendered equations and figures. |
| `PAPER_Bout2023_breakthrough-in-fast-flood-simulation.md` | `Bout2023 (1).md` | Journal version of the method, Markdown. **Its equation numbering is the one cited in `CROSS_REVIEW_ISSUES.md`** (Eq. 1–17, Eq. 21, Appendix A). |
| `PAPER_Bout2023_breakthrough-in-fast-flood-simulation.html` | `Bout2023.html` | Same paper, HTML. |
| `PAPER_Bout2018_validity-of-flow-approximations.md` | `Bout2018 (1).md` | Bout & Jetten (2018), *The validity of flow approximations when simulating catchment-integrated flash floods* — Markdown. Explains why kinematic flow over-connects below 30 m. |
| `PAPER_Bout2018_validity-of-flow-approximations.html` | `Bout2018.html` | Same paper, HTML. |

## Code (`CODE_`)

| Flat name | Original path | Description |
|---|---|---|
| `CODE_test_sffs_main_pipeline.py` | `test_sffs.py` | **Main pipeline.** Contains the `SFFS` class and the full run: input loading, depression filling, flow-direction network, flow accumulation (D8 and multi-directional), `f_ss`, Manning inversion, diffusive solver, arrival time, plotting, and the mass-balance block. |
| `CODE_demo_sffs_synthetic.py` | `demo_sffs_synthetic.py` | Self-contained four-step demo on a synthetic Gaussian hill DEM. Runs without external data; useful as a structural sanity check of the method. |
| `CODE_sffs_config.yml` | `sffs_config.yml` | Runtime configuration. Notable keys: `use_d8_accumulation: true`, `use_diffusive_solver: false`, `rainfall_mode: uniform`, `rain_gain: 2.0`, `manning_min_slope: 0.001`, `stream_burn_depth: 0.5`. |
| `CODE_script_prepare_fuzhou_dem.py` | `scripts/prepare_fuzhou_dem.py` | Downloads SRTM tile `N26E119`, clips the Fuzhou bbox, reprojects to EPSG:32650 at 30 m, writes the DEM plus a synthetic design-storm rainfall raster. |
| `CODE_script_fetch_dem_fuzhou_copernicus.py` | `scripts/fetch_dem_fuzhou.py` | Downloads and clips Copernicus GLO-30 over the wider Fuzhou bbox (WGS84). Not wired into the main pipeline. |
| `CODE_script_make_rainfall.py` | `scripts/make_rainfall.py` | Generates a uniform 50 mm/h rainfall GeoTIFF aligned to the Copernicus grid. Note it targets the WGS84 grid, not the UTM grid the pipeline uses. |
| `CODE_script_diagnose_blobbiness.py` | `scripts/diagnose_blobbiness.py` | Spatial-pattern diagnostics: Moran's I, connected components, speckle fraction, checkerboard correlation, rainfall correlation, `log(h)`–`log(Q)` correlation. |
| `CODE_script_verify_accumulation.py` | *(new)* | **Independent verification of P1.** Re-implements only priority-flood filling and D8 routing (does not import the pipeline) and reports unroutable-cell counts and accumulation scale. |

## Input data (`INPUT_`)

| Flat name | Original path | Description |
|---|---|---|
| `INPUT_dem_fuzhou-srtm30m-utm50n.tif` | `input/dem.tif` | The elevation raster the pipeline reads at runtime. 205 × 225 @ 30 m, EPSG:32650, −3.7 to 101.7 m, σ = 7.65 m. |
| `INPUT_rainfall-aligned-utm50n.tif` | `input/rainfall.tif` | The rainfall raster the pipeline reads. **Measured min = max = 0** — it holds no rainfall (P6). Masked in practice by `rainfall_mode: uniform`. |

## Source and backup data (`DATA_`)

| Flat name | Original path | Description |
|---|---|---|
| `DATA_SRTM-GL1_N26E119_raw.hgt.gz` | `data/dem/N26E119.hgt.gz` | Raw downloaded SRTM GL1 tile (12.5 MB). Public domain. |
| `DATA_DEM_fuzhou-srtm30m-utm50n.tif` | `data/dem/fuzhou_srtm30m_dem.tif` | Clipped + reprojected DEM. Identical grid to `INPUT_dem_*`; this is the archived copy. |
| `DATA_DEM_copernicus-glo30-fuzhou-wgs84.tif` | `data/dem/copernicus_fuzhou_dem_wgs84.tif` | Copernicus GLO-30 over ~42 × 37 km (1355 × 836, EPSG:4326, 0–1031 m). Backup only; CRS does not match the pipeline. |
| `DATA_rainfall_copernicus-grid-all-zero-stale.tif` | `data/input/rainfall.tif` | Stale rainfall raster on the Copernicus WGS84 grid, **all zeros**. An orphan output of `make_rainfall.py`; not read by the pipeline. |
| `DATA_DEM_SOURCES.txt` | `data/dem/SOURCES.txt` | Data provenance. Note it records `~0.0 m resolution` for a 30 m DEM due to using the pre-reprojection transform (P9). |

## Results (`OUTPUT_`)

| Flat name | Original path | Description |
|---|---|---|
| `OUTPUT_flow-height.tif` | `output/flow_height.tif` | Peak flow height. 0.004–0.559 m, mean 0.025 m. The "blobby" field discussed in `CROSS_REVIEW_ISSUES.md`. |
| `OUTPUT_discharge.tif` | `output/discharge.tif` | Steady-state discharge. Min 0.0250 m³/s (= single-cell runoff, P1 signature), max 3.60 m³/s. |
| `OUTPUT_flow-accumulation.tif` | `output/flow_accumulation.tif` | The accumulated flow field. Same values as `OUTPUT_discharge.tif` in the current code path. |
| `OUTPUT_arrival-time.tif` | `output/arrival_time.tif` | Flood arrival time. 0–2715 s, p95 ≈ 903 s. |
| `OUTPUT_figure_2x3-panels.png` | `output/sffs_results.png` | Six-panel summary: accumulation, height (linear and log), discharge, Manning's *n*, arrival time. |
| `OUTPUT_figure_dem-hillshade-channel-overlay.png` | `output/sffs_channel_overlay.png` | Discharge network (Q ≥ p75) over a DEM hillshade, coloured by depth. |

## Reports (`REPORT_`) and demo figure (`RESULT_`)

| Flat name | Original path | Description |
|---|---|---|
| `REPORT_iteration-log-10-rounds.txt` | `output/iteration_log.txt` | The ten-round optimisation log (R1–R10) with `morans_i`, `speckle_frac`, `log_h_q`, `rain_corr`, `h_max_cm`, `wet_frac` per round, plus root causes. The only record of the tuning history — the project has no version control (P10). |
| `REPORT_blob-metrics-before-after.txt` | `output/blob_metrics_compare.txt` | Two-state comparison for the "blobby maps" issue: Moran's I 0.939 → 0.491, largest connected patch 16,262 → 703 cells. |
| `RESULT_demo-synthetic-figure.png` | `demo_sffs_synthetic.png` | Output figure of the standalone synthetic demo (DEM, height after `f_ss`, final height). |

---

## Config and results at a glance

From `CODE_sffs_config.yml`:

```yaml
dem_name: data/dem/fuzhou_srtm30m_dem.tif   # -> INPUT_dem_fuzhou-srtm30m-utm50n.tif
rainfall_mode: uniform                      # overrides the all-zero rainfall raster (P6)
rain_gain: 2.0                              # effective 100 mm/h, though stdout prints 50 (P9)
event_duration: 3600
default_manning: 0.10                       # uniform; no landuse/Manning raster supplied
min_dem_elevation: 0.0
steady_state_velocity: 0.8
manning_min_slope: 0.001
use_d8_accumulation: true                   # MDFA available as an alternative
stream_burn_depth: 0.5                      # carves ~10 % of the domain (P8)
stream_burn_percentile: 90
use_diffusive_solver: false                 # paper step ④ disabled (P3)
```

Latest verified run (see `README.md`): peak height 0.559 m, peak discharge 3.60 m³/s,
arrival 0–2715 s, domain 225 × 205 cells @ 30 m, mass-balance gap 75.29 %.

## Third-party data attribution

- **NASA SRTM GL1** (tile `N26E119`) — US Government work, public domain. Retrieved via the
  Mapzen/Skadi mirror on AWS Open Data:
  <https://s3.amazonaws.com/elevation-tiles-prod/skadi/N26/N26E119.hgt.gz>
- **Copernicus DEM GLO-30** (2021) — free use with attribution to the Copernicus Programme.
  <https://registry.opendata.aws/copernicus-dem/>
- **Papers** — rights remain with the original authors and publishers. See the note in
  `FLAT_LAYOUT.md`. Use the publisher DOIs for authoritative versions.
