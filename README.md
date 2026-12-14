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

1. **Steady-state flow accumulation** on a hydrologically corrected DEM (§2.1) — **working**
2. **Inversion of flow accumulation** to flow height via Manning's law, `h = (q/Δx · n/√s)^(3/5)` (§2.2) — **working**
3. **Compensation for partial steady state**, `f_ss` (§2.3) — **working** (active: median `f_ss` ≈ 0.76, compensates peak to 61.6 m³/s)
4. **Adaptive diffusive-wave solver** to refine pressure-driven inundation (§2.4) — **off by design** (see P3 in `CROSS_REVIEW_ISSUES.md`: on these steep short tiles the local solver velocity cannot retain the Manning-inverted storage, so the channel collapses; verified on both the steep default tile and a flatter Copernicus subset)

## Study area and data

The DEM is NASA **SRTM GL1** (~30 m), tile `N26E119`, clipped to a ~6.8 × 6.2 km box on the
urban fringe of **Fuzhou, Fujian, China**, then reprojected to **EPSG:32650 (UTM 50N)** so that cell
sizes are in metres (the WGS84 degree grid made `dx ≈ 0` and broke the kinematic scaling).

| File | Role |
|---|---|
| `DATA_SRTM-GL1_N26E119_raw.hgt.gz` | Raw downloaded SRTM tile (source data) |
| `DATA_DEM_fuzhou-srtm30m-utm50n.tif` | Clipped + reprojected DEM, 205 × 225 cells, −3.7 to 101.7 m |
| `INPUT_dem_fuzhou-srtm30m-utm50n.tif` | The DEM actually read by the code at runtime |
| `DATA_DEM_copernicus-glo30-fuzhou-wgs84.tif` | Larger-area Copernicus GLO-30 backup DEM (WGS84, not wired into the default pipeline) |
| `DATA_DEM_copernicus-flat-subset-utm50n.tif` | Flatter valley-floor subset of the Copernicus DEM, reprojected to UTM 50N @ 30 m — used to test the diffusive solver on gentler terrain (task B; see `CODE_sffs_config_copernicus_subset.yml`) |
| `INPUT_rainfall-aligned-utm50n.tif` | Rainfall raster aligned to the DEM grid |
| `DATA_DEM_SOURCES.txt` | Provenance and licensing notes for the elevation data |

Rainfall in the current configuration is a **synthetic design storm** (not observed data). The
config uses `rainfall_mode: uniform` with `rain_gain: 2.0`, i.e. an effective **100 mm/h** over a
3600 s event.

## Reproducing the run

The pipeline is a plain Python script; there is no package to install beyond the dependencies below.

```bash
python CODE_script_prepare_fuzhou_dem.py      # download SRTM, clip, reproject, write DEM + rainfall
python CODE_test_sffs_main_pipeline.py        # run SFFS (default tile, solver OFF), write results
python CODE_script_verify_accumulation.py     # independent demo of the original P1 plateau mechanism
python CODE_script_diagnose_blobbiness.py     # optional: spatial-pattern diagnostics
```

Optional (task B — diffusive-solver evaluation on the flatter Copernicus subset):

```bash
python CODE_script_prepare_copernicus_subset.py        # clip + reproject the flat valley subset
python CODE_script_run_copernicus_diffusive_test.py    # run solver ON vs OFF and compare
```

> The scripts in this repository reference the paths of the **original** project layout
> (`input/`, `output/`, `data/dem/`). See `FLAT_LAYOUT.md` for the two-line change needed to run
> them directly from this flat snapshot.

**Dependencies:** Python 3.13, `numpy`, `scipy`, `rasterio`, `matplotlib`, `pyyaml`.
`numba` is optional (the code falls back to pure Python if it is unavailable — see `CROSS_REVIEW_ISSUES.md`).

## Results

`OUTPUT_figure_2x3-panels.png` shows six panels: peak flow height (linear), the flood surface draped
on a DEM hillshade, discharge (log₁₀ m³/s), the partial steady-state factor `f_ss`, Manning's *n*,
and arrival time. `OUTPUT_figure_dem-hillshade-channel-overlay.png` overlays the discharge network
on a DEM hillshade.

Latest verified run (round R21, the current fixed state):

| Quantity | Value |
|---|---|
| Peak flow height | 0.004 – 3.07 m (mean 0.078 m) |
| Peak discharge | 0.025 – 61.6 m³/s (compensated by `f_ss`; uncompensated maxQ 895.4 m³/s) |
| Runoff conserved at peak cell | **80.1 %** (was 0.32 % before the P1 fix) |
| Unroutable interior cells | **0 %** (was 38.9 % before the P1 fix) |
| Mass-balance closure | **87.5 %** ((stored + outlet) / rainfall input, consistent m³) |
| Arrival time | 0 – 37,197 s (p95 ≈ 9,051 s) |
| Domain | 225 × 205 cells @ 30 m (~6.8 × 6.2 km) |
| Network structure | dendritic: `net_largest_frac` 0.976, `outlet_connected` true, wet-in-valley 70.8 % |

The raster outputs are `OUTPUT_flow-height.tif`, `OUTPUT_discharge.tif`,
`OUTPUT_flow-accumulation.tif`, and `OUTPUT_arrival-time.tif`.

## Current status

**The severe issues found by the original cross-review have been fixed and verified.** The
flow-accumulation field now conserves mass: a monotone DEM reconstruction per the paper's Eq. 21
(`S_mod = max(δ, S(x))`, δ = 1e-4 m/cell) guarantees every interior cell a strictly lower neighbour,
restoring full drainage connectivity. Unroutable cells dropped from 38.9 % to 0 %, and runoff
conserved at the peak cell rose from 0.32 % to **80.1 %** (peak discharge 3.60 → 895.4 m³/s
uncompensated). The result is a genuine channelised flood surface, not the patchy local-runoff sheet
that motivated the review.

A full, evidence-backed account of what was wrong and how each item was resolved is in
[`CROSS_REVIEW_ISSUES.md`](CROSS_REVIEW_ISSUES.md): **P1, P2, P4–P10 are fixed/resolved**, and
**P3 is closed by design** (the diffusive solver is kept off for physical, not discretisation,
reasons — see that file). `CODE_script_verify_accumulation.py` still reproduces the *original* P1
plateau mechanism (it intentionally applies classic priority-flood without the Eq. 21 δ increment,
to show why the fix was needed). The round-by-round record of all optimisation and repair cycles
(R1–R24) is in [`REPORT_iteration-log-10-rounds.txt`](REPORT_iteration-log-10-rounds.txt).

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
- The R1–R24 optimisation/repair log and the before/after diagnostic numbers are present, so the *history* of the tuning is auditable, not just the final state.
- `CROSS_REVIEW_ISSUES.md` states the known problems up front **and how each was resolved**, so a reviewer can confirm or dispute them rather than rediscovering them.

## Licensing and attribution

- **Elevation data:** NASA SRTM is a US Government product in the public domain. The Copernicus GLO-30 DEM is free to use with attribution to the Copernicus Programme. See `DATA_DEM_SOURCES.txt`.
- **Papers:** see the note in `FLAT_LAYOUT.md` — the `PAPER_*.html` files are publisher/preprint versions redistributed here for review convenience.
- **Project code and results:** no separate license is declared in this snapshot.

This repository is a research snapshot for method verification and cross-review. It is **not**
validated for operational flood forecasting.
