# FLAT_LAYOUT.md — why this repository has no folders

## The decision

Every file in this repository lives **directly in the repository root**. There are no
subdirectories. This is intentional and permanent for this snapshot.

## Why

This repository exists to be **read in full by a machine** — primarily by ChatGPT or another
agent — and then cross-checked against itself. The intended review tasks are of the form:

- "Does the implementation in the code actually match the equations in the paper?"
- "Do the numbers in the report match the rasters in the output?"
- "Which of the ten optimisation rounds changed the algorithm, and which only changed presentation?"

For those tasks, a flat layout is strictly better than a nested one:

1. **One pass to read everything.** Many file-reading tools require an explicit path per file, or
   cap how deep they will walk. A flat root means a single listing enumerates the complete corpus.
2. **No context lost to path traversal.** A reviewer never has to guess whether the relevant DEM is
   in `input/`, `data/dem/`, or `data/input/`. There is exactly one place to look.
3. **Nothing hidden by convention.** Build outputs, caches, and deep data folders normally hide
   under nested paths. Here, every artefact is visible in one listing.
4. **Uniform addressing.** Every file can be referenced by a bare filename, which makes quoting
   evidence straightforward and unambiguous.

## How the layout is kept navigable

Since path structure can no longer carry meaning, **filename prefixes** do it instead:

| Prefix | Contents |
|---|---|
| `CODE_` | Python source and YAML configuration |
| `PAPER_` | The three reference papers, in both Markdown and HTML |
| `DATA_` | Downloaded source datasets, backup DEMs, and data provenance notes |
| `INPUT_` | The exact rasters the pipeline consumes at runtime |
| `OUTPUT_` | Rasters and figures produced by the pipeline |
| `REPORT_` | Run logs and diagnostic records |
| `RESULT_` | Figures produced by the standalone synthetic demo |
| *(none)* | The four orientation documents: `README.md`, `FLAT_LAYOUT.md`, `FILE_INDEX.md`, `CROSS_REVIEW_ISSUES.md` |

Filenames are also made self-describing: `OUTPUT_flow-height.tif` rather than `flow_height.tif`,
`DATA_DEM_fuzhou-srtm30m-utm50n.tif` rather than `fuzhou_srtm30m_dem.tif`. The goal is that a
reviewer can infer both content and role from the name alone.

## The original directory structure

For reference, the project these files came from was organised as follows:

```
SFFS/
├── test_sffs.py                     (main pipeline)
├── demo_sffs_synthetic.py
├── sffs_config.yml
├── Bout2018.{md,html}               (papers)
├── Bout2023.{md,html}
├── boutetal2022_eartharxiv.{md,html}
├── Flood.tif                        (deprecated; NOT SFFS terrain)
├── model_dis.wat                    (unrelated; NOT included here)
├── scripts/
│   ├── prepare_fuzhou_dem.py
│   ├── fetch_dem_fuzhou.py
│   ├── make_rainfall.py
│   └── diagnose_blobbiness.py
├── data/
│   ├── dem/
│   │   ├── fuzhou_srtm30m_dem.tif
│   │   ├── copernicus_fuzhou_dem_wgs84.tif
│   │   ├── N26E119.hgt.gz
│   │   └── SOURCES.txt
│   └── input/
│       └── rainfall.tif
├── input/
│   ├── dem.tif
│   └── rainfall.tif
├── output/
│   ├── flow_height.tif, discharge.tif, flow_accumulation.tif, arrival_time.tif
│   ├── sffs_results.png, sffs_channel_overlay.png
│   ├── iteration_log.txt, blob_metrics_compare.txt
└── demo_sffs_synthetic.png
```

## What was deliberately excluded

| Excluded | Reason |
|---|---|
| `model_dis.wat` (11.5 MB) | A WebAssembly text asset. It has no relationship to the SFFS method and was confirmed as not needed for this snapshot. |
| `Flood.tif` | Present in the original tree, but measured values are 0–6.4 m with σ = 0.55 m — a flood-depth-like raster, **not** terrain. It was deprecated during development and is omitted so it cannot be mistaken for an elevation input. Its metadata is recorded in `CROSS_REVIEW_ISSUES.md`. |

## Running the scripts from this flat snapshot

The scripts still contain the original layout's paths (`input/`, `output/`, `data/dem/`). To run
them unchanged from this flat snapshot:

1. Make the output directory the scripts expect:
   ```bash
   mkdir -p input output data/dem
   cp INPUT_dem_fuzhou-srtm30m-utm50n.tif input/dem.tif
   cp INPUT_rainfall-aligned-utm50n.tif  input/rainfall.tif
   ```
2. Run:
   ```bash
   python CODE_test_sffs_main_pipeline.py
   ```
   Results are written to `output/`.

If you prefer a truly folder-free run, change the `input_dir` and `output_dir` keys in
`CODE_sffs_config.yml` to `.` and point `dem_name` at
`INPUT_dem_fuzhou-srtm30m-utm50n.tif`.

## Note on redistributed papers

`PAPER_Bout2018_*` and `PAPER_Bout2023_*` include publisher HTML versions, and
`PAPER_Bout2022_eartharxiv_*` an EarthArXiv preprint. They are included here in full so that an
automated reviewer can check the implementation against the exact equations, including the numbered
forms. Rights remain with the original authors and publishers; the authoritative sources are the
DOIs listed in `FILE_INDEX.md`.

## Reversing the flattening

Because the prefix encodes the category and the basename records the content, the original tree can
be reconstructed from `FILE_INDEX.md`, which lists every file's original relative path alongside its
flattened name.
