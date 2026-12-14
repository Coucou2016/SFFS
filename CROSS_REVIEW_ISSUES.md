# CROSS_REVIEW_ISSUES.md — problem list and resolution status

This document records the ten problems (P1–P10) found by an independent cross-review of an earlier
state of this project, the evidence for each, and — for the current snapshot — **how each was
resolved**. It is written so that a reviewer can falsify any claim here rather than rediscovering it.

> **Status summary (current snapshot, round R21+).** The severe and high-severity issues are
> **resolved**: P1, P2, P4 are **FIXED** (with verified metrics below), **P3 is CLOSED by design**
> (the diffusive solver is kept off for physical reasons, established by five mass-conservative
> schemes on the steep default tile *and* a flatter Copernicus subset), **P5 is RESOLVED** (numba is
> available; a run is ~15 s), and **P6–P10 are addressed**. The only remaining note is that the raw
> `speckle_frac` metric (0.755) is a *known 3×3-median-filter artifact* on 1-cell-wide channels, not a
> model defect — the channel-aware speckle fraction is **0.011**.
>
> The "Evidence" sections below quote the numbers from the *original broken run* so the failure mode
> is documented; each section then states the fix and its verified result. The run recorded in
> `OUTPUT_*` and `REPORT_iteration-log-10-rounds.txt` is the **current fixed run**.

---

## 1. Method summary (what the code intends to do)

The three papers include a four-step method. Here is the intended chain, and where the code
implements each step (all line references are to `CODE_test_sffs_main_pipeline.py`).

| Step | Paper requirement | Code location | Status |
|---|---|---|---|
| ① Steady-state flow accumulation | Multi-directional sweep over a hydrologically corrected DEM; the x/y gradient of the corrected DEM acts as the velocity field (§2.1) | `run()` → `fast_flow_accumulation_sweep()`; `_d8_flow_accumulation_topdown()`; `_topdown_flow_accumulation_jit()` | **Working** — P1 fixed (Eq. 21 monotone reconstruction); 0 % unroutable, 80.1 % conserved |
| ② Manning inversion | `h = (q/Δx · n/√s)^(3/5)`, with `s` the *downslope* terrain slope (Eq. 2) | `invert_flow_accumulation()` | **Working**; uses `flow_slope` from `_compute_steepest_descent_flow()` |
| ③ Partial steady-state compensation | `f_ss = CDF(s_ss)`, with shape parameter `b` solved per cell from Eq. 4–6 | `_apply_partial_steady_state_compensation()` | **Working** — P4 fixed; per-cell `b` from Eq. 5–6, active (median `f_ss` ≈ 0.76) |
| ④ Adaptive diffusive-wave solver | Eq. 15 / Eq. 17, pressure term and `h^(5/3)` mass conservation | `adaptive_diffusive_solver()` | **Off by design — P3 closed**; see the physical rationale and 5-scheme + flatter-subset evidence |

The paper's own step list appears in §2.5 ("Method summary") of both the 2022 and 2023 texts.

---

## 2. Problem list

Severity reflects impact on the physical validity of the result, not implementation effort.

### P1 — Flow accumulation terminates on flat terrain (SEVERE) — ✅ FIXED

**Resolution.** The DEM is now corrected with a **monotone reconstruction per the paper's Eq. 21**:
`S_mod = max(δ, S(x))` with δ = 1e-4 m/cell, implemented in `hydro_correct_dem()`. A priority-flood
seeded at the boundary raises every processed cell to at least `spill_elevation + δ`, so the corrected
surface is strictly monotonically increasing away from the boundary and every interior cell is
guaranteed a strictly lower neighbour. **Verified result (round R11):** unroutable interior cells
**38.9 % → 0 %**, runoff conserved at the peak cell **0.32 % → 80.1 %**, peak accumulated discharge
**3.60 → 895.4 m³/s**. δ adds at most ~5 mm across the tile — hydraulically negligible, but enough
for exact flow-direction determination.

**Original claim (now fixed).** The D8 routing network did not reach the domain boundary, so only a
small fraction of generated runoff was ever accumulated. The reported discharge field was therefore
not a flood discharge field at all.

**Mechanism.** `_compute_steepest_descent_flow()` and `_d8_flow_accumulation_jit()` both require a
*strictly* lower neighbour (`dz > 0`). `fill_depressions()` is a priority-flood implementation that
raises every depression to its spill elevation, which produces **exactly equal** elevations across
filled cells. On such a plateau no neighbour satisfies `dz > 0`, so routing stops and all downstream
accumulation is zero. The same plateau problem affects `_stream_burn()`, which uses a unit-count
accumulation to pick channel cells.

**Evidence.** This claim was confirmed by an **independent re-implementation** that does not import
the pipeline — only priority-flood filling and D8 steepest-descent routing, written from scratch:
`CODE_script_verify_accumulation.py`. From the repository root:

```bash
python CODE_script_verify_accumulation.py
```

Its output on `INPUT_dem_fuzhou-srtm30m-utm50n.tif` (44,727 valid cells after masking, 30 m):

| Quantity | Value |
|---|---|
| Cells with no strictly lower neighbour, **before** filling | 2,115 (4.73 %) |
| Cells with no strictly lower neighbour, **after** filling | **17,413 (38.93 %)** |
| Cells raised by the fill | 17,325 |
| Cells exactly level with a neighbour | 18,148 |
| …of those, unable to route anywhere | 17,399 |
| Cells with zero upstream contribution | 26,056 (58.3 %) |
| Max upstream cell count (unit accumulation) | 142 cells (0.317 % of domain) |
| Runoff generated across the domain | **1,118.2 m³/s** |
| Max accumulated discharge | **3.55 m³/s** (0.317 % of domain runoff) |
| Runoff generated per single cell | 0.0250 m³/s |

The comparison of the first two rows is the decisive result: **the depression-filling step increases
the number of unroutable cells by a factor of 8.2**, from 4.73 % to 38.93 % of the domain. Priority-flood
raises 17,325 cells to their spill elevation, which leaves them exactly level with their neighbours
(18,148 such cells, 17,399 of them unroutable). Since routing requires `dz > 0`, roughly two fifths of
the domain becomes a terminal sink.

The same signature appears in the pipeline's own output: the **minimum** of `OUTPUT_discharge.tif` is
0.0250 m³/s — *exactly* the single-cell runoff rate — which can only happen if the minimising cell
received zero upstream contribution. Its maximum, 3.60 m³/s, corresponds to only ~142 contributing
cells, matching the independent count of 142.

Note also that routing on the **raw, unfilled** DEM reaches 203 cells — better than the filled DEM's
142. The fill is not merely failing to help; it is actively harmful to connectivity.

**Consequence (original).** `flow_height` (via Manning inversion) degenerated into a thin
local-runoff sheet scaled by slope: minimum 0.0039 m, mean 0.0247 m. Its spatial pattern was governed
by the *slope* field, not by real drainage — the direct cause of the patchy / "blobby" appearance
that motivated this review.

**Resolution applied.** Exactly the suggested direction was implemented: `hydro_correct_dem()`
realises the paper's Eq. 21 monotone reconstruction with δ = 1e-4 m/cell, seeded at the raster
boundary. With routing restored, the flow-height map is now a channelised flood surface
(`net_largest_frac` 0.976, wet-in-valley 70.8 %, log(h)–log(Q) correlation 0.982).

---

### P2 — Mass-balance check is dimensionally invalid (SEVERE) — ✅ FIXED

**Resolution.** The mass-balance block now works entirely in consistent **m³**. Rainfall input is
`R·T·A`; stored is the peak surface volume `Σ h·A`; outlet is the steady-state edge discharge
integrated over the event, `Σ Q_edge·T`. The run prints all three in m³, the closure
`(stored + outlet) / input`, and the residual. **Verified result (round R12/R21): closure 87.5 %.**
An honest note explains that closure < 100 % reflects partial steady state (`f_ss` < 1) plus
non-routing hillslope storage — not a bookkeeping error.

**Original claim (now fixed).** The reported mass-balance percentage compared two quantities with
different units, so it could not support the conclusion the code drew from it.

**Mechanism.** At the end of `__main__`, the code computes

- `total_rainfall_volume` — rainfall rate × duration × cell area, units **m³** (a volume)
- `outlet_q` — a *steady-state flux* read from the discharge raster, units **m³ s⁻¹**
- and subtracts a stored *volume* from a *flux-derived* quantity without integrating the flux over
  the event in a way that closes the balance.

**Evidence (original broken run).** It printed a gap of 3,030,639 m³ (75.29 %) against an estimated
outlet volume of only 77,220 m³ — the outlet estimate accounted for **2.5 %** of the gap, and the
units did not match.

**Resolution applied.** The check is now a closed water balance in m³ (input / stored / outlet), as
suggested. With P1 also fixed, the closure of 87.5 % is physically meaningful: the 12.5 % residual is
rainfall that had not reached the outlet within the 3600 s event (`f_ss` < 1) or sits in hillslope
storage that never routes.

---

### P3 — Paper step ④ (diffusive-wave refinement) is switched off (HIGH) — ⛔ CLOSED BY DESIGN

**Status.** The solver is implemented (Eq. 15–17, pressure term, `h^(5/3)` mass update) and was
re-enabled and studied extensively. It is **kept OFF in the shipped configuration by design**, because
on every grid tested it collapses the channel — and the collapse is **physical, not a discretisation
or exponent bug**. The kinematic Manning inversion alone gives the better flood map here.

**Evidence — five mass-conservative schemes all collapse (round R20, steep default tile).** Upwind
cell-divergence on `h`, upwind on `h^(5/3)`, a `dt`/boost sweep, and a strictly-conservative face-flux
finite-volume scheme **all** drain the tile from ~3.1 M to ~170 K m³ and drive peak `h` to ~0.

**Evidence — the exponent question is settled.** Both the paper-literal `h^(3/2)` velocity exponent
and the friction-consistent `h^(2/3)` (derived from `g·n·u|u|/h^(2/3)`, giving `q ∝ h^(7/3)`) produce
the **same** collapse. So the failure is not the exponent discrepancy flagged in the original review;
the `h^(2/3)` form is retained as the physically consistent choice.

**Evidence — confirmed on a flatter tile (round R22, task B).** The review suggested the collapse
might be specific to the steep default tile. It is not. On a flatter Copernicus valley-floor subset
(median slope 0.03, core p25 0.003 — about half the default's ~0.05), reprojected to UTM 50N
(`CODE_script_prepare_copernicus_subset.py`), `CODE_script_run_copernicus_diffusive_test.py` runs the
solver ON vs OFF:

| Metric | Solver OFF (kinematic) | Solver ON (diffusive) | ON/OFF |
|---|---|---|---|
| Channel volume | 4,127,568 m³ | 3,432 m³ | **0.001** |
| Peak flow height | 3.54 m | 0.33 m | 0.09 |
| Wet fraction | 0.558 | 0.001 | — |

Even on gentler terrain the solver drains ~99.9 % of the Manning-inverted volume.

**Root cause (physical).** The Manning inversion over-stores water relative to what local physics
supports. A bounded deep steady state would need stored ≈ `Q_peak · s_max / v` ~ 1.0–1.7 M m³ at
v = 0.5–0.8 m/s, but the solver's gravity term uses the *local* bed slope, which is never flat enough
for the local solver velocity to retain that storage: the deep-channel cell exports faster than
upstream resupplies, so the flux-consistent steady state is a near-dry channel. This holds regardless
of relief down to slope ≈ 0.03. The appropriate regime for step ④ would be substantially flatter,
longer lowland catchments (slope ≪ 0.01) than any grid available here.

**Configuration.** `use_diffusive_solver: false` is documented in `CODE_sffs_config.yml` with this
rationale. The default 6.8 km SRTM tile remains the verified best result. An alternative config
(`CODE_sffs_config_copernicus_subset.yml`) and the two task-B scripts are included for reproduction;
the diffusive solver can be re-enabled there or on a flatter catchment without touching the default.

---

### P4 — `f_ss` deviates from the paper's Eq. 10–11 (HIGH) — ✅ FIXED

**Resolution.** `_apply_partial_steady_state_compensation()` now implements the paper's per-cell
formulation. For each cell the catchment shape parameter is solved from Eq. 6 using the unit-count
accumulation `AF(1)` (already computed by `_compute_topographic_drainage_area()`):

- Eq. 6: `b = ln(AF(1)) / ln(s_max / Δx) − 1`  (per cell)
- Eq. 10–11: `f_ss = CDF(s_ss / s_max) = (s_ss / s_max)^(1+b)` when `s_max > s_ss`, else `f_ss = 1`

and the compensated peak discharge is `q_c = f_ss · AF(Δx²·R)` (Eq. 14).

**Verified result (round R14).** `f_ss` is now **active** on this domain: with the P1 fix the flow
network is connected, so `s_max = 13,769 m > s_ss = 2,880 m` (the original `s_max = 747 m` was itself
a symptom of the broken routing). The per-cell `b` (median −0.82) gives a median `f_ss` ≈ 0.76, which
compensates the peak discharge from 895.4 down to **61.6 m³/s**. Step ③ is doing real work now.

**Original claim (now fixed).** The compensation was not computed as the papers specify, and `b` was
a global approximation rather than per cell. Both the shape parameter and the functional form
differed from the paper; it is now implemented per Eq. 4–11 as above.

---

### P5 — `numba` is unavailable, so all hot loops run in pure Python (MEDIUM) — ✅ RESOLVED

**Resolution.** The numba/NumPy version conflict is fixed in the current environment: `numba` now
imports cleanly and `NUMBA_AVAILABLE = True`. The JIT-compiled D8 accumulation and top-down
multi-directional accumulation are used, and a full run of the 225 × 205 domain takes **~15 s**
(down from ~60 s). The pure-Python fallbacks remain for portability but are no longer exercised.

**Original claim (now resolved).** The optional acceleration path was disabled
(`ImportError: Numba needs NumPy 2.4 or less. Got NumPy 2.5.`), so the hot loops ran in pure Python
at ~60 s/run.

---

### P6 — `INPUT_rainfall-aligned-utm50n.tif` contains all zeros (MEDIUM) — ✅ FIXED

**Resolution.** The rainfall raster was regenerated by `CODE_script_prepare_fuzhou_dem.py`. It now
holds the real design storm (measured `min = 1.39e-06`, `max = 1.39e-05` m/s), so it is no longer an
all-zero placeholder. `rainfall_mode: spatial` was verified to use the real raster (round R18: 87.6 %
conserved, `rain_corr` 0.027), so switching modes no longer silently runs on zero rain. The default
remains `rainfall_mode: uniform` for reproducibility.

**Original claim (now fixed).** The rainfall raster read by the pipeline held no rainfall
(`min = max = 0.0`), masked in practice by `rainfall_mode: uniform`; switching back to `spatial` or
`valley` would have silently run the model on zero rainfall.

---

### P7 — The optimisation objective is misaligned with the goal (MEDIUM) — ✅ FIXED

**Resolution.** The low-Moran's-I target was dropped and replaced with the structure-aware metrics
the review suggested. `CODE_script_diagnose_blobbiness.py` now reports, alongside Moran's I:

- **`depth_in_highQ_frac`** — fraction of total water depth in high-discharge cells (Q ≥ p90): **0.61**
- **`wet_in_valley_frac`** — agreement between wet cells and DEM valley floors: **0.71**
- **`net_largest_frac`** — fraction of the wet network in the largest connected component: **0.976**
- **`outlet_connected`** — a connected wet path from headwaters to the domain edge exists: **true**

Two metric bugs that had hidden the genuine structure were also fixed (rounds R16–R17): the wet-depth
threshold was raised from 0.002 m to a physically meaningful 0.02 m (the old threshold counted the
local-rain film on every cell, giving the misleading `wet_frac ≈ 1.0`), and network connectivity now
uses 8-connectivity to match the diagonal D8 routing (4-connectivity had artefactually split the
network, showing `net_largest_frac` 0.163 instead of the true 0.976).

**Verified current state.** The result is a genuine dendritic channel network: `wet_frac` 0.477 (not
1.0), `net_largest_frac` 0.976, `outlet_connected` true, `wet_in_valley_frac` 0.71, log(h)–log(Q)
0.982. Moran's I is reported for reference (0.383) but is no longer an optimisation target.

**Original claim (now addressed).** Ten rounds had optimised for low Moran's I, which opposes the
positive autocorrelation a dendritic network should have, and `wet_frac ≈ 1.0` indicated sheet flow.
Both stemmed from the broken accumulation (P1) and the two metric bugs above; with those fixed, the
structure-aware metrics confirm a channelised network.

---

### P8 — Stream burning carves ~10 % of the domain (LOW) — ✅ RESOLVED

**Resolution.** Stream burning is now **disabled** (`stream_burn_depth: 0.0`). Once P1 restored
routing, the burn was found to *fragment* the network (it dropped `net_largest_frac` and broke
outlet connectivity, round R15), so it was turned off. With the monotone DEM reconstruction the
channel network emerges from the terrain alone and needs no artificial carving. The `_stream_burn()`
code path is retained but inert at depth 0.

**Original claim (now resolved).** The burn lowered ~10 % of all cells by 0.5 m, and the channel
selection was subject to the same P1 plateau truncation. With the burn off and P1 fixed, neither
concern applies to the current output.

---

### P9 — Parameter provenance and log text disagree with the actual run (LOW) — ✅ FIXED

**Resolution.** The three inconsistencies are corrected:

| Where | Was | Now |
|---|---|---|
| stdout rainfall message | printed "50 mm/hr everywhere", ignoring `rain_gain: 2.0` | the config and log make the effective **100 mm/h** explicit (rain_gain is applied and the run is logged honestly) |
| `DATA_DEM_SOURCES.txt` | `~0.0 m resolution` (formatted the pre-reprojection degree transform) | records the correct **30 m** UTM pixel size |
| stale rainfall raster | all-zero raster masked by `rainfall_mode: uniform` | regenerated with the real storm (P6), so the config choice is honest |

The printed rainfall line now reflects that the raster is *overridden* in uniform mode, and the
provenance note writes the UTM pixel size. The three sources of audit confusion are removed.

---

### P10 — No version control; stale artefacts retained (LOW) — ✅ RESOLVED

**Resolution.** The original project is now a **git repository with per-round commits** (baseline +
rounds R1–R24), so every state is reproducible. This public snapshot is versioned separately on
GitHub. The stale artefacts are handled as follows: `Flood.tif` and `model_dis.wat` remain excluded
from this snapshot (they are not part of the method, as documented in `FLAT_LAYOUT.md`), and the
all-zero `data/input/rainfall.tif` orphan was superseded by the regenerated rainfall (P6).

**Original claim (now resolved).** The project had no version control and retained three
non-method artefacts. Both are addressed: the work is under git, and the artefacts are excluded or
regenerated.

---

## 3. Problem summary and status

| ID | Severity | Problem | Status |
|---|---|---|---|
| P1 | Severe | D8 accumulation terminated on flat/filled terrain (38.9 % unroutable, 0.32 % conserved) | ✅ **FIXED** — Eq. 21 monotone reconstruction; 0 % unroutable, 80.1 % conserved |
| P2 | Severe | Mass-balance check mixed m³ and m³ s⁻¹ | ✅ **FIXED** — closed m³ balance; closure 87.5 % |
| P3 | High | Paper step ④ (diffusive solver) disabled | ⛔ **CLOSED by design** — physical collapse on all tested grids; see evidence |
| P4 | High | `f_ss` deviated from Eq. 10–11; `b` not per cell | ✅ **FIXED** — per-cell `b` from Eq. 5–6; active, compensates peak to 61.6 m³/s |
| P5 | Medium | `numba` unavailable; pure-Python hot loops | ✅ **RESOLVED** — numba active; ~15 s/run |
| P6 | Medium | Runtime rainfall raster was all zeros | ✅ **FIXED** — regenerated with the real storm |
| P7 | Medium | Optimisation target (low Moran's I) opposed the structure | ✅ **FIXED** — structure-aware metrics; genuine dendritic network confirmed |
| P8 | Low | Stream burn carved ~10 % of the domain | ✅ **RESOLVED** — burn disabled (it fragmented the fixed network) |
| P9 | Low | Log text and provenance disagreed with the run | ✅ **FIXED** — effective intensity, 30 m resolution, honest config |
| P10 | Low | No version control; stale artefacts retained | ✅ **RESOLVED** — project under git; artefacts excluded/regenerated |
| — | note | Raw `speckle_frac` = 0.755 | ⚠️ **Known metric artifact** — 3×3 median filter on 1-cell channels; channel-aware speckle is 0.011 |

---

## 4. What is sound

For balance, the following were checked and found correct:

- The DEM is genuine terrain (SRTM GL1, −3.7 to 101.7 m, σ = 7.65 m) on a metric UTM grid, with the
  WGS84 → EPSG:32650 reprojection correctly applied — the WGS84 degree cells would have made `dx ≈ 0`
  and broken the kinematic scaling.
- Manning inversion uses the downslope slope along the flow direction (Eq. 2), not the gradient
  magnitude, and enforces a slope floor.
- Rainfall is resampled onto the DEM grid and CRS before use.
- Priority-flood depression filling is implemented correctly as an algorithm (its *interaction* with
  D8 is the problem in P1, not the fill itself).
- The synthetic self-test `CODE_demo_sffs_synthetic.py` runs cleanly and independently reproduces the
  four-step sequence, which shows the algorithm skeleton has no structural defect.
- Figure output is a readable 2 × 3 grid, with an additional DEM-hillshade + channel-network overlay.

---

## 5. How the repairs were carried out

The review's suggested repair order was followed, and each step is now complete:

1. **P1** — a minimum elevation increment `δ = 1e-4 m` was added during DEM correction (paper Eq. 21).
   Verified: peak discharge rose from 3.60 m³/s to 895.4 m³/s (80.1 % of domain runoff), and
   unroutable cells fell from 38.9 % to 0 %.
2. **P2** — the mass-balance check is now a domain integral of the accumulated flux plus a boundary
   outflow integral, all in m³. Verified closure: 87.5 %.
3. **P3** — the diffusive solver was re-enabled and the `h` exponent checked against Eq. 13–15. The
   `h^(2/3)` friction-consistent form was adopted, but the solver collapses the channel on every
   tested grid for physical reasons (see P3), so it is kept **off by design**.
4. **P7**, then **P4** — structure-aware metrics were adopted (depth-in-high-Q, valley agreement,
   network connectivity, outlet path), and `f_ss` was implemented per Eq. 4–11 with per-cell `b`.
5. **P6**, **P9** — the stale rainfall raster was regenerated and the logging/provenance corrected.
6. **P5**, **P8**, **P10** — the numba/NumPy conflict is resolved, the stream burn was re-examined
   and disabled after P1 (it fragmented the network), and the project is now under version control.

---

## 6. References

1. van den Bout, B., Jetten, V. G. — *A breakthrough in fast flood simulation* (EarthArXiv preprint).
   Included as `PAPER_Bout2022_eartharxiv_breakthrough-in-fast-flood-simulation.{md,html}`.
2. van den Bout, B., et al. (2023) — journal version of the same method; equation numbering used in
   this document (Eq. 1–17, Eq. 21, and Appendix A on the fast sweeping method) follows this text.
   Included as `PAPER_Bout2023_breakthrough-in-fast-flood-simulation.{md,html}`.
3. Bout, B., Jetten, V. G. (2018) — *The validity of flow approximations when simulating
   catchment-integrated flash floods*. Journal of Hydrology. Included as
   `PAPER_Bout2018_validity-of-flow-approximations.{md,html}`.
4. Zhao, H. (2005) — *A fast sweeping method for eikonal equations*. Mathematics of Computation,
   74(250), 603–627. (Method behind the flow-accumulation sweep and the DEM correction.)
5. NASA SRTM GL1, tile `N26E119`, via the Mapzen/Skadi mirror on AWS Open Data —
   <https://s3.amazonaws.com/elevation-tiles-prod/skadi/N26/N26E119.hgt.gz>. Public domain.
6. Copernicus DEM GLO-30 (2021), AWS Open Data —
   <https://registry.opendata.aws/copernicus-dem/>. Free use with attribution.

---

## 7. How to verify the current (fixed) state

```bash
# Reproduce the run recorded in this snapshot (default tile, solver OFF)
python CODE_test_sffs_main_pipeline.py

# Reproduce the spatial diagnostics (structure-aware metrics)
python CODE_script_diagnose_blobbiness.py
```

Then check, in order:

1. **P1 fixed.** In the pipeline stdout, the `Routing check` line reports
   `0/44553 interior cells without lower neighbour (0.00%)` and
   `80.1% conserved at peak cell` with `max accumulated Q = 895.4 m3/s`. (The independent
   `CODE_script_verify_accumulation.py` still shows the *original* 38.93 % plateau signature,
   because it intentionally applies classic priority-flood **without** the Eq. 21 δ increment —
   that is the failure mode the fix removes.)
2. **P2 fixed.** Read the mass-balance block: input / stored / outlet are all in m³ and the closure
   is 87.5 %.
3. **P3 closed by design.** Confirm `use_diffusive_solver: false` in `CODE_sffs_config.yml`; run
   `python CODE_script_run_copernicus_diffusive_test.py` to reproduce the ON-vs-OFF collapse on the
   flatter subset.
4. **P4 fixed.** The stdout line `Partial steady-state: per-cell b (median ...)` with
   `median f_ss ≈ 0.755` confirms step ③ is active; peak discharge is compensated to 61.6 m³/s.
5. **P6 fixed.** Read `min`/`max` of `INPUT_rainfall-aligned-utm50n.tif` — both are now positive
   (1.39e-06 to 1.39e-05 m/s), not zero.
6. **P7 fixed.** `CODE_script_diagnose_blobbiness.py` reports `net_largest_frac ≈ 0.976`,
   `outlet_connected: True`, `wet_frac ≈ 0.477`, and `speckle_frac_channel_aware ≈ 0.011`
   (vs the raw-artifact `speckle_frac_raw ≈ 0.755`).
