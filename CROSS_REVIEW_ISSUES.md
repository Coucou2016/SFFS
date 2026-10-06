# CROSS_REVIEW_ISSUES.md — known problems, for independent verification

This document states, up front, what is **known to be wrong or questionable** in this snapshot, with
the evidence needed to confirm or dispute each item. It is written so that a reviewer can falsify any
claim here rather than rediscovering it.

Everything below was measured on the files in this repository, on the run recorded in
`OUTPUT_*` and `REPORT_iteration-log-10-rounds.txt`.

---

## 1. Method summary (what the code intends to do)

The three papers include a four-step method. Here is the intended chain, and where the code
implements each step (all line references are to `CODE_test_sffs_main_pipeline.py`).

| Step | Paper requirement | Code location | Status |
|---|---|---|---|
| ① Steady-state flow accumulation | Multi-directional sweep over a hydrologically corrected DEM; the x/y gradient of the corrected DEM acts as the velocity field (§2.1) | `run()` → `fast_flow_accumulation_sweep()`; `_d8_flow_accumulation_topdown()`; `_topdown_flow_accumulation_jit()` | Implemented, but see **P1** |
| ② Manning inversion | `h = (q/Δx · n/√s)^(3/5)`, with `s` the *downslope* terrain slope (Eq. 2) | `invert_flow_accumulation()` | Implemented; uses `flow_slope` from `_compute_steepest_descent_flow()` |
| ③ Partial steady-state compensation | `f_ss = CDF(s_ss)`, with shape parameter `b` solved per cell from Eq. 4–6 | `_apply_partial_steady_state_compensation()` | **Deviates from the paper; see P4** |
| ④ Adaptive diffusive-wave solver | Eq. 15 / Eq. 17, pressure term and `h^(5/3)` mass conservation | `adaptive_diffusive_solver()` | **Disabled; see P3** |

The paper's own step list appears in §2.5 ("Method summary") of both the 2022 and 2023 texts.

---

## 2. Problem list

Severity reflects impact on the physical validity of the result, not implementation effort.

### P1 — Flow accumulation terminates on flat terrain (SEVERE)

**Claim.** The D8 routing network does not reach the domain boundary, so only a small fraction of
generated runoff is ever accumulated. The reported discharge field is therefore not a flood
discharge field at all.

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

**Consequence.** `flow_height` (via Manning inversion) degenerates into a thin local-runoff sheet
scaled by slope: minimum 0.0039 m, mean 0.0247 m. Its spatial pattern is governed by the *slope*
field, not by real drainage, which is the direct cause of the patchy / "blobby" appearance that
motivated this review. Channel masks, hillslope masking, and arrival times all inherit the error.

**Suggested direction.** Introduce a minimum elevation increment `δ` when correcting the DEM — the
2023 paper's Eq. 21 does exactly this: `S_mod = max(δ, S(x))`, with the paper noting that `δ` "will
allow for automatic determination of flow direction to the nearest outflow point". With a small
positive `δ` (e.g. 1e-4 m per cell) every interior cell is guaranteed a strictly lower neighbour.

The paper also specifies that the correction should be done *with the same multi-directional sweep*
used for accumulation, seeding known elevations at the raster boundary, rather than by a separate
priority-flood fill followed by D8 routing. The present combination of the two is what breaks:
priority-flood creates plateaus that D8 cannot cross. Either restore the paper's monotone
reconstruction, or break the plateaus with `δ`.

---

### P2 — Mass-balance check is dimensionally invalid (SEVERE)

**Claim.** The reported mass-balance percentage compares two quantities with different units, so it
cannot support the conclusion the code draws from it.

**Mechanism.** At the end of `__main__`, the code computes

- `total_rainfall_volume` — rainfall rate × duration × cell area, units **m³** (a volume)
- `outlet_q` — a *steady-state flux* read from the discharge raster, units **m³ s⁻¹**
- and subtracts a stored *volume* from a *flux-derived* quantity without integrating the flux over
  the event in a way that closes the balance.

**Evidence.** The run prints a gap of 3,030,639 m³ (75.29 %) against an estimated outlet volume of
only 77,220 m³ — the outlet estimate accounts for **2.5 %** of the gap. The code then annotates the
shortfall as expected for steady state, which is not a conclusion this check can establish.

**Suggested direction.** Integrate the accumulated flux field over the domain and compare it with
the boundary outflow integral, or track a closed water balance inside the solver. See also P1: with
the accumulation fixed, this check becomes meaningful.

---

### P3 — Paper step ④ (diffusive-wave refinement) is switched off (HIGH)

**Claim.** The shipped configuration disables the fourth step of the method, so the outputs are pure
kinematic-wave results.

**Evidence.** `CODE_sffs_config.yml` sets `use_diffusive_solver: false`. The run log records
`Skipping diffusive solver (use_diffusive_solver=false)`. The implementation of Eq. 15–17 exists in
`adaptive_diffusive_solver()` but is never executed.

**Why it matters.** The 2018 paper (included here) is specifically about when these approximations
hold. It reports that kinematic flow "substantially over-estimates hydrological connectivity" and
that at resolutions below 30 m it forces flow "through the width of a single cell", producing
"unrealistically high water heights". This project runs at exactly 30 m, i.e. right at the boundary
the paper warns about. Disabling the pressure term removes the mechanism that would counteract it.

**Suggested direction.** Re-enable the solver after P1 is fixed — its current failure mode
(high-frequency noise) is plausibly a downstream symptom of the broken accumulation field rather
than an inherent property at 30 m. Two specific things to check when re-enabling:

1. **Exponent of `h` in the velocity.** The 2022/2023 papers write Eq. 15 as
   `u = sqrt( h^(3/2) / n · (...) )`. Deriving from the friction term in Eq. 13/14, which is
   `g·n·u|u|/h^(2/3)`, the factor should be `h^(2/3)`, not `h^(3/2)` — the published exponent looks
   like a typo. The code in `adaptive_diffusive_solver()` computes `h_power_limited = h**(3/2)` and
   then `q = h**(5/3) * u`, so the effective flux exponent is `3/2 + 5/3 = 19/6`; the internally
   consistent choice would give `2/3 + 5/3 = 7/3`. This discrepancy is worth checking against the
   paper text before changing anything.
2. **The artificial-velocity schedule.** §2.4 describes "gradually decreasing artificial velocity";
   the code instead scales the *timestep* down linearly (`dt = initial_dt * (1 - i/max_iterations) * 0.8`).
   That is not the same scheme.

---

### P4 — `f_ss` deviates from the paper's Eq. 10–11 (HIGH)

**Claim.** The partial steady-state compensation is not computed as the papers specify, and the
catchment shape parameter `b` is obtained by a global approximation rather than per cell.

**Paper formulation (2023, Eq. 4–11).** Two conditions are solved *per cell*:

- Eq. 5: `⟨s⟩ = Δx · AF(AF(1)) / AF(1)`, i.e. the mean flow-path length, obtained by accumulating the
  unit-count field with itself.
- Eq. 6: `1 = AF(1) · (Δx / s_max)^(1+b)`.
- Eq. 10–11: `f_ss = max(Q_t(s)) / (CDF(1)·R) = CDF(s_ss)` when `s_max > s_ss`, else `f_ss = 1`.

**Code formulation.** `_apply_partial_steady_state_compensation()` instead takes a global
`mean_s / s_max` ratio to estimate a single `b`, then applies
`f_ss = (s_ss / s_local)^(1+b)`, clipped to `[0.05, 1.0]`. Both the shape parameter and the
functional form differ from the paper.

**Current impact: none.** The run log shows `s_max = 747 m` against `s_ss = 2880 m`, so the condition
`s_max > s_ss` is false, `f_ss = 1` everywhere, and the step is a no-op on this domain. The
divergence therefore does not affect any number in this snapshot — but it would immediately
matter on a larger catchment or a longer event, where the step is meant to do real work.

**Suggested direction.** Implement Eq. 5 and Eq. 6 using the unit-count accumulation field
(`_compute_topographic_drainage_area()` already computes it), solve for `b` per cell, and use
`f_ss = CDF(s_ss)`.

---

### P5 — `numba` is unavailable, so all hot loops run in pure Python (MEDIUM)

**Claim.** The optional acceleration path is disabled in the environment used for these runs, and
the fallbacks are triple-nested Python loops.

**Evidence.** `import numba` fails with
`ImportError: Numba needs NumPy 2.4 or less. Got NumPy 2.5.` The environment has NumPy 2.5.3, and the
code catches the failure and sets `NUMBA_AVAILABLE = False` (module top, around the `njit` shim).

**Consequence.** `fill_depressions()`, `_compute_steepest_descent_flow()`,
`_compute_flow_path_distance()`, `compute_arrival_time()` and the accumulation fallbacks all iterate
in Python. A single run of the 225 × 205 domain takes **~60 s**. This is tolerable for the snapshot
but will not scale to a realistic catchment.

---

### P6 — `INPUT_rainfall-aligned-utm50n.tif` contains all zeros (MEDIUM)

**Claim.** The rainfall raster read by the pipeline holds no rainfall.

**Evidence.**

```
INPUT_rainfall-aligned-utm50n.tif  205 x 225  EPSG:32650
  min = 0.0   max = 0.0   mean = 0.0   std = 0.0
```

Its TIFF tags still advertise the original design storm (`peak_rate_mm_h = 50`,
`notes = "Uniform-ish blob: 50 mm/h center, 25 mm/h mid, 5 mm/h outer"`), so the file was written
from a storm definition but the array written was empty.

**Why the run still produces results.** `CODE_sffs_config.yml` sets `rainfall_mode: uniform`, which
discards the loaded raster and substitutes a constant 50 mm/h (× `rain_gain` 2) in memory. The run
prints `Rainfall data loaded - range: 1.39e-06 to 1.39e-05 m/s` followed by
`Rainfall mode=uniform: 50 mm/hr everywhere`, so the load succeeded but the values were replaced.

**Consequence.** Switching back to `rainfall_mode: spatial` or `valley` would silently run the model
on zero rainfall and produce an all-zero result that still reports success.

---

### P7 — The optimisation objective is misaligned with the goal (MEDIUM)

**Claim.** Ten iterations of tuning drove Moran's I down to 0.132 under the stated target
"Moran's I < 0.7", but a dendritic drainage network is by nature *positively autocorrelated*.
Low Moran's I indicates spatial decorrelation, which is the opposite of a channel network.

**Evidence.** `REPORT_iteration-log-10-rounds.txt` records the final state as
`morans_i = 0.132`, `speckle = 0.677`, `log_h_q = 0.825`, `h_max = 56 cm`. The same log's "stop
targets" line reads `morans<0.7, log_h_q>0.85, rain_corr~0` — and the final `log_h_q` of 0.825 still
misses the stated 0.85 bar, though the row is labelled `FINAL`. Meanwhile `speckle_frac` remains
0.68, so the cell-level noise the target was meant to remove is still present.

Running `CODE_script_diagnose_blobbiness.py` on the current `OUTPUT_flow-height.tif` reproduces:
`morans_i = 0.132`, `speckle_frac = 0.677`, `log_h_q_corr = 0.825`, `rain_corr = −0.019`,
`h_p95 = 0.0876 m`, `wet_frac = 0.9998`, `cc_max_area = 2773`.

Note `wet_frac ≈ 1.0`: essentially every cell is "wet". That is characteristic of a uniform
sheet-flow field, not of inundation confined to channels.

**Suggested direction.** Replace Moran's I with metrics that reward the intended structure — for
example the fraction of depth contained in cells above a drainage-area threshold, network
connectivity from headwaters to outlet, or agreement between the wet cells and DEM valley floors.

---

### P8 — Stream burning carves ~10 % of the domain (LOW)

**Claim.** The channel-burning step modifies far more cells than a channel network should occupy.

**Evidence.** The run prints `Stream burn: 4688 cells (>= p90 unit acc), depth=0.50 m`. The valid
domain is 46,125 cells, so ~10 % of all cells are lowered by 0.5 m.

The channel cells are selected using a unit-count accumulation (`_stream_burn()`, with
`stream_burn_percentile: 90`), which is subject to the same plateau truncation as P1 — so the
network being carved is itself unreliable.

---

### P9 — Parameter provenance and log text disagree with the actual run (LOW)

Three inconsistencies that make the run hard to audit:

| Where | Says | Actual |
|---|---|---|
| stdout | `Rainfall mode=uniform: 50 mm/hr everywhere` | `rain_gain: 2.0` makes it **100 mm/h**; the printed message ignores the gain |
| `DATA_DEM_SOURCES.txt` | `Grid: 205 x 225 cells, ~0.0 m resolution` | The DEM is 30 m; the file formats the *pre-reprojection* transform (`dem_transform`, a WGS84 degree grid) instead of the UTM one |
| `CODE_sffs_config.yml` | `rainfall_mode: uniform` | Masks the all-zero `INPUT_rainfall-aligned-utm50n.tif` (P6), so the file appears to be in use |

**Suggested direction.** Print the effective intensity including the gain; write the UTM pixel size
into the provenance note; and either fix or remove the stale rainfall raster so the config choice is
honest.

---

### P10 — No version control; stale artefacts retained (LOW)

**Claim.** The original project is not a git repository (`git status` → `fatal: not a git
repository`), so the ten optimisation rounds cannot be reproduced exactly.

**Evidence.** The only record of the tuning history is `REPORT_iteration-log-10-rounds.txt` (a
hand-maintained table) and `REPORT_blob-metrics-before-after.txt` (a two-state snapshot). There is
no per-round code state.

The original tree also retains three artefacts that are not part of the method: `Flood.tif`
(a depth-like raster measured at 0–6.4 m, σ = 0.55 m, in EPSG:3857 at ~306 m — unsuitable as
terrain), `model_dis.wat` (an unrelated WebAssembly asset), and `data/input/rainfall.tif` (the
all-zero orphan described in P6).

Additionally, NumPy 2.5 triggers `DeprecationWarning: Setting the shape on a NumPy array has been
deprecated` from the `rasterio` read paths in both `CODE_test_sffs_main_pipeline.py` and
`CODE_script_diagnose_blobbiness.py`.

---

## 3. Problem summary

| ID | Severity | Problem | Affects reported results? |
|---|---|---|---|
| P1 | Severe | D8 accumulation terminates on flat/filled terrain; filling raises unroutable cells from 4.7 % to 38.9 %; only 0.32 % of runoff accumulated | Yes — invalidates discharge and depth |
| P2 | Severe | Mass-balance check mixes m³ and m³ s⁻¹ | Yes — the stated closure is unsupported |
| P3 | High | Paper step ④ (diffusive solver) disabled; outputs are kinematic-only | Yes — output is not the full method |
| P4 | High | `f_ss` deviates from Eq. 10–11; `b` not solved per cell | No, on this domain (`s_max < s_ss`) |
| P5 | Medium | `numba` unavailable; pure-Python hot loops (~60 s/run) | No, performance only |
| P6 | Medium | Runtime rainfall raster is all zeros | No, masked by `rainfall_mode: uniform` |
| P7 | Medium | Optimisation target (low Moran's I) opposes the intended structure | Yes — shaped the tuning, not the physics |
| P8 | Low | Stream burn carves ~10 % of the domain | Partially |
| P9 | Low | Log text and provenance disagree with the actual run | No, auditability only |
| P10 | Low | No version control; stale artefacts retained | No, reproducibility only |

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

## 5. Suggested repair order

1. **P1** — add a minimum elevation increment `δ` during DEM correction (paper Eq. 21). Then verify
   that peak discharge rises from 3.60 m³/s toward the ~10² m³/s scale implied by domain runoff.
2. **P2** — rewrite the mass-balance check as a domain integral of the accumulated flux plus a
   boundary outflow integral.
3. **P3** — re-enable the diffusive solver and check the `h` exponent against Eq. 13–15 (see the note
   in P3 before changing code).
4. **P7**, then **P4** — adopt structure-aware metrics, and implement `f_ss` per Eq. 4–11 so it is
   correct on larger domains.
5. **P6**, **P9** — remove or regenerate the stale rainfall raster; correct the logging so the
   reported intensity and resolution match the run.
6. **P5**, **P8**, **P10** — resolve the `numba`/NumPy version conflict for scale, re-examine the burn
   threshold once P1 is fixed, and place the project under version control.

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

## 7. How to verify the claims here

```bash
# Reproduce the run recorded in this snapshot
python CODE_test_sffs_main_pipeline.py

# Reproduce the spatial diagnostics (Moran's I, connected components, speckle)
python CODE_script_diagnose_blobbiness.py
```

Then check, in order:

1. Run `python CODE_script_verify_accumulation.py`. The line
   `[after filling ] cells with no strictly lower neighbour: 17413 (38.93 % of valid)`
   is the P1 signature; compare it against the `4.73 %` on the previous line.
2. Compare the **minimum** of `OUTPUT_discharge.tif` against the single-cell runoff rate
   (0.0250 m³/s) — equality confirms zero upstream contribution at that cell.
3. Compare the **maximum** of `OUTPUT_discharge.tif` (3.60 m³/s) against domain runoff
   (1,118 m³/s) — the ratio (0.32 %) is the accumulation shortfall.
4. Read the mass-balance block printed at the end and confirm the units of each term (P2).
5. Confirm `use_diffusive_solver: false` in `CODE_sffs_config.yml` and
   `Skipping diffusive solver` in the run log (P3).
6. Read `min`/`max` of `INPUT_rainfall-aligned-utm50n.tif` — both are 0 (P6).
