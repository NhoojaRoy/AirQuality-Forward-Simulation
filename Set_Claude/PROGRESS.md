# Layer-2D PM₂.₅ — progress checkpoint

Brief: `Set_Claude/CLAUDE_2D_PM_IMPLEMENTATION.md` · Status: **Phase 4 framework complete; repo restructured for real data (2026-12-02)**

## Layout decisions

- The brief refers to `CMAQ_sim/CLAUDE.md`, `docs/INTERFACES.md`, `src/pm25sim/`, `PM25Simulator`, SSAQ and a legacy 3D/terrain mode. **None of these exist in this repository**, so there were no legacy APIs to preserve and no conventions to inherit.
- Following the brief's layout note:
  - helper modules go in `tools/layer2d/`
  - main modules go in `src/airquality/layer2d/`
  - tests and checks go in `Set_Claude/tests/`
- `tools` is imported as a top-level package from the project root. `python -m` adds the current directory to the import path, so commands must be run from the project root. `Set_Claude/tests/conftest.py` adds the project root for pytest.

## Phase 1 requirements and where they are covered

| Requirement | Where | Test |
|---|---|---|
| Immutable `Grid`, snapped/padded square cells, nx/ny alternative with coverage error | `tools/layer2d/grid.py` | `test_grid_snapping_buffer_and_nonsquare_ordering` |
| Row 0 south, column 0 west; rectangular extent (nx ≠ ny) | grid | same, `test_face_shapes_orientation_and_locate` |
| U faces (ny,nx+1), V faces (ny+1,nx); positive U/V point toward increasing x/y; `locate_face`, `check_shapes` | grid / engine | `test_face_shapes_orientation_and_locate` |
| CRS, lon/lat, read-only arrays (DEM/forest/ROI/solid) | grid | `test_grid_is_immutable_and_lonlat` |
| Upwind advection Q = u·H·L; harmonic-mean K with conductance G = K·H·L/d | `tools/layer2d/engine.py` | `test_step_matches_stated_discrete_equation` (independent loop-based reference, rtol 1e-13) |
| One-cell shift at Courant number 1 | engine | `test_one_cell_shift_courant_one` |
| Constant field preserved, divergence-free and with divergent wind + top exchange | engine | `test_constant_field_divergence_free_and_with_top_exchange` |
| Periodic mass conservation | engine + boundary | `test_periodic_mass_conservation_streamfunction_wind` (discrete streamfunction wind) |
| Gaussian diffusion vs. analytic, convergence | engine | `test_gaussian_diffusion_matches_analytic_and_converges` (error ratio > 3.5 when h is halved) |
| Advection: exact centroid motion, first-order convergence | engine | `test_upwind_centroid_exact_and_first_order_convergence` |
| Zero-K no-flux barrier | engine | `test_zero_k_barrier_blocks_diffusion` |
| Explicit solid cells block both advective and diffusive flux | grid.open_faces / boundary.face_masks | `test_solid_cells_block_advection_and_diffusion` |
| Exact exponential deposition, dry/wet split | `engine.deposit` | `test_deposition_exact_exponential_and_split` |
| Emission units: point µg/s, area µg/m²/s, boundary injection µg/s | `tools/layer2d/sources.py` | `test_emission_unit_conversion_point_area_boundary` |
| Both boundary signs (inflow uses external C, outflow uses interior C) on all four sides | engine / boundary | `test_boundary_signs_inflow_and_outflow` |
| Diffusion boundaries: zero-gradient, Dirichlet (half-cell distance), signed outward flux; exhaustion rejected | engine | `test_diffusion_boundary_modes` |
| Budget closure with every entry active | engine.step / run.integrate | `test_budget_closes_with_every_entry_active` (residual < 1e-12 × mass) |
| Combined stability: dt·(A_out + G_sum)/V + exhaustion ≤ safety; reduces to (\|u\|+\|v\|)/h + 4K/h² | engine | `test_stability_reduces_to_square_grid_formula_and_modes` |
| Strict mode fails with time, location, requested dt and allowed dt; adaptive mode subdivides; steps capped at output times and discontinuities | `engine.choose_dt`, `src/airquality/layer2d/run.py` | same |
| Never clip a negative silently; an unstable step raises | engine.step | `test_unstable_step_is_rejected_not_clipped` |
| `divergence_free` closure rejects divergent wind; top exchange requires an explicit c_aloft | engine | `test_divergence_free_closure_rejects_divergent_wind` |
| Strict boundary schema (paired periodic sides, incompatible modes, vector lengths, unknown keys, negative concentration) | `tools/layer2d/boundary.py` | `test_boundary_config_rejections` (6 cases) |
| Periodic seam consistency; sources outside the domain / negative / duplicate rejected | boundary / sources | `test_periodic_seam_and_source_rejections` |

### Documented numerical conventions

- **Negative residual tolerance:** `NEG_RTOL = 1e-12 × max(1, max C)` [µg/m³]. Values within this tolerance below zero are set to 0, and the mass added is recorded in the `clipped` budget entry. Anything more negative raises `StabilityError`.
- **Dirichlet diffusion:** conductance 2·K_cell·H, i.e. the half-cell distance using the cell-centre K.
- **Flux boundary:** the value is the signed **outward** PM flux in µg/m²/s across the face area h·H. Positive outward flux adds the exhaustion term F_out/M to the stability rate, and a cell with zero mass makes the step impossible, so it is rejected.
- **Budgets:** in µg, float64. `boundary_advection` and `boundary_diffusion` are positive into the domain, with a breakdown per side. Periodic sides report 0. `top_exchange` is the net into the domain. Deposition entries are positive losses. `residual` = after − before − Σ sources + Σ losses.
- **Time sampling:** forcing and source rates are sampled at the start of each step (first order). Steps are capped at the next output time, forcing break and source break.

## Changed paths

- New: `tools/__init__.py`, `tools/layer2d/{__init__,grid,forcing,boundary,sources,engine}.py`
- New: `src/airquality/layer2d/{__init__,run}.py`
- Re-created: an empty `src/airquality/__init__.py`, needed because the package cannot build without it after the user deleted it
- New: `Set_Claude/tests/{conftest,test_layer2d_phase1}.py`, `Set_Claude/PROGRESS.md`
- `pyproject.toml`:
  - removed the dead `[project.scripts] airquality = "airquality:main"` entry (its `main` was deleted)
  - added the dev dependency `pytest>=9.2.0`
  - `uv.lock` updated to match

## Commands and results

```text
uv run pytest Set_Claude/tests -q
26 passed in 0.33s

uv run python -m airquality.layer2d.run --mode adaptive --dt 600
mode=adaptive frames=13 substeps=108 dt=[85.7, 214.3] s max_combined=0.900
residual=-2.08e-04 ug on mass 1.2e12 ug

uv run python -m airquality.layer2d.run --mode strict --dt 120
mode=strict frames=13 substeps=180 dt=[120.0, 120.0] s max_combined=0.504

uv run python -m airquality.layer2d.run --mode strict --dt 600
StabilityError: t=0 s: requested dt=600 s exceeds allowed dt=214.286 s at cell (j=1, i=1), (x=1500.0, y=1500.0) m
```

Synthetic case:
- 40×25 grid, 1 km cells, H = 100 m
- u = 3 m/s, v = 1 m/s, K = 50 m²/s
- open boundaries and aloft background at 10 µg/m³
- vd = 0.002 m/s
- one 5×10⁶ µg/s point source
- Gaussian initial puff

## Open issues / deferred

- Forcing currently comes only from in-memory providers (`ConstantForcing`, `FunctionForcing`). ERA5/NetCDF/CSV, remapping, rotation and time interpolation are Phase 2.
- Source rates accept Python callables in code only. The safe expression grammar (AST → SymPy allowlist) for TOML configs is Phase 2.
- Frames are held in memory by `integrate`. Zarr/memmap output, manifest, viewer and report are Phase 3.
- `face_masks` and the boundary data are recomputed on every step. The brief's reusable work arrays and profiling are deferred until a benchmark shows they matter.
- Time-indexed boundary values are supported as callables `t -> value`. Tabulated time axes come with the config work.
- **Adaptive vs. strict step sizes:** they give different upwind numerical diffusion, about u·h·(1−ν)/2 where ν is the Courant number. This is expected for a first-order scheme. The tests compare total mass (1%) and require identical results when the requested dt is already stable.

## Phase 2 — inputs and regional integration (2026-12-02)

### Modules

| Module | Location | What it does |
|---|---|---|
| `config.py` | `src/airquality/layer2d/` | `load_config`, `validate_config`, CLI. Strict schema: unknown keys are rejected; errors name `section.key` and the units; relative paths are resolved from the TOML folder; `end_utc` and `nsteps` are mutually exclusive; obstacles need `obstacle_experiment = true`; checks wet-law coefficients, the aloft background for top exchange, and source kind/units |
| `set_grid_param.py` | `src/airquality/layer2d/` | `load_region` (feature selected by property/value, Polygon/MultiPolygon with holes, projected-metres CRS, UTM-zone footprint check), `build_grid` (snapped square cells, buffer, nx/ny alternative, ROI rasterized for reporting only, obstacles → solid), `align_terrain` (average when aggregating, bilinear when refining; NODATA; datum metadata and conflict check), `align_land_cover` (fraction: area average; categorical: nearest onto a finer grid, then fractions), `open_meteorology`, `build_remap`, `prepare_forcing`, `load_initial_concentration`, `prepare_contours`, `load_k` |
| `run.py` (extended) | `src/airquality/layer2d/` | `initialize` (timed setup steps, warnings), `preflight` (forcing coverage, worst-case stability over every forcing knot, strict-mode early failure, memory estimate vs. `max_ram_gb`, cell/ROI/solid counts, units), `run`, and a CLI taking a config path |
| `meteo.py` | `tools/layer2d/` | Dataset registry (`era5_single_levels` u100/v100 at 100 m and 0.25°, `era5_land` u10/v10 at 10 m and 0.1°, `layer_mean`, `synthetic`) and mislabel checks. NetCDF reader: CF decoding, scale/offset/fill handled, `valid_time`/`time` aliases, units checked, axes named explicitly and transposed, longitude normalized to [-180, 180), axes sorted ascending, gaps/duplicates rejected, missing values rejected per slice. CSV reader: explicit columns, declared units, UTC, duplicates rejected, complete-lattice check. `deaccumulate` (hourly interval, or since-reset with reset hours; m or mm) |
| `remap.py` | `tools/layer2d/` | Bilinear weights on a regular lat/lon grid (no extrapolation; exact at the end knot), east/north unit vectors in the projected basis, `FaceRemap` (u faces, v faces, centres), arrays for caching |
| `forcing.py` (extended) | `tools/layer2d/` | `MeteoForcing`: remap → time interpolation of each geographic component → rotation → normal face component. Linear, or windowed PCHIP (knots k−1..k+2, which reproduces global PCHIP exactly; `extrapolate=False`). Bounded LRU knot cache. Piecewise-constant precipitation rates, with forcing knots reported as discontinuities. Also `KProvider` (scalar / static / timed linear or previous), `wet_law` (none / constant / power_law), `ModelForcing` |
| `expressions.py` | `tools/layer2d/` | AST allowlist → SymPy constructors. Allowed: `t`, `pi`, `e`, numbers, + − × ÷ \*\*, sin/cos/tan/exp/log/sqrt/tanh/abs/min/max. At most 300 characters and depth 24. Raw config never reaches `eval`, `sympify` or `parse_expr`; only the constructed SymPy tree is passed to lambdify |
| `sources.py` (extended) | `tools/layer2d/` | `schedule`: constant, expression, or CSV table (`elapsed_s`, `rate`; previous with breakpoints, or linear). Rates are checked finite and ≥ 0 over the whole run before stepping |
| `cache.py` | `tools/layer2d/` | npz disk cache keyed by source file identity, grid geometry, CRS and method |
| `synthetic.py` | `tools/layer2d/` | ERA5-like synthetic NetCDF: u100/v100, t2m, hourly tp |

### Data and config

- `data/config/kanchanpur_synthetic.toml`: the commented, editable template. It is also the offline Kanchanpur example.
- `data/synthetic/era5_like_kanchanpur.nc`: 25 hourly knots at 0.25°. Synthetic, not observations.
- `data/synthetic/kiln_schedule.csv`: 48 h step schedule.

### Engine change

- **Adaptive mode** now spreads the remaining time to the next cap evenly: `dt = remaining / ceil(remaining / dt_max)`. This removed a 0.04 s sliver step. Strict mode is unchanged.

### Phase 2 tests (`Set_Claude/tests/test_layer2d_phase2.py`, 44 tests)

| Acceptance item | Test(s) |
|---|---|
| Strict TOML, key/unit errors, path resolution, CLI | `test_template_validates_and_resolves_paths`, `test_config_rejections_name_key_and_units` (11 cases), `test_config_source_kind_units_and_cli_failure` |
| GeoJSON/CRS/DEM, MultiPolygon with holes, zone check | `test_region_grid_roi_and_dem` (ROI = 1618 cells vs. 1610 km² official area), `test_region_selection_and_zone_errors`, `test_multipolygon_with_hole_rasterizes`, `test_dem_bilinear_when_finer_and_cache` |
| Land cover | `test_land_cover_categorical_and_fraction` |
| Explicit solid masks | `test_obstacle_solid_cells_from_geojson` (config flag tested in the rejections) |
| Interpolation endpoints / axis order / coverage failure | `test_bilinear_exact_for_linear_fields_endpoints_and_extrapolation`, `test_netcdf_packed_descending_lat_and_axis_normalization`, `test_preflight_strict_and_coverage_failures` |
| Rotation | `test_rotation_matches_meridian_convergence` (against `pyproj` meridian convergence) |
| NetCDF / CSV providers, gaps, units, mislabeled datasets | `test_netcdf_gaps_units_and_mislabels`, `test_csv_lattice_matches_netcdf_and_rejections` |
| Time interpolation (linear, windowed PCHIP = global PCHIP, no overshoot) | `test_time_interpolation_linear_and_windowed_pchip` |
| Precipitation conservation across resets and output times | `test_precipitation_deaccumulation_conserves_across_resets_and_outputs` (ERA5-Land 00 UTC reset, odd output times) |
| Mismatched K | `test_k_providers_shape_sign_and_policy` |
| Source expression rejection | `test_source_expression_grammar`, `test_source_expression_rejections` (13 cases), `test_source_schedules_validate_rates` |
| ROI reported without walling off the district; offline synthetic Kanchanpur run | `test_end_to_end_synthetic_kanchanpur_offline` |
| Strict-mode preflight failure | `test_preflight_strict_and_coverage_failures` |

### Commands and results (Phase 2)

```text
uv run pytest Set_Claude/tests -q
70 passed in 1.56s          (26 phase 1 + 44 phase 2)

uv run python -m airquality.layer2d.config data/config/kanchanpur_synthetic.toml
valid: kanchanpur_synthetic 2026-01-15 00:00:00Z -> 2026-01-15 18:00:00Z, 3 sources

uv run python -m airquality.layer2d.run data/config/kanchanpur_synthetic.toml
grid 69 x 86 @ 1000 m, H = 100 m, EPSG:32644; active 5934, ROI 1618, solid 0
stability: min allowed dt 118 s at t=18000 s; requested 120 s; frames=37 substeps=547 dt=[60, 120] s
budget [ug]: boundary_advection=1.006e13, top_exchange=9.96e11, emissions=2.29e11, boundary_injection=1.30e11,
             dry_deposition=1.089e13, wet_deposition=3.26e12, residual=-9.9e-04 (mass 8.9e12)
setup (cached): grid_and_terrain 0.04 s, meteorology_io 0.11 s, remap 0.00 s; engine 0.34 s
```

Outputs are written to:
- `outputs/reports/kanchanpur_synthetic_preflight.txt`
- `outputs/runs/kanchanpur_synthetic/{result.npz, metadata.json}`
- `outputs/cache/`

### Changed paths (Phase 2)

- New: `src/airquality/layer2d/{config,set_grid_param}.py`
- New: `tools/layer2d/{meteo,remap,expressions,cache,synthetic}.py`
- New: `data/config/kanchanpur_synthetic.toml`, `data/synthetic/{era5_like_kanchanpur.nc,kiln_schedule.csv}`
- New: `Set_Claude/tests/test_layer2d_phase2.py`
- Extended: `src/airquality/layer2d/run.py`, `tools/layer2d/{forcing,sources,engine}.py`
- `pyproject.toml` / `uv.lock`: added `xarray`, `scipy`, `sympy`, `netcdf4`

### Open issues (Phase 2)

- **No real data was available**, so there are no ERA5 files, no land-cover raster and no observation stations. Station coordinates, time zones, real source coverage and units can't be verified yet. The template's wet-law coefficients and emissions are synthetic placeholders.
- **"DEM minus source model orography" is not reported:** it needs the ERA5 `z` (orography) field to be supplied. Slopes and DEM coverage are reported.
- **About 45% of the padded grid has no DEM:** the SRTM extract is clipped to Nepal, so the Indian side of the buffer has none. This is reported as a warning; the cells stay active for transport.
- **Scattered (non-lattice) meteorology** needs a separately declared provider. It is not implemented, and such data is rejected by the CSV lattice check.
- **Run output** is a single `result.npz` plus `metadata.json` as a stop-gap. Phase 3 replaces it with chunked Zarr, a manifest, batch flushing and failure status.
- **Temporary test configs:** `short_config` in the tests writes a temporary TOML next to the template, because relative paths must resolve, and deletes it in `finally`.
- **Possible `.gitignore` entries:** consider adding `outputs/cache/` and `outputs/runs/`.

## Phase 3 — storage, viewer and reporting (2026-12-02)

### Modules

| Module | Location | What it does |
|---|---|---|
| `output.py` | `src/airquality/layer2d/` | Run folder layout: `outputs/runs/<label>/`, containing `data.zarr`, `manifest.json` and `diagnostics.jsonl`. Provides `open_run` / `RunWriter.write_frame` / `flush` / `finalize` / `fail`, and `read_run` / `read_frame`. Details: Zarr v3 arrays pre-allocated time-major with chunks of `(batch_frames, …)`; in-order writes enforced; buffered flush of `batch_frames` saved frames; the manifest is replaced atomically after each flush; status `running` → `completed` only when every expected frame exists, otherwise `failed` with the error; reader with bounded LRU cache and one timestamp index for every field and diagnostics row |
| `run.py` (extended) | `src/airquality/layer2d/` | The integrator takes an `on_frame` callback (`keep_frames=False` in production). Each saved frame stores C, face winds, centre winds (grid basis), speed, K, temperature and precipitation (mm/h), all from the same timestamp. Snapshots use the precipitation interval ending at t (at t=0, the first interval). Frame diagnostics: stability maxima and worst cell since the previous frame, substeps, dt range, interval budget, engine time, per-source rate and local C, inflow C per side. Static fields: DEM, ROI, forest, solid, lon/lat, plus coordinates. Writes `reports/<label>/preflight.txt`. Records failures in the manifest |
| `viewer.py` | `src/airquality/layer2d/` | `open_viewer`, `Viewer.draw_frame`, `export_mp4`, `benchmark`, CLI. Two panes: PM₂.₅ (inferno, fixed limits, outside-ROI cells at 45% opacity, DEM contours with labels, district outline, source markers) and wind (decimated quiver with fixed speed scale and colorbar, quiverkey, DEM shading and contours). Artists are created once and updated in place; one playback timer; play/pause and seek slider; blitting with static overlays redrawn above animated artists in z-order; falls back to `draw_idle`; streaming ffmpeg MP4 export; checks that the diagnostics row matches the frame index |
| `report.py` | `src/airquality/layer2d/` | `select_histogram_times` (nearest saved frame to 0/25/50/75/100%; offsets and repeats disclosed), `render_histograms` (one 5-panel strip per variable; same bins within a strip; ROI mask; missing counts; static/unchanged fields flagged), `write_summary` (`diagnostics_summary.txt` + `metrics.json`), `compare_observations` (station CSV → model vs. persistence vs. background: MAE/RMSE/bias; explicitly not a validation), `build_report`, CLI |
| `style.py` | `tools/layer2d/` | Loads the project plot style from `Set_Claude/plotting.py` |

### Other changes

- **`Set_Claude/airquality.mplstyle` / `plotting.py`:** `axes.unicode_minus: False` and mathtext set to CMU Bright, because the font has no U+2212 minus or ²/³ glyphs. Matplotlib's font-lookup warnings are silenced. Labels use `m$^3$`.
- **Output paths:**
  - images: `outputs/images/<simulation_date>/<label>_hist_<var>.png` (plus an optional MP4)
  - reports: `outputs/reports/<label>/{preflight.txt, diagnostics_summary.txt, metrics.json}`
  - `<simulation_date>` is the modeled start date (UTC).
- **Stop-gap removed:** the Phase 2 `result.npz` / `metadata.json` output is gone. `run()` now returns `(setup, preflight, result, run_dir, manifest)`.

### Phase 3 tests (`Set_Claude/tests/test_layer2d_phase3.py`, 10 tests)

| Acceptance item | Test |
|---|---|
| t=0 and end frames, timestamp consistency, manifest, profiling keys | `test_manifest_frames_and_timestamps` |
| Results independent of flush size (batch 1 / 5 / 7, bitwise equal) | `test_results_independent_of_flush_size` |
| Correct source and boundary metrics | `test_source_and_boundary_metrics`, `test_precipitation_snapshot_aligns_with_interval` |
| Both panes share the timestamp; headless render; slider seek; play/pause; FPS | `test_viewer_panes_share_timestamp_and_render_headless` |
| MP4 export (skipped without ffmpeg) | `test_mp4_export` |
| Histogram coverage, offsets/repeats, static fields | `test_histogram_selection_and_strips` |
| Summary contents and metrics | `test_summary_contents` |
| Optional observation comparison | `test_compare_observations` |
| Manifest failure handling, partial frames, write order | `test_failure_status_partial_frames_and_order` |

### Commands and results (Phase 3)

```text
uv run pytest Set_Claude/tests -q
80 passed in 13.64s        (26 phase 1 + 44 phase 2 + 10 phase 3)

uv run python -m airquality.layer2d.run data/config/kanchanpur_synthetic.toml
  -> outputs/runs/kanchanpur_synthetic/{data.zarr, manifest.json, diagnostics.jsonl}
  -> outputs/reports/kanchanpur_synthetic/{preflight.txt, diagnostics_summary.txt, metrics.json}
  -> outputs/images/2026-01-15/kanchanpur_synthetic_hist_{C,speed,wind_u,wind_v,K,temperature,precipitation,dem}.png
  timings [s]: grid+terrain 0.041, meteorology I/O 0.171, remap 0.002, engine 0.368, write 0.08–0.14, render ~1.8

uv run python -m airquality.layer2d.viewer outputs/runs/kanchanpur_synthetic --export outputs/images/2026-01-15/kanchanpur_synthetic.mp4
  wrote 37-frame MP4 (531 kB)

Viewer benchmark (Agg, blit, requested 10 fps = 100 ms budget):
  Kanchanpur 69x86, 37 frames x 2:  mean 20–28 ms, p95 22–34 ms
  300x300 grid, 48 frames x 2, stride 10: mean 21.6 ms, p95 24.6 ms
```

### Open issues (Phase 3)

- **Manual scrubbing on an interactive backend has not been tested,** because the tests run headless. To check it: `uv run python -m airquality.layer2d.viewer outputs/runs/kanchanpur_synthetic` (macOS backend), then drag the slider and press play.
- **Memory:** the writer pre-allocates Zarr arrays for the expected frame count and keeps at most `batch_frames` frames in memory. The integrator holds two concentration buffers plus per-step work arrays.
- **Storage dtype:** `float32` storage rounds saved frames (about 1e-7 relative). Budgets and physics stay float64.
- **Observation comparison** is implemented but has no real station data and no predefined acceptance thresholds. That belongs to Phase 4.

## Phase 4 — evaluation framework (2026-12-02)

No real data exists in the repository: no ERA5, no station observations, no emissions inventory. On the user's instruction, the evaluation **framework** was built and its mechanics checked with a clearly labelled **synthetic twin test**. **Real-world accuracy remains unverified.**

### User decisions (2026-12-02)

- **Approach:** build the framework now; score real data once supplied.
- **Acceptance rule `beat_baselines`:** on held-out data, the hourly MAE must be lower than **both** the persistence baseline (previous observed hour) **and** the background baseline (mean of the calibration-period observations). The **median** |model − observed daily-peak hour| must also be ≤ **3 h**. Thresholds were recorded as decided at 2026-12-02T00:00Z.

### Module: `src/airquality/layer2d/evaluate.py`

**Protocol schema** (`[evaluation]` TOML):
- Strict keys.
- Calibration and held-out dates must be disjoint.
- Optional held-out-only stations.
- The thresholds' `decided_utc` must not be in the future.

**Protocol lock:** `outputs/reports/<label>/evaluation_protocol.lock`. It stores a hash of the thresholds, splits, observation file and base config. Any change after held-out scoring is refused ("frozen — start a new evaluation label").

**Observation checks:**
- `time_local` + IANA zone (e.g. Asia/Kathmandu, UTC+05:45), or `time_utc`, which must carry Z.
- Duplicates and stations with changing coordinates are rejected.
- Negative or non-finite values are dropped and counted.
- Stations outside the grid are excluded and reported. Stations outside the ROI are kept.

**Windows:**
- One UTC day per window, plus `spinup_hours` of unscored spin-up.
- Each window keeps only its own day [00Z, 24Z), so there's no double counting.
- Setups are cached per (date, H). K, aloft background and emission scale are swapped without re-initializing.

**Metrics:** n, MAE, RMSE, bias, median daily-peak timing error (station-days with ≥ 12 h), and held-out station-hour coverage.

**Baselines:** persistence uses only exactly-consecutive hours. Background uses calibration dates and calibration stations only, so nothing leaks from the held-out set.

**Calibration:**
- One-at-a-time sweeps of K, H, aloft and emission scale on calibration dates.
- An optional H × emission joint scan, reporting the combinations within 5% of the best MAE.
- Selected parameters = best per sweep, with H and E from the joint scan.
- Held-out scoring is done **once** with the selected parameters.

**Identifiability:** a parameter is flagged NOT IDENTIFIED when its sweep's MAE spread is below 10% of the best MAE.

**Outputs:**
- `evaluation_summary.txt` and `evaluation_metrics.json` in `outputs/reports/<label>/`
- `<label>_heldout_timeseries.png`, `<label>_sensitivity.png` and `<label>_H_emission.png` in `outputs/images/<first held-out date>/`

**Twin generator:** `make_twin_observations` writes the observation CSV plus a `.truth.json` sidecar. The evaluation never reads the sidecar.

### Synthetic twin test (mechanics check only)

- **Truth (hidden):** K = 80 m²/s, H = 100 m, aloft = 12 µg/m³, emissions ×1.5. Noise σ = 1 µg/m³, seed 0.
- **Stations:** 4 inside Kanchanpur, 1 in the Kailali buffer, 1 outside the grid. Times are in Nepal local time.
- **Forcing:** `data/synthetic/era5_like_kanchanpur_4day.nc` (97 h).
- **Split:** calibration 2026-01-16 and 2026-01-17; held-out 2026-01-18; held-out-only station KNP_BELAURI.

```text
uv run python -m airquality.layer2d.evaluate data/config/evaluation_twin.toml      (28 s)
VERDICT (held-out): PASS  mae_below_persistence=True, mae_below_background=True, peak_timing=True
held-out   model n=120 MAE 0.778 RMSE 1.008 bias +0.045 peak 2.0 h | persistence MAE 1.264 | background MAE 1.899
selected   K=25 (truth 80), H=100 (truth), aloft=12 (truth), E=1.5 (truth)
identified: H only. K (spread 0.3%), aloft (2.3%) and emissions (4.9%) are NOT IDENTIFIED by these observations.
```

**Interpretation:**
- **K can't be recovered.** Advection dominates: the cell Péclet number u·h/K is about 50 at 4 m/s.
- **Emissions and the aloft background landed on their true values,** but with MAE differences below the noise level, so the framework correctly refuses to call them identified.
- **Mean C increases with H here.** In this setup, concentrations are controlled by inflow and by the deposition rate k = v_d/H, not by local emissions. This is a property of the synthetic configuration, not a general result.

### Phase 4 tests (`Set_Claude/tests/test_layer2d_phase4.py`, 8 tests)

| Item | Test |
|---|---|
| Protocol rejections (overlapping split, future threshold date, units, unknown keys, rule) | `test_protocol_rejections` (5 cases) |
| Time-zone conversion, duplicates, coordinate changes, invalid-value counting, UTC suffix | `test_observation_time_zone_and_validation` |
| Persistence gaps, background, peak timing, verdict logic | `test_baselines_peak_timing_and_verdict` |
| End-to-end twin, station exclusion and held-out isolation, leakage-free background, identifiability, outputs, protocol lock | `test_twin_end_to_end_lock_and_isolation` |

```text
uv run pytest Set_Claude/tests -q
88 passed in 18.52s        (26 phase 1 + 44 phase 2 + 10 phase 3 + 8 phase 4)
```

### Changed paths (Phase 4)

- New: `src/airquality/layer2d/evaluate.py`
- New: `data/config/evaluation_twin.toml`
- New: `data/synthetic/{era5_like_kanchanpur_4day.nc, twin_observations.csv, twin_observations.truth.json}`
- New: `Set_Claude/tests/test_layer2d_phase4.py`
- New outputs: `outputs/reports/kanchanpur_twin_eval/`, `outputs/images/2026-01-18/kanchanpur_twin_eval_*.png`
- **Note:** the twin's protocol lock is now in place. Re-running with changed thresholds or splits needs a new label, or deleting the lock on purpose.

## Real ERA5 pipeline check (2026-12-02)

- **New helper:** `tools/layer2d/era5.py` (`download_single_levels`, CLI). Credentials come from `CDSAPI_URL`/`CDSAPI_KEY` or `~/.cdsapirc`; the key is never stored in the repo. Added the `cdsapi` dependency.
- **Downloaded:** `data/era5/era5_u100v100_kanchanpur_20251215-16.nc` (44 KB). u100/v100 only, 48 h, 6×7 points over 29.5–28.25°N, 79.5–81.0°E. The file has `valid_time`, descending latitude, units `m s**-1`, and extra `expver`/`number` coordinates; the reader handles all of it unchanged.
- **Config:** `data/config/kanchanpur_era5_check.toml`. Real winds; synthetic emissions, inflow and aloft background; no precipitation; `wet_law = "none"`.
- **Run:** `uv run python -m airquality.layer2d.run data/config/kanchanpur_era5_check.toml --no-report`
  - 25 frames; dt 120 s (allowed 184 s); budget residual −4.9e-4 µg on 8.9e12.
  - Remapped winds match raw ERA5 at 80.25°E, 28.75°N within about 0.03 m/s at 00/06/12/18Z.
  - Domain wind speed: mean 1.26 m/s, max 3.8 m/s.
- **Budget observation (synthetic setups):** boundary inflow and deposition dominate the PM budget; local emissions are about 3% of inflow. Realistic inflow and background concentrations matter most for the next step.

## Restructure for real data (2026-12-02)

**Removed, at the user's request ("everything synthetic"):**
- the test suite (`Set_Claude/tests`, pytest);
- `tools/layer2d/synthetic.py` and `data/synthetic/` (synthetic forcing, kiln table, twin observations and truth);
- `kanchanpur_synthetic.toml` and `evaluation_twin.toml`;
- the `synthetic_case` / phase-1 CLI fallback in `run.py`;
- `make_twin_observations` and `observations_kind` in `evaluate.py`;
- `ConstantForcing` / `FunctionForcing`, the `"synthetic"` dataset option, `tools/layer2d/era5.py`, and all earlier outputs.

**Moved:** `engine.py` from `tools/layer2d/` to `src/airquality/layer2d/` (core computation belongs in src). `run.py` imports it from there.

**Added:**
- **`tools/cds_pull.py`:**
  - `run_needs(config)` reads the raw TOML: the region polygon plus buffer plus one 0.25° stencil cell, snapped to 0.25°, and the run span ± 1 h.
  - `pull(out, area, start, end)` makes one CDS request per month for `reanalysis-era5-single-levels` (u100, v100, t2m, tp). It unzips the instant/accum split, merges, trims to the span, drops the `expver`/`number` coordinates, and deletes the raw downloads.
  - CLI: `uv run python -m tools.cds_pull data/config/kanchanpur_era5.toml`. Credentials come from `CDSAPI_URL`/`CDSAPI_KEY` or `~/.cdsapirc`.
- **`data/config/kanchanpur_era5.toml`:** the run template. Real ERA5 wind, temperature and rain (hourly-interval accumulation); `wet_law = "none"`; no sources yet; initial, aloft and boundary concentrations marked PLACEHOLDER.
- **`data/era5/era5_kanchanpur_era5_20251214T23_20251216T01.nc`:** 65 kB, 27 h, 7×7 points.
- **Verified run:** `uv run python -m airquality.layer2d.run data/config/kanchanpur_era5.toml`. 25 frames, dt 120 s (allowed 184 s), residual −4.8e-4 µg, report with 8 histogram strips.
- **`Presentation_AQI.pptx` (project root):** 28 slides.
  - **Structure:** A core equation → B integrals (layer: Leibniz + FTC; continuity; cell: divergence theorem) → C discretization (midpoint rule, upwind + Taylor modified equation, harmonic K, top exchange/sources/removal, assembled matrix system V dc/dt = Lc + q − V D_k c, Euler + exact loss + Lie/BCH splitting error, nonnegative-matrix positivity proof, adaptive step, telescoping conservation) → D parameters (ERA5 remap/rotation/time, rain/removal, boundaries, full parameter tables) → E objects and assumptions A1–A10.
  - **Style:** every new symbol has a "Let … be …" definition; matrices bold, vectors with an arrow, scalars plain; theorems stated in full before use.
  - **Build:** scratchpad `deck/equations3.py` + `build3.js`. Passed `validate.py` and geometry/text-fit checks. PowerPoint PDF export timed out again (probably a file-access prompt), so it was not visually rendered.

**No automated tests remain.** Re-verify by running the template config and checking `residual` and `status` in the manifest.

## Exact next step

Real-data scoring needs these user inputs:

1. **ERA5 single-level files (u100/v100, plus t2m/tp if wanted)** covering the evaluation dates plus spin-up, for roughly 79.5–81.0°E, 28.25–29.5°N. Download needs a Copernicus CDS account and `~/.cdsapirc`.
2. **Hourly PM₂.₅ station CSV** (`station_id, lon, lat, time_local|time_utc, pm25`) with the true time zone. Kanchanpur may have no stations, in which case use the nearest, e.g. Dhangadhi in Kailali (inside the 10 km buffer only if it's close enough). Check station coordinates.
3. **Emission estimates** to replace the synthetic kiln/traffic/border sources.
4. **A new evaluation TOML** (copy `evaluation_twin.toml`):
   - `observations_kind = "measured"`
   - real dates, at least 2 calibration days and separate held-out days
   - **the same thresholds**, with their original `decided_utc`
   - a new label
5. **Run** `uv run python -m airquality.layer2d.evaluate <file>` once. Report the verdict as-is; don't re-tune on the held-out days.

## Week run, 28 Dec 2019 – 3 Jan 2020 (2026-12-02)

- `tools/cds_pull.py --all` also pulls u10, v10, i10fg, d2m, skt, sp, msl, blh, tcc, ssrd (the model reads only the mapped variables).
- Forcing: `data/era5/era5_kanchanpur_week_2020_20191227T23_20200104T01.nc`. 171 h, 7×7 points. u100/v100 mean 2.2 m/s, max 8.9 m/s (2 Jan); blh 10–2034 m.
- Config: `data/config/kanchanpur_week_2020.toml`, a copy of the template with a new label and dates, `time_step_s = 43200`.
  - **strict:** preflight raises `StabilityError`, allowed dt 77 s at t = 439200 s.
  - **adaptive:** 169 frames, 3501 substeps, dt 59–450 s, residual 0.14 µg; about 11 s wall time.
- Animation: `outputs/runs/kanchanpur_week_2020/week.mp4`.

## BLH, sources, forest/population pane (2026-12-02)

- **Varying H:** `[forcing.variables] mixing_depth = "blh"` with `[forcing.mixing_depth] min_m/max_m` makes H vary in time and space (ForcingFrame.H). The engine uses face-averaged H for fluxes and cell H for volume and deposition.
  - `engine.entrain` moves mass when H changes. Detrained air goes to a per-cell residual-layer reservoir (mass R, depth D; not advected), which is re-entrained first, then `aloft` air. Budget keys: `entrainment`, `residual_layer_final`.
  - Without the reservoir, the evening collapse destroyed 80–85% of the burn smoke within an hour.
- **Forest deposition:** `removal.dry_velocity_forest_m_per_s` blends v_d by forest fraction. The week config uses 0.0015 open and 0.006 forest (it was 0.05 m/s, a 17-minute lifetime at H = 50 m, which was why plumes stayed bounded and boundary inflow never got in).
- **Static data:** `tools/fetch_static.py <config>` writes ESA WorldCover 2021 (overview level 2, mode-resampled to 0.001°) and WorldPop 2020 1 km NPL+IND density to `data/landcover/` and `data/population/`. `[grid] population` is aligned by averaging and stored as a static field.
- **`[Forest-Population]`:** toggle_forest, toggle_population, box_population_impact, concentration_threshold_ug_m3, min_population_density, zone_size_km. The viewer's third pane shows forest fraction, population contours, red zone boxes where populated cells exceed the threshold, and the exposed-people count. Source markers are filled while a source is above 5% of its peak.
- **Week config:** buffer 25 km (99×116 grid); K = 300; 2 kilns (Bhimdatta, Belauri), 5 synthetic burn sites in Pilibhit/Kheri with ignite-and-decay pulses on 28–31 Dec, 2 and 3 Jan. Run: about 22 s, residual 0.2 µg.
- **Burn smoke in the district** (difference from a run without burns): at most about 16 µg/m³, on the morning of 30 Dec; district mean ≤ 1.6 µg/m³. The southerly flow is only about 1 m/s for 6–8 h a day and reverses at night.

## Kathmandu week with terrain-steered wind (2026-12-02)

- **Terrain steering:** `src/airquality/layer2d/terrain_wind.py` (`TerrainAdjuster`), switched on with `[forcing.terrain] enabled`.
  - Lid = ERA5 orography (z/g) + clipped blh; D = max(lid − DEM, min_depth_m). D at faces is the minimum of the two neighbours.
  - It solves the D-weighted Poisson problem div(D grad phi) = div(D u0), with phi = 0 at the boundary, so u = u0 − grad phi and div(D u) = 0 (checked: 1e-13).
  - Transport wind = u · min(1, D/H).
  - Applied once per hourly knot inside `MeteoForcing._knot`, which now stores face-normal winds already rotated onto the grid.
- **Data:** `cds_pull --all` now also pulls `z`. `fetch_static --dem SRC` clips a local DEM to `data/dem/<label>_dem.tif`.
- **Config:** `data/config/kathmandu_week_2020.toml`. Kathmandu district from `npl_adm2.geojson`, 12 km buffer, 500 m grid (124×100), EPSG:32645, output every 1500 s (405 frames). Synthetic sources: Bhaktapur and Lalitpur kilns, two traffic points.
  - Run: about 2 min 15 s, 10,920 substeps, dt 16–115 s, residual 0.3 µg. MP4 export: about 2 min.
  - ERA5 orography over the valley is 1530–1680 m (real floor about 1300 m). At night the lid sits below the rim: 43% of cells are blocked and district wind is about 0.1 m/s, so smoke pools. By day about 5% are blocked.
- **Population overestimated:** WorldPop again gives far more people than the census; the night-time exposure count shows 4.9 M in Kathmandu district.
- **Realistic Kathmandu sources (2026-12-02):**
  - New: an area source with `distribution = "population"` (+ `min_population_density`, `units = "ug/s"` total) spreads the rate over cells in proportion to population density (`run.population_weights`, `Source.weights`).
  - Kathmandu now has: traffic_valley, mean 5e7 µg/s over 1250 cells ≥ 3000/km² (busiest cell about 2e5 µg/s); kiln_bhaktapur 8e6; kiln_lalitpur 5e6.
  - Result: urban evening mean about 60–70 µg/m³ (hotspots 150–180), midday about 25–30.

## Manual config and agent onboarding guide (2026-12-02)

- **User:** _pending — name not yet given in this session_
- **Agent:** Claude Code (claude-opus-5-5)
- **Request:** Write an exhaustive beginner's `manual.toml` covering every config key (what it is, its effect, example inputs), and an onboarding guide for other agents: architecture, dependencies, mandatory PROGRESS.md logging with the user's name, and CDS key setup. Every new agent session must read it first.
- **Changes:**
  - `data/config/manual.toml`: every key in `config.SCHEMA`/`SOURCE` (run, region, grid, forcing + variables/terrain/mixing_depth/precipitation/K/csv, concentration, boundary ×4, removal, sources ×3 kinds, viewer, Forest-Population, report), each with What/Effect/Accepts/Examples. Mutually exclusive alternatives are commented out. It is a valid Kanchanpur week config.
  - `Set_Claude/sync_agent.md`: mandatory session protocol and PROGRESS entry template; model summary; repository layout; data flow and objects; config rules (adding a key = schema + validation + consumer + manual + PROGRESS); commands; dependencies; data sources and CDS/ADS credentials; owner's conventions; assumptions; history pointers.
  - `CLAUDE.md`, `AGENTS.md` (root): pointers that make agents read `Set_Claude/sync_agent.md` at session start (Claude Code loads `CLAUDE.md` automatically).
- **Commands and results:**
  - `uv run python -m airquality.layer2d.config data/config/manual.toml` → valid: manual_example 2019-12-28 → 2020-01-04, 3 sources.
- **Decisions / assumptions:** documented the code as it is now, including features added since phase 4 (blh entrainment and residual reservoir, terrain steering, forest v_d blend, population-weighted area sources, viewer arrow settings, `[Forest-Population]`). `report.evaluation_windows` is accepted but unused; documented as reserved.
- **Open issues / next step:** the earlier PROGRESS sections still describe the deleted test suite and synthetic data; they are historical and left unchanged (append-only rule).
- **Census scaling (2026-12-02):** `data/census/nepal_census2021_districts.csv` holds the 77 district populations from the 2021 census (taken from Wikipedia's CBS-cited tables). Six provinces match the published totals exactly; Lumbini is 10,287 short. A `boundary_name` column maps names to the `npl_adm2` spellings.
  - `fetch_static --census CSV` computes a factor for each district (census / full-district WorldPop) and applies it to the pixels whose centres fall in that district. Duplicate names (Bara, Saptari ×2) are skipped, and India is not scaled.
  - Kathmandu district: 2.08 M in the model (census 2.04 M).
  - Kanchanpur: 797 k in the model (census 514 k). The OSM outline includes a 106 km² edge strip (about 320 k people) that geoBoundaries calls India, so it stays unscaled. Open question: switch the region to the `npl_adm2` outline?

## Presentation restructure with native equations (2026-12-02)

- **User:** Nhooja Roy
- **Agent:** Claude Code (claude-opus-5-5)
- **Request:** Restructure `Presentation_AQI.pptx`: CMU Bright text, native (editable) PowerPoint equations, black text, black/red thin line figures with cross-hatching; sections I problem + PDE + assumptions critique, II discretization, III mechanics (paper style: Setting "Let …", proposition, derivation), IV core derivation (why average over layer and cell), V modifications and conclusions, VI "What I have learned" (header only).
- **Changes:**
  - `Presentation_AQI.pptx`: rebuilt from scratch, 41 slides (title, outline, 6 dividers, 33 content slides). Equations are OMML (`a14:m` inside `mc:AlternateContent`) converted from LaTeX by pandoc, Cambria Math; text is CMU Bright via the theme fonts. 33 sidebar figures (matplotlib, SVG with PNG fallback). Assumption-bias tables in booktabs style. The previous deck (old 28 slides incl. parameter/object tables) was not kept in the repo; a copy was left in the session scratchpad only.
  - `Set_Claude/deck/`: `content.py` (all slide text and LaTeX), `build.py` (python-pptx layout, OMML injection, SVG embedding, tables), `omml.py` (LaTeX → OMML via pandoc), `figs.py` (figures). Rebuild: `cd Set_Claude/deck && uv run --with matplotlib --with numpy python figs.py fig && uv run --with python-pptx --with pillow --with lxml python build.py ../../Presentation_AQI.pptx` (needs pandoc).
- **Commands and results:**
  - pptx skill `validate.py` → all validations passed.
  - PowerPoint (AppleScript) PDF export from `~/Library/Containers/com.microsoft.Powerpoint/Data/Documents/aqi_qa/` → all 41 slides rendered and inspected; equations render natively; overlaps and clipped labels fixed.
- **Decisions / assumptions:** Section V conclusions quote earlier run results from this log (Kanchanpur burn smoke ≤ 16 µg/m³; Kathmandu evening 60–70 µg/m³; inflow ≈ 20–40 : 1) and label them as placeholder-input scenarios. Equation font is Cambria Math (PowerPoint's native math font); `\text{}` runs use CMU Bright. Parameter-table and code-object slides from the old deck were dropped as outside the requested structure.
- **Open issues / next step:** User fills section VI. The removed parameter/object tables could return as an appendix if wanted. `~$Presentation_AQI.pptx` in the root is a stale PowerPoint lock file (13:20).
- **Later in the same session (2026-12-03):** `.gitignore` now ignores `.cdsapirc` (the real key, anywhere) instead of the whole `cds_key/` folder; added tracked template `cds_key/.cdsapirc.example` (placeholder key + setup steps); `sync_agent.md` updated to match. Verified with `git check-ignore`: `cds_key/.cdsapirc` ignored, template not ignored. Also published a private explainer page of one solver step on a 2×2 grid (matrix/column-vector form): https://claude.ai/artifact/2cTHw6VZDsDDdLur247yoC
- **Git (2026-12-03):** at the user's request, committed the whole project (1896 files, about 390 MB; `.venv`, `.cdsapirc`, `.DS_Store` and `~$*` Office lock files ignored) as `d43ea6c` and pushed to `origin/main` = https://github.com/NhoojaRoy/AirQuality-Forward-Simulation.git. GitHub warned that `DEM_Nepal/srtm_cgiar_nepal_boundary.img` (92.8 MB) exceeds its 50 MB recommendation (Git LFS suggested); the push succeeded. `CLAUDE.md` was no longer in the folder at commit time, so it is not in the repo (`AGENTS.md` is). These two doc edits (sync_agent.md Git line, this note) are uncommitted.
