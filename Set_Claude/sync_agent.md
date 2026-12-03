# sync_agent.md — onboarding guide for coding agents

You are a coding agent (Claude or any other assistant) working in the **AirQuality** repository: a 2-D PM₂.₅ transport simulator for districts of Nepal (Kanchanpur, Kathmandu), driven by ERA5 reanalysis.

**Read this whole file before you do anything else in a session.** It is the single source of truth for:
- how the code is organised;
- how to run it;
- the owner's conventions;
- the logging rules you must follow.

---

## 0. Mandatory session protocol (strict)

### At the start of every session

1. Read this file completely.
2. Read the most recent sections of `Set_Claude/PROGRESS.md`. They are the project log, newest at the bottom. Read at least the last three `##` entries.
3. **Ask the user for their name** before making any change, unless they have already given it in this session. Record it exactly as given. Do not guess it from git config, file metadata or e-mail addresses.
4. If the task needs ERA5/Copernicus data, check credentials as described in §7.
   - If none are configured, **ask the user to create a CDS account and API key**, with the steps from §7, before attempting a download.
5. Run `git status --short` and note any uncommitted changes. They may belong to the user or to another agent. **Never revert, overwrite or delete work you did not create.**

### At the end of every session that changed anything

Code, configs, data, outputs or docs all count. **Append** one entry to `Set_Claude/PROGRESS.md` using exactly this template:

```markdown
## <short title> (<YYYY-MM-DD>)

- **User:** <name the user gave>
- **Agent:** <tool and model, e.g. "Claude Code (claude-opus-5-5)">
- **Request:** <one or two sentences: what the user asked for>
- **Changes:**
  - `<path>`: <what changed and why>
- **Commands and results:**
  - `<command>` → <key result: status, residual, runtime, errors>
- **Decisions / assumptions:** <anything the user decided, or that you assumed>
- **Open issues / next step:** <what is unfinished or should come next>
```

Rules for the log:
- Append only. Never edit or delete earlier entries, including other users' or agents' entries.
- One entry per session per user.
- Report results faithfully: failing runs, skipped checks and unverified claims must be stated as such.
- If the session only answered questions and changed nothing, no entry is needed.

---

## 1. What the model does (one paragraph)

The model predicts one field: the PM₂.₅ concentration **C** (µg/m³), averaged over each square grid cell and over a well-mixed layer from the ground to height H, every saved time step.

It solves a finite-volume, layer-averaged advection–diffusion–reaction equation:
- **Advection:** first-order upwind, driven by ERA5 100 m wind interpolated to cell faces and rotated to the UTM grid.
- **Diffusion:** harmonic-mean eddy diffusivity K.
- **Closure:** a "top exchange" that keeps the layer volume constant when the winds diverge.
- **Entrainment:** with time-varying ERA5 `blh` as H, plus a residual-layer reservoir.
- **Sources:** point, area and boundary, on schedules.
- **Removal:** exact-exponential dry deposition (v_d/H, optionally blended by forest fraction) and optional wet scavenging.

Time stepping is explicit (forward Euler) with an adaptive step chosen to guarantee positive concentrations. Mass is conserved exactly, and the code reports a budget residual every step, typically below 1 µg.

The full derivation, with theorems and every symbol defined, is in `Presentation_AQI.pptx` at the project root.

---

## 2. Repository layout

```
AirQuality/
├── CLAUDE.md / AGENTS.md        pointers telling agents to read this file first
├── pyproject.toml, uv.lock      dependencies (managed with uv); Python 3.15 (.python-version)
├── Presentation_AQI.pptx        mathematical derivation deck (the only deck; keep it that way)
├── cds_key/.cdsapirc            CDS credentials — GITIGNORED, never print, copy or commit
├── cds_key/.cdsapirc.example    tracked template (placeholder key) users copy to .cdsapirc
├── DEM_Nepal/                   SRTM DEM for Nepal (.img); zeros outside Nepal
├── data/
│   ├── config/                  run TOMLs; manual.toml = exhaustive commented reference (start here)
│   ├── boundaries/              kanchanpur_osm.geojson, npl_adm2.geojson (75 districts)
│   ├── era5/                    NetCDF forcing written by tools/cds_pull.py
│   ├── landcover/, population/  ESA WorldCover / WorldPop rasters written by tools/fetch_static.py
│   └── dem/                     clipped DEMs (fetch_static --dem)
├── src/airquality/layer2d/      MAIN code: core computation + orchestration
│   ├── config.py                strict TOML schema (SCHEMA, SOURCE), load_config, validate_config, CLI
│   ├── set_grid_param.py        region → grid; align DEM/forest/population; open ERA5; remap; build forcing
│   ├── terrain_wind.py          TerrainAdjuster: mass-conserving terrain steering of the wind (Poisson solve)
│   ├── engine.py                CORE PHYSICS: tendencies, fluxes, vertical exchange, entrain, choose_dt, step, deposit
│   ├── run.py                   initialize, preflight, integrate (time loop), run, CLI
│   ├── output.py                Zarr run store, manifest, diagnostics.jsonl; RunWriter / RunReader
│   ├── report.py                diagnostics_summary.txt, metrics.json, 5-panel histogram strips
│   ├── viewer.py                3-pane Matplotlib playback (PM, wind, forest/population/exposure) + MP4 export
│   └── evaluate.py              frozen-protocol scoring vs station observations, baselines, sensitivity sweeps
├── tools/                       HELPERS (no model physics)
│   ├── cds_pull.py              download ERA5 for a run config (credentials from cds_key/ or ~/.cdsapirc or env)
│   ├── fetch_static.py          download/clip WorldCover + WorldPop (no key), optionally clip a DEM
│   └── layer2d/
│       ├── grid.py              immutable Grid geometry (cells, faces, masks, lon/lat)
│       ├── boundary.py          boundary rules, face masks, face depths, apply_face_rules
│       ├── sources.py           Source/Sources, schedules (number | expression | table)
│       ├── expressions.py       safe AST → SymPy expression parser for source rates
│       ├── forcing.py           ForcingFrame, MeteoForcing (remap + time interp), KProvider, wet_law, ModelForcing
│       ├── meteo.py             NetCDF/CSV readers, dataset checks, de-accumulation
│       ├── remap.py             bilinear weights, east/north basis, FaceRemap
│       ├── cache.py             disk cache for DEM/remap/land cover
│       └── style.py             loads the project plot style from Set_Claude/plotting.py
├── outputs/
│   ├── runs/<label>/            data.zarr, manifest.json, diagnostics.jsonl (+ optional MP4)
│   ├── reports/<label>/         preflight.txt, diagnostics_summary.txt, metrics.json
│   ├── images/<YYYY-MM-DD>/     histogram strips, evaluation plots
│   └── cache/                   reusable setup caches (safe to delete)
├── notebooks/dem_eda.ipynb      exploratory DEM notebook
└── Set_Claude/                  agent reference material (this folder)
    ├── sync_agent.md            THIS FILE
    ├── PROGRESS.md              project log — append an entry every session (§0)
    ├── CLAUDE_2D_PM_IMPLEMENTATION.md   the original technical brief (phases 1–4)
    ├── plotting.py, airquality.mplstyle, fonts/   project plot style (CMU Bright, grid α 0.3)
```

---

## 3. Architecture and data flow

### Pipeline

```
TOML ──config.load_config──► cfg (validated dict, paths resolved)
                               │
         run.initialize(cfg)   ▼
  set_grid_param.load_region ─► Region (district polygon, UTM)
  set_grid_param.build_grid  ─► Grid  (+ DEM, forest, population, ROI, solid)
  set_grid_param.open_meteorology ─► MetData (ERA5, normalized axes, units checked)
  set_grid_param.build_remap ─► FaceRemap (bilinear weights + rotation basis; cached)
  set_grid_param.prepare_forcing ─► ModelForcing(MeteoForcing[, TerrainAdjuster], KProvider, C_aloft, v_d, wet law, H limits)
  boundary.compile_boundaries ─► Boundaries;  sources.compile_sources ─► Sources
                               │  = Setup
         run.preflight(setup)  ▼  coverage, worst-case Δt at every forcing hour, memory
                               │
         run.integrate ── for each step ──────────────────────────────────────────────┐
             forcing.frame_at(t) ─► ForcingFrame(u, v on faces, K, C_aloft, H, v_d, k_wet, T, P)
             engine.tendencies   ─► Tendency (face volume rates, adv/dif fluxes, top exchange, rates)
             engine.choose_dt    ─► Δt (strict | adaptive, capped at outputs/breaks)
             engine.step         ─► C(n+1), budget
             engine.entrain      ─► H change: residual-layer reservoir / aloft air
             every output time: output.RunWriter.write_frame (snapshot + diagnostics)
                               ▼                                                       │
  outputs/runs/<label>/ ──► report.build_report, viewer.Viewer, evaluate.evaluate ◄─────┘
```

### Key objects

| Object | Holds | Passed to |
|---|---|---|
| `cfg` | every validated setting | everything |
| `Grid` (frozen) | geometry, static fields | everything |
| `ForcingFrame` | the forcing at one instant | engine |
| `Tendency` | all right-hand-side terms at Cⁿ | `choose_dt`, `step` |
| `Setup` | the whole run bundle | `preflight`, `run`, `evaluate` |
| `RunReader` | a run on disk | report, viewer, evaluate |

### Budget keys

These are reported per step and per frame, in µg:
- `boundary_advection`, `boundary_diffusion`, `top_exchange`, `entrainment`
- `emissions`, `boundary_injection`
- `dry_deposition`, `wet_deposition`
- `clipped`, `residual`
- plus `residual_layer_final`

A healthy run has `|residual|` ≪ total mass.

---

## 4. Configuration

- **`data/config/manual.toml` is the exhaustive, commented reference.** Every key has a What / Effect / Accepts / Examples note, and the file is itself a valid run config. Start new configs by copying it.
- **Working examples:**
  - `kanchanpur_week_2020.toml`: blh mixing depth, forest deposition, kilns, crop-burning pulses;
  - `kathmandu_week_2020.toml`: 500 m grid, terrain steering, population-weighted traffic;
  - `kanchanpur_era5.toml`: a 1-day template.
- **The schema is strict:** unknown keys are errors.

**To add a new config key you must update, in the same change:**
1. `SCHEMA` (or `SOURCE`) in `config.py`;
2. any cross-checks in `validate_config`;
3. the code that consumes it;
4. `data/config/manual.toml`, with a What / Effect / Accepts / Examples entry;
5. a `PROGRESS.md` entry.

**Evaluation protocol:** `evaluate.py` reads a separate `[evaluation]` TOML (schema `PROTOCOL` in `evaluate.py`). The user's pass rule is `beat_baselines`:
- held-out hourly MAE below both the persistence and the background baseline, **and**
- median daily-peak timing error ≤ 3 h.

Once scored, the protocol is locked (`outputs/reports/<label>/evaluation_protocol.lock`). **Never** change thresholds or splits under an existing label, and never tune on held-out days.

---

## 5. Commands

All commands are run from the project root with **uv**. Never use the system Python.

```bash
uv sync                                                               # install / update the environment
uv run python -m tools.cds_pull data/config/<run>.toml [--all]        # ERA5 for the run's area/period (--all adds blh, z, u10, ...)
uv run python -m tools.fetch_static data/config/<run>.toml [--dem DEM_Nepal/srtm_cgiar_nepal_boundary.img]
uv run python -m airquality.layer2d.config data/config/<run>.toml     # validate only
uv run python -m airquality.layer2d.run data/config/<run>.toml [--no-report]
uv run python -m airquality.layer2d.viewer outputs/runs/<label> [--export out.mp4] [--fps 12]
uv run python -m airquality.layer2d.report outputs/runs/<label>
uv run python -m airquality.layer2d.evaluate <protocol>.toml
```

**When to re-download:**
- Rerun `cds_pull` only if the run's dates, region, buffer or ERA5 variables change.
- Emissions, boundaries, K, H and removal never need new forcing.
- Preflight says "forcing covers … but the run needs …" when a download is needed.

**Verification (there is no test suite).** The user had the old tests and synthetic fixtures deleted. To verify a change:
1. Run a real config, e.g. `kanchanpur_week_2020.toml`, which takes about 20–30 s.
2. Check that `outputs/runs/<label>/manifest.json` has `"status": "completed"` and that `totals_ug.residual` is tiny relative to `mass_initial`.
3. Spot-check the viewer.

Do not add a test suite unless the user asks for one.

---

## 6. Dependencies and environment

- **Python 3.15**, managed by uv. Main packages:
  - numpy, scipy, pandas, xarray, netcdf4, zarr
  - geopandas, rasterio, pyproj (via geopandas)
  - matplotlib, sympy, cdsapi, ipykernel
- **System:** `ffmpeg` is needed for MP4 export only (installed via Homebrew on the owner's Mac). LibreOffice is **not** installed; don't install it without asking, because disk space is limited.
- **Disk space is limited** (around 30 GB free when last checked).
  - Download only what a run needs: `cds_pull` already trims to the run's area and period.
  - Ask before large downloads, or before writing many MP4s.
- **Git:** remote `origin` = https://github.com/NhoojaRoy/AirQuality-Forward-Simulation.git (branch `main`, first commit 2026-12-03). Do not commit, push or create branches unless the user asks. `.gitignore` ignores every `.cdsapirc` (the real key); `cds_key/.cdsapirc.example` is tracked as a template.

---

## 7. Data sources and credentials

| Data | Source | Credentials |
|---|---|---|
| Wind, temperature, rain, blh, orography | ERA5 single levels, Copernicus Climate Data Store (CDS) | **CDS API key required** |
| Land cover | ESA WorldCover 2021 (public S3) | none |
| Population | WorldPop 2020, 1 km (public) | none |
| Elevation | `DEM_Nepal/` (local SRTM) | none |
| District outlines | OSM export, geoBoundaries ADM2 (local files) | none |

### CDS API key

If `cds_key/.cdsapirc` does not exist, and neither `CDSAPI_URL`/`CDSAPI_KEY` nor `~/.cdsapirc` is set, **stop and ask the user** to set up a key:

1. Create a free account at https://cds.climate.copernicus.eu and log in.
2. Accept the licence for "ERA5 hourly data on single levels from 1940 to present". The dataset page has a Licence / Terms section; downloads fail until it's accepted.
3. Copy the personal access token from the CDS profile page.
4. Copy `cds_key/.cdsapirc.example` to `cds_key/.cdsapirc` and set permissions 600. Use the real key without angle brackets:

   ```
   url: https://cds.climate.copernicus.eu/api
   key: <your-key>
   ```

The key lookup order in `tools/cds_pull.py` is:
1. the `CDSAPI_URL`/`CDSAPI_KEY` environment variables;
2. `cds_key/.cdsapirc`;
3. `~/.cdsapirc`.

**Never:**
- print, echo, log or copy the key into code, configs, PROGRESS.md, memory or any outgoing request;
- commit `cds_key/.cdsapirc` (only the `.example` template is tracked).

If a key appears in chat, suggest that the user regenerates it.

Atmospheric-composition data (CAMS PM₂.₅ for inflow and background, and the GFAS fire emissions) comes from the **Atmosphere Data Store (ADS)**, which needs a **separate** ADS key. Ask the user before setting one up.

---

## 8. The owner's conventions (follow them)

1. **Clean, minimal code:**
   - no comments or docstrings in code;
   - no redundant checks or print statements;
   - as concise as idiomatic Python allows.

   Config TOMLs and documentation *are* commented.
2. **Where code goes:**
   - model computation in `src/airquality/layer2d/` (e.g. `engine.py`);
   - helpers (I/O, geometry, downloads, parsing) in `tools/`;
   - agent-made reference material and helper scripts in `Set_Claude/`.
3. **Plot style for every figure:**
   - load it with `tools.layer2d.style.apply_style()` in package code, or `sys.path.append("../Set_Claude"); import plotting` in notebooks;
   - grid at α = 0.3, CMU Bright font, default line colours deep blue → maroon → yellow ochre;
   - don't hard-code colours that override the cycle; use `"C0"`, `"C1"`, `"C2"`;
   - CMU Bright lacks the glyphs ², ³ and −, so write units as mathtext: `µg/m$^3$`.
4. **Outputs:**
   - reports go to `outputs/reports/`;
   - images go to `outputs/images/<simulation_date>/`;
   - run data goes to `outputs/runs/<label>/`.
5. **Only one slide deck:** `Presentation_AQI.pptx` at the root. Notation there: matrices bold, vectors with an arrow, scalars plain; every symbol introduced with "Let … be …"; theorems stated before use.
6. **Be honest about data:**
   - initial, aloft and boundary concentrations and most source rates in the configs are **placeholders or estimates** (marked in comments);
   - say so whenever you present results;
   - real-world accuracy is **unverified** until station observations are scored under a frozen protocol.
7. **Ask before destructive or outward-facing actions:** deleting data, overwriting runs the user may want, large downloads, git operations.

---

## 9. Model assumptions and known limitations

| ID | Assumption | Effect |
|---|---|---|
| A1 | single well-mixed layer | no vertical structure |
| A2 | H is fixed, or follows ERA5 blh clipped to [min_m, max_m] | — |
| A3 | ERA5 100 m wind at about 28 km resolution stands in for the layer-mean wind | valley flows are unresolved unless `[forcing.terrain]` is on |
| A4 | prescribed `aloft` concentration | — |
| A5 | passive primary PM₂.₅ | no secondary aerosol, so a likely underestimate |
| A6 | linear removal with prescribed v_d and wet law | — |
| A7 | prescribed boundary inflow | **dominates the budget** in most runs |
| A8 | first-order upwind | numerical diffusion ≈ \|u\|h(1−ν)/2, hundreds of m²/s at 1 km, so it outweighs a small K |
| A9 | sources mix instantly over a whole cell | — |
| A10 | flat UTM geometry | negligible error |

**Known data issues:**
- WorldPop overestimates Nepal's population compared with the census.
- ERA5 orography over the Kathmandu valley sits about 250 m above the real valley floor.
- The SRTM extract is zero outside Nepal, so the Indian side of the buffer has no DEM.

---

## 10. Where to look for history

`Set_Claude/PROGRESS.md` holds, in order:
- phases 1–4, built against `Set_Claude/CLAUDE_2D_PM_IMPLEMENTATION.md`;
- the restructure for real data;
- the week runs;
- blh entrainment and forest/population;
- Kathmandu terrain steering;
- every later session.

Read the latest entries to learn the current state and the agreed next step.
