# NEMOS_CFD — Architecture & Context

> **Internal design reference for contributors.** Describes how the `Simulation`
> and `Manager` modules automate real-scale OpenFOAM CFD simulations. Reflects the
> code as of the turbulence-model update (December 2026); paths and class names
> are current.
>
> If you only want to *use* NEMOS, start with the [README](README.md) and
> [docs/workflow.md](docs/workflow.md) instead — this document assumes you are
> changing the library.

---

## 1. TL;DR (read this first)

NEMOS automates the full CFD pipeline for indoor-thermal-comfort rooms:
**Python geometry definition → SALOME meshing → OpenFOAM case setup → solver run.**

There are **two layers**, and this is the single most important thing to understand:

| Layer | Files | Runs where | Job |
|---|---|---|---|
| **Host / driver** | `src/Simulation.py`, `src/Manager.py`, `src/turbulence_models/`, `src/mesh_presets.py` | normal CPython (Windows) | *Records* the user's geometry calls into a text "machine script", generates the OpenFOAM case files (model-dependent ones from a turbulence model profile), and orchestrates SALOME + WSL subprocesses. |
| **SALOME engine** | `src/GeoMesh.py` (installed into SALOME's `site-packages`) | SALOME's embedded Python | *Actually builds* the geometry and mesh using SALOME's `GEOM`/`SMESH` APIs. |

The host-side classes `Room`, `Person_seated`, `Dip_type_01`, `Mesh`, etc. in
`Simulation.py`/`Manager.py` are **thin recording proxies** — they don't build any
geometry. They just capture the call (class, args, kwargs) and emit a line of Python
that will later be executed *inside SALOME*, where the same-named classes in `GeoMesh.py`
do the real work.

Two entry scripts styles:
- **`user_script_*.py`** → one simulation. Uses `Simulation.py`.
- **`manager_script_*.py`** → a parameter *sweep* (N simulations). Uses `Manager.py`.

The pipeline is now **idempotent/resumable**: re-running skips already-completed stages
(detected by on-disk artifacts) and the solver continues from its last written timestep.

---

## 2. The end-to-end workflow (`Simulation.run`)

`run(simulation)` in `Simulation.py` executes these stages in order. Each stage is
**gated on an artifact** so a re-run resumes instead of overwriting:

1. **`setup_workflow`** — builds an `OpenFOAMCase`, reads config, refuses to continue if `0/`
   was written for another turbulence model (`check_turbulence_model`, before anything is
   rewritten), writes `machine_script.py` into the case folder, generates the OpenFOAM base
   dictionaries (`constant/`, `system/`) from the selected turbulence model profile (§3.7);
   `run` then saves `.nemos_state.json` (for resume-by-folder).
2. **Mesh geometry** — skip if `Mesh_1.unv` exists; else run SALOME in batch
   (`SalomeMesher.executar_batch`) on the machine script, **or** copy an imported mesh
   (`_ensure_imported_mesh`) if `Import_mesh` was used.
3. **Mesh conversion** — skip if `constant/polyMesh/boundary` exists; else
   `OpenFOAMRunner.preparar_malha` runs WSL: `ideasUnvToFoam Mesh_1.unv` + `checkMesh`.
4. **Boundary + fields** — skip if `0/T` and `0/U` exist; else `BoundaryManager.editar_boundary`
   (rewrites patch `type`s in the `boundary` file) then `generate_all_fields` (writes all
   `0/` field files with per-patch BCs). These two must stay paired — `editar_boundary` sets
   `turbulence_model`/`fields_config` that `generate_all_fields` consumes.
5. **Solver** — `OpenFOAMRunner.rodar_simulacao` runs WSL: `decomposePar` (guarded — skipped
   if `processor*/` already holds `cores` subdomains; if it holds a different count, the latest
   time is reconstructed and re-decomposed with `-latestTime`) then
   `mpirun -np <cores> buoyantSimpleFoam -parallel` (or serial). If the parallel solver exits 0,
   the same script runs `reconstructPar -latestTime` (output in `log.reconstructPar`); a failed
   reconstruction makes the script exit non-zero.
   `controlDict` uses `startFrom latestTime`, so the solver natively continues from the last
   written time directory. Live residuals are parsed/plotted.
6. On solver success, a `.nemos_done` marker is written in the case folder.

---

## 3. `Simulation.py` — the host driver

### 3.1 Two ways a `Simulation` gets its data
- **Recording mode** (`user_script_path is None`) — the common path used by `user_script_*.py`
  and by Manager's generated per-SIM scripts. You construct `nemos.Simulation(case_path=..., **cfg)`
  and then instantiate geometry objects; each records itself live (see §3.4).
- **Reading mode** (`user_script_path` given) — legacy. `read_user_script()` parses the script
  *text*: it extracts a `simulation_config` dict literal (if present) and sanitizes each
  `x = nemos.Class(...)` line via regex/AST to rebuild object metadata + the machine script.

### 3.2 Configuration model
`simulation_config` is a nested dict with five sections, seeded from
`DEFAULT_SIMULATION_CONFIG` and overridden by kwargs (`_apply_simulation_kwargs`) or the
user script's `simulation_config` literal:
- `controlDict`: `startTime`, `endTime`, `deltaT`/`delta`, `writeInterval`
- `decomposeParDict`: `parallel` ("Y"/"N"), `cores` (even int ≥ 2, default 4; validated by
  `_resolve_cores` at construction when parallel)
- `turbulenceProperties`: `model` (`"kOmegaSST"` default, or `"kEpsilon"`; validated and
  canonicalised by `turbulence_models.resolve_model_name` at construction)
- `fields`: `U/T/p/k/epsilon/omega` → `internalField` (and `U.value`). The k/epsilon/omega
  defaults are **not** in `DEFAULT_SIMULATION_CONFIG`: `_normalize_simulation_config` fills
  them from the selected model's `default_fields`, and warns (once) when the user set a field
  the model does not solve (e.g. `epsilon_internalField` under kOmegaSST)
- `monitoring`: `plot_residuals` (bool)

**Friendly kwarg aliases** accepted by the `Simulation(...)` constructor:
`startTime, endTime, delta/deltaT, writeInterval, parallel, cores, turbulenceModel,
plot_residuals`, and `T_internalField/T_Field` (→ `fields.T.internalField`), same for
`p_/k_/epsilon_/omega_/U_`.

### 3.3 Per-object metadata (drives boundary conditions)
When a geometry object is recorded, **inline simulation keys** are stripped from the geometry
call and stored separately, so they can be applied as OpenFOAM BCs later. Three dicts, all keyed
by the object's `name=`:
- `object_classes`: name → class name (e.g. `"Person_1" → "Person_seated"`)
- `object_types`: name → semantic type (`room`/`person`/`dip`/`table`)
- `object_simulation`: name → inline BC values (`T_Face`, `T_Flow`, `V_Flow`, …)

`SIMULATION_INLINE_KEYS` lists which kwargs are treated as BC data (T_face/T_Face, T_Flow,
V_Flow, metabolic_heat_W, emissivity, …). Everything else stays a geometry arg.
**Every geometry object must be given `name=`** (enforced in `_register_object`).

### 3.4 The recording mechanism (how the machine script is built)
- Module global `_ACTIVE_SIMULATION` points at the most recently constructed `Simulation`.
- Geometry classes (`Room`, `Person_seated`, `Person_standing`, `Dip_type_00..03`,
  `Table_retangular`, `Table_circular`, `Mesh`, `Salome_Env`) subclass `_RecordedObject`.
- `_RecordedObject.__init__` calls `_register_object`, which reserves a variable name, stores
  the metadata above, and appends a line like `a = nemos.Room(dx=3.0, ...)` to `_machine_lines`.
- `_RecordedObject.__getattr__` returns a recorder, so method calls like `a.add([b,c])`,
  `a.insert_ceiling_opening(...)`, `mesh.create_mesh(export=True)` also become recorded lines.
- The recorded script's **first line is `import GeoMesh as nemos`** — i.e. the machine script
  is meant to run against the SALOME-side engine, not this host module.
- `mesh.create_mesh(export=True)` auto-injects the export path `<case>/Mesh_1.unv`.
- Recording `Mesh(...)` checks its preset (2nd positional argument or `preset=`):
  `mesh_presets.check_mesh_call` reads `MESH_PRESETS` from `src/GeoMesh.py` with
  `ast.literal_eval` (GeoMesh cannot be imported outside SALOME), raises `ValueError`
  on an unknown name before SALOME starts, and prints the preset summary. Manager does
  the same at record time for every element of a preset sweep list. The recorded line
  is unchanged; SALOME resolves the name again in `GeoMesh.Mesh`.

### 3.5 Execution engine classes
- **`OpenFOAMCase`** — directory structure (`constant/`, `constant/polyMesh/`, `0/`, `system/`)
  and `gerar_arquivos_base` which writes all base dicts. `g`, `thermophysicalProperties`,
  `turbulenceProperties`, `controlDict`, `fvOptions`, `fvSchemes` and `fvSolution` come from the
  turbulence model profile (§3.7), with run control from the `controlDict` cfg;
  `decomposeParDict` (`_DECOMPOSE_PAR_DICT`) is model-independent and dropped for serial runs.
  Also holds the **resume detectors**: `mesh_geometry_ready()`, `mesh_converted()`,
  `fields_ready()`, `decomposed()`, `done_marker()`/`is_complete()`, and
  `check_turbulence_model(model)`, which raises when `0/` lacks the model's
  `dissipation_field` (it was written for the other model).
- **`SalomeMesher`** — runs `"<salome_exe>" -t "<machine_script>"` via `shell=True` (batch mode)
  to produce `Mesh_1.unv`. Default exe: `c:\SALOME-9.15.0\run_salome.bat`.
- **`BoundaryManager`** — after conversion: `editar_boundary` infers each patch's OpenFOAM type
  (`wall`/`inlet`/`outlet`) from its name using `object_types` (patches are named after the
  object's `name=`; `inlet_<dipVar>`, `outlet`, `wall` special-cased), then resolves the
  turbulence model profile and its `fields_config`. `generate_all_fields` writes one `0/` file
  per field (`U alphat epsilon|omega k nut p p_rgh T`): for each patch, `_patch_context`
  resolves the per-object values from `object_simulation` into a `PatchContext` (T_Face for
  person/table/dip walls — dip walls are adiabatic when T_Face is omitted —, T_Flow/V_Flow for
  dip inlets, the room T_Face as outlet backflow temperature), and the profile renders the
  boundary condition (`boundary_condition`, `render_field_file`).
- **`OpenFOAMRunner`** — writes `comandos_1.sh` (mesh prep) and `comandos_2.sh` (solver) and runs
  them through `wsl bash`. Reads `parallel`, `cores` and `plot_residuals` from config. Decomposition is
  bash-guarded by counting `processor*/` dirs (`_bash_decompose_block`), and parallel runs end
  with `reconstructPar -latestTime` (`_bash_reconstruct_block`). Has `wait_*`, `is_*_running`, `kill_*`
  helpers for the background processes.
- **`ResidualPlotter`** — parses solver stdout (`Time = …`, `Solving for X, Initial residual = …`),
  live-plots residuals (log Y) via matplotlib, and saves `residuals.png` + `log.simulation`.
  Because it drains stdout line-by-line, enabling `plot_residuals` makes the solver run
  **synchronous**.

### 3.6 Resume support (added in the idempotency update)
- **`run(simulation)`** is idempotent (see §2); writes `.nemos_done` on success.
- **`Simulation.save_state()`** dumps `simulation_config`, `object_simulation`, `object_types`,
  `object_classes` to `<case>/.nemos_state.json` (all JSON-safe).
- **`Simulation.load_state(case_path)`** (classmethod) rebuilds a `Simulation` from that file
  in recording mode with `_loaded=True`. A state without `turbulenceProperties` (saved before
  turbulence models were selectable) is loaded as kEpsilon, not as today's default.
- **`resume(case_path)`** (module function): `load_state` → `run`. Early-returns if `.nemos_done`
  exists. **Limitation:** it cannot rebuild the SALOME geometry (that needs the original object
  calls), so resume-by-folder requires `Mesh_1.unv` to already exist — i.e. the common
  mid-solver interruption. Earlier interruptions: re-run the original geometry script (also
  idempotent now).

### 3.7 Turbulence model profiles (`src/turbulence_models/`)
Everything in a case whose content depends on the turbulence model lives in one module per
model, selected by `turbulenceProperties.model` (`turbulenceModel=` kwarg):

| Module | Model | What it writes |
|---|---|---|
| `k_epsilon.py` | `KEpsilon` — `"kEpsilon"` | the original NEMOS case; its templates were moved verbatim from `Simulation.py`, so its output is byte-identical to earlier versions — **do not reformat those strings**, the indentation inside the triple quotes is part of the files |
| `k_omega_sst.py` | `KOmegaSST` — `"kOmegaSST"`, the default | the reviewed base case (model review F1–F11): SST + real air properties, second-order schemes for U/h (k/ω first order), opening/inlet fixes, `buoyancyTurbSource`, monitors |

`base.py` defines the interface (`TurbulenceModel`): `name`, `dissipation_field`,
`default_fields`, `constant_files()`, `system_files(start, end, deltaT, writeInterval)`,
`fields_config(fields_cfg)`, `boundary_condition(field, ctx)`, `render_field_file(...)`, plus
`PatchContext` and the shared helpers `foam_file()` / `uniform_scalar()`. `__init__.py` holds
the registry: `get_model(name_or_config)` (a missing name selects the default, kOmegaSST)
and `resolve_model_name` (case, `-`, `_` and spaces ignored; unknown names raise
`ValueError`). `Simulation.load_state` maps a `.nemos_state.json` saved before the option
existed (no `turbulenceProperties`) to kEpsilon, so those cases resume as what they are.

The split of responsibilities: `Simulation.py` keeps everything model-independent — folders,
`decomposeParDict`, `caso.foam`, patch classification and the per-object values (resolved into
a `PatchContext` per patch); the profile turns those into dictionary and boundary-condition text.

**Adding a model:** subclass `TurbulenceModel` in a new module, set `dissipation_field` to the
field only that model writes (the case guard relies on it), keep `T` last in `fields_config`
(`fields_ready()` treats `0/T` as "all fields written"), and add an instance to `_MODELS` in
`__init__.py`. Nothing in `Simulation.py` needs to change.

---

## 4. `Manager.py` — parameter sweeps

Manager turns one templated script into **N simulations**, one per index of the sweep lists.

- It has its **own** lightweight `Simulation` class (distinct from `Simulation.py`'s) plus its
  own recording proxies (`Room`, `Person_*`, …). These only capture the sweep *structure*.
- `_load_list_names` parses the manager script text to find top-level list assignments (the
  sweep parameters, e.g. `T_Flow = [291, 293, ...]`).
- `build_machine_script()`:
  - collects the actual list values from the caller's globals (`inspect` on the calling frame),
  - validates **all sweep lists have equal, non-zero length**,
  - for each index `i`, creates `SIM_i/` and writes `scripts/script_i.py` — a self-contained
    script that `import Simulation as nemos`, rebuilds the case with the **i-th value** of each
    sweep list substituted (`_format_value` indexes into the lists), and calls `nemos.run(sim)`.
  - **Shared mesh optimization:** if mesh parameters are *not* swept (`_mesh_uses_sweep` is
    False), only `SIM_0` builds the mesh; `SIM_i>0` imports it via `nemos.Simulation.Import_mesh`.
    If mesh params *are* swept, every SIM builds its own.
- `main(scripts)` runs each `script_i.py` sequentially via `run_script` (a `subprocess.run`),
  logging stdout/stderr to `<case>/logs/script_i.log`, stopping on the first failure.
- **`resume(case_root)`** (added): scans `scripts/script_*.py` in numeric order, skips any
  `SIM_i` that has a `.nemos_done` marker, and re-runs the rest with `run_script`. Because each
  per-SIM script calls the now-idempotent `run`, an interrupted SIM continues from where it left off.

---

## 5. Entry-point scripts & the resume scripts

All runnable scripts live in `examples/`; each inserts `src/` on `sys.path` itself,
so they run from any working directory. `src/` holds only the library: the five modules,
`mesh_presets.py` and the `turbulence_models/` package (§3.7).

- `examples/01_single_run.py` — single run (recording mode): define `Simulation(...)`, build
  Room/People/Dips/Table/Mesh, `mesh.create_mesh(export=True)`, then `nemos.run(sim)`.
- `examples/02_classroom.py` — a larger room; floor openings, `Dip_type_00`, rectangular tables.
- `examples/03_sweep_conditions.py` — sweep varying **boundary conditions only**.
- `examples/04_sweep_mesh.py` — sweep varying **mesh refinement**.
- `examples/05_import_mesh.py` — reuses an existing `Mesh_1.unv` via `Simulation.Import_mesh`.
- `examples/06_analysis.py`, `examples/07_analysis_full.py` — post-processing (see §8).
- `examples/resume_simulation.py` — `nemos.resume(r"...case folder")` for one simulation.
- `examples/resume_sweep.py` — `nemos.resume(r"...case root")` for a sweep.

To force a clean redo, delete the relevant artifacts (`.nemos_done`, and optionally
`Mesh_1.unv` / `0/` / `processor*`).

---

## 6. Generated files inside a case folder

```
<case>/
  constant/            thermophysicalProperties, turbulenceProperties, g, polyMesh/boundary
  system/              controlDict, fvSchemes, fvSolution, fvOptions, (decomposeParDict)
  0/                   U T p p_rgh k nut alphat + epsilon (kEpsilon) or omega (kOmegaSST)
  Mesh_1.unv           SALOME mesh (imported by ideasUnvToFoam)
  processor0..N-1/     decomposition, one per core (parallel runs)
  log.reconstructPar   automatic reconstructPar -latestTime output (parallel runs)
  machine_script.py    the recorded SALOME geometry/mesh script
  comandos_1.sh        WSL mesh-prep script
  comandos_2.sh        WSL solver script
  caso.foam            empty marker file for ParaView / PyVista readers
  log.simulation       solver stdout
  postProcessing/      monitors: yPlus, wallHeatFlux, fieldMinMax, outFlow, probes (kOmegaSST)
  residuals.png        residual convergence plot
  .nemos_state.json    saved config/metadata (enables resume-by-folder)
  .nemos_done          marker: this case finished successfully
```
For a sweep, the root also holds `SIM_0..N/` (each like above), `scripts/script_i.py`, and `logs/`.

---

## 7. Key invariants, defaults & gotchas

- **Two layers**: host proxies record; `GeoMesh.py` inside SALOME builds. Don't
  expect the host `Room`/`Mesh` classes to compute geometry.
- Every geometry object **requires `name=`**; patch names in OpenFOAM derive from it.
- Sweep lists must be **equal length and non-empty**.
- The mesh file must be named **`Mesh_1.unv`**.
- **Solver**: `buoyantSimpleFoam` (steady, buoyant), Boussinesq, RAS `kOmegaSST` (default) or
  `kEpsilon` (`turbulenceModel=`, §3.7). Parallel uses
  `cores` subdomains (default 4) with the `scotch` method (`numberOfSubdomains <cores>`,
  `mpirun -np <cores>`).
- **Hardcoded environment paths**: SALOME at `c:\SALOME-9.15.0\run_salome.bat`; OpenFOAM under
  WSL at `/usr/lib/openfoam/openfoam2312`; case paths are absolute Windows paths converted to
  `/mnt/c/...` for WSL.
- `plot_residuals=True` (default) makes the solver run **synchronously** (needed to drain stdout).
- `startFrom latestTime` in `controlDict` is what lets the solver resume natively — the resume
  feature relies on it plus the guarded `decomposePar`.
- **A case folder belongs to one turbulence model.** `0/epsilon` vs `0/omega` tells which;
  `setup_workflow` raises before rewriting anything when the configured model differs
  (`OpenFOAMCase.check_turbulence_model`). It never deletes files.
- **Mesh presets** live in `GeoMesh.MESH_PRESETS` (tiers `validation`/`accurate`/`testing`/`quick`,
  plus `legacy`); `DEFAULT_MESH_PRESET = "testing"` applies when `Mesh(room)` gets none.
  Keep both plain literals: `src/mesh_presets.py` reads them with `ast`, and its
  `resolve_preset` must follow the same naming rule as `GeoMesh.resolve_mesh_preset`.
  `"legacy"` makes exactly the SALOME calls of the pre-preset `create_mesh` — treat any
  change to it as a regression.
- **kEpsilon output is byte-identical to the pre-profile code.** Treat a diff in a generated
  kEpsilon case as a regression.
- **Y is the vertical axis.** `Room(dy=...)` is the height; `x`/`z` are the floor plane.
- `src/GeoMesh.py` must be copied into SALOME's `site-packages` after every edit — the
  repository copy and the installed copy are unrelated files. See
  [docs/installation.md](docs/installation.md).

---

## 8. The analysis modules

Two post-processing modules sit outside the `run()` pipeline entirely. They read a
*finished* case from disk and know nothing about `Simulation`, the recording
mechanism, or SALOME.

| Module | Depends on | Purpose |
|---|---|---|
| `src/NEMOS_SimulationAnalysis.py` | pyvista, numpy, pandas, matplotlib | Flow-field post-processing: slices, point sampling, probe histories, structured-grid export |
| `src/NEMOS_MeshAnalysis.py` | pyvista, numpy, pandas, scipy | Mesh-focused analysis; uses `scipy.spatial.cKDTree` for nearest-neighbour queries |

Both expose a `LoadSimulation(sim_path, time_step=None)` class built on
`pv.OpenFOAMReader`, and both require **`<case>/caso.foam`** — an empty marker
file, ParaView's convention for opening a case directory. `OpenFOAMCase` writes it
during setup ([Simulation.py:240](src/Simulation.py#L240)); older cases predate
that and need it created by hand.

Three things to know before touching them:

- **Parallel runs: only the last time step is reconstructed.** The solver script runs
  `reconstructPar -latestTime` automatically, so the reader sees `0/` and the final time.
  Intermediate times stay in `processor*/` only. Cases finished before this was added
  have no reconstructed time — they present as a case with no results past 0 (not
  detected); run `reconstructPar -latestTime` on them once.
- **`SimulationAnalysis` and `Regularization` capture the mesh at construction.**
  `LoadSimulation.set_time()` after that has no effect on them; re-instantiate.
- `get_point_value()` **prints** its statistics dict and returns `None`.

`NEMOS_SimulationAnalysis` is exercised end to end by
`examples/07_analysis_full.py`, which is the closest thing the repository has to a
test for it.
