# API reference

Everything you can call from a user script. Signatures are as implemented in
[`src/GeoMesh.py`](../src/GeoMesh.py) (geometry) and
[`src/Simulation.py`](../src/Simulation.py) (driver).

> **Coordinate system: Y is up.** `dy` is the room height; `x` and `z` place
> things on the floor plane. Ceiling openings sit at `y = dy`, floor openings at
> `y = 0`. All lengths are metres, all temperatures kelvin.

> **Unrecognised keyword arguments are silently discarded.** `endtime=20` and
> `Thickness=0.15` raise nothing and do nothing. Check spelling here.

---

## `Simulation` — the driver

```python
import Simulation as nemos

sim = nemos.Simulation(case_path=r"C:\path\to\case", **config)
```

`case_path` must be an absolute Windows path on a drive WSL can reach via
`/mnt/`. The folder is created if missing.

### Configuration keyword arguments

Friendly aliases for the nested config. Anything omitted keeps its default.

| Keyword | Default | Effect |
|---|---|---|
| `startTime` | `0` | `controlDict.startTime` |
| `endTime` | `3500` | `controlDict.endTime` — iteration count for this steady solver |
| `deltaT` / `delta` | `0.1` | `controlDict.deltaT` |
| `writeInterval` | `200` | how often a time directory is written |
| `parallel` | `"N"` | `"Y"` runs `mpirun -np <cores>` and reconstructs the last time step when the solver finishes; `"N"` runs serially |
| `cores` | `4` | number of subdomains/MPI ranks for parallel runs — an even integer ≥ 2 (2, 4, 6, 8, 16, …); ignored when `parallel="N"` |
| `turbulenceModel` | `"kOmegaSST"` | `"kOmegaSST"` or `"kEpsilon"`; case, `-` and `_` are ignored. Anything else raises `ValueError` before SALOME starts. See [Turbulence models](#turbulence-models) |
| `plot_residuals` | `True` | live residual plot; **makes the solver run synchronously** |
| `T_internalField` / `T_Field` | `"uniform 300"` | initial temperature |
| `p_internalField` / `p_Field` | `"uniform 101325"` | initial pressure |
| `k_internalField` / `k_Field` | `"uniform 3.4e-4"` (kOmegaSST), `"uniform 0.001"` (kEpsilon) | initial turbulent kinetic energy |
| `epsilon_internalField` / `epsilon_Field` | `"uniform 1e-5"` | initial dissipation rate — kEpsilon only; ignored with a warning under kOmegaSST |
| `omega_internalField` / `omega_Field` | `"uniform 0.65"` | initial specific dissipation rate — kOmegaSST only; ignored with a warning under kEpsilon |
| `U_internalField` / `U_Field` | `"uniform (0 -1 0)"` | initial velocity |

The five nested sections can also be passed wholesale as dicts:
`controlDict=`, `decomposeParDict=`, `turbulenceProperties=` (e.g.
`{"model": "kOmegaSST"}`), `fields=`, `monitoring=`.

### Turbulence models

`turbulenceModel=` selects which set of OpenFOAM files NEMOS writes. Geometry,
meshing, the solver (`buoyantSimpleFoam`) and the inline keywords (`T_Face`,
`T_Flow`, `V_Flow`) are the same for both.

| | `"kEpsilon"` | `"kOmegaSST"` (default) |
|---|---|---|
| Model | standard k-ε, log-law wall functions (`nutkWallFunction`, `epsilonWallFunction`) | Menter k-ω SST; wall functions usable at y⁺ ≈ 1–5 (`omegaWallFunction`, `nutUSpaldingWallFunction`) |
| `0/` fields | `U T p p_rgh k epsilon nut alphat` | `U T p p_rgh k omega nut alphat` |
| Air properties | ρ₀ = 1, μ = 1e-5, cp = 1040, Pr = 0.7 | air at 300 K: ρ₀ = 1.161, μ = 1.846e-5, cp = 1007, Pr = 0.707 |
| Convection | first-order upwind | second-order bounded for U and h, first-order upwind for k and ω; non-orthogonal correction |
| Openings | `prghPressure`; backflow T zero-gradient | uniform `p_rgh`; backflow enters at the room `T_Face` |
| Diffuser inlets | velocity `(0 V_Flow 0)`; fixed k, ε from a 16.8 mm mixing length | `V_Flow` normal to the face; k from 5 % intensity, ω from a 5 mm mixing length |
| Buoyancy in the turbulence | none | `buoyancyTurbSource` (adds the buoyancy term to k) |
| Monitors | none | `yPlus`, `wallHeatFlux`, `fieldMinMax`, outlet mass flow, `probes` |
| Temperature guard | 280–310 K | 250–350 K |

**`kOmegaSST` changes more than the turbulence model.** It is the reviewed base
case of the model review (findings F1–F11), so a kEpsilon vs kOmegaSST
comparison also differs in air properties, numerics and the opening and inlet
conditions. Keep that in mind before attributing a difference to the model.

Notes for `kOmegaSST`:

- `V_Flow` keeps its meaning — a signed speed, negative blows into the room. It
  is applied normal to the diffuser face (`surfaceNormalFixedValue`), which for
  the current diffusers is exactly the old `(0 V_Flow 0)`.
- Pass `delta=1` to make `endTime` the iteration count, as the review
  recommends for this steady solver.
- The probes sit at x = z = 1.5 m, at heights 0.1, 1.1 and 1.7 m. Edit
  `system/controlDict` if that point is not representative of your room.
  Results go to `postProcessing/probes/`, which
  [`07_analysis_full.py`](../examples/07_analysis_full.py) reads.
- The mesh is unchanged. Check y⁺ with the `yPlus` monitor before trusting
  wall heat fluxes.
- A case folder belongs to the model its `0/` was written for. Re-running it
  with the other model stops with an error before anything is touched — see
  [workflow.md](workflow.md#switching-the-turbulence-model).

### `Simulation.Import_mesh(mesh_path)`

Static method. Reuses an existing mesh instead of running SALOME. Replaces the
`Mesh(...)` + `create_mesh(...)` pair.

```python
mesh = nemos.Simulation.Import_mesh(r"C:\...\previous_case\Mesh_1.unv")
```

The file **must** be named `Mesh_1.unv`; passing a directory looks for
`Mesh_1.unv` inside it. Still declare the geometry objects — their names and
inline values are what the boundary conditions are built from.

---

## Module functions

| Function | Does |
|---|---|
| `nemos.run(sim, salome_exe=None, script_path=None)` | The whole pipeline. Idempotent — see [workflow.md](workflow.md) |
| `nemos.setup_workflow(sim, ...)` | Stage 1 only: build the case folder and dictionaries, without meshing or solving |
| `nemos.resume(case_path, salome_exe=None)` | Rebuild a `Simulation` from `.nemos_state.json` and re-enter `run()`. Requires `Mesh_1.unv` to exist |

`salome_exe` overrides the compiled-in SALOME path for that call.

---

## Geometry

All geometry classes take `name=` — **required**, and enforced. It becomes the
OpenFOAM patch name and the key the boundary conditions are looked up by.

### `Room`

```python
Room(dx=3.0, dy=3.0, dz=3.0, name="Room", T_Face=300)
```

| Argument | Default | Meaning |
|---|---|---|
| `dx`, `dz` | `3.0` | floor dimensions |
| `dy` | `3.0` | **height** |

#### `room.add(obj_list)`

Cuts every object in the list out of the room volume and registers its faces as
named patches. Call it once, after creating the objects and after any openings.

```python
room.add([person_1, person_2, dip_1, table])
```

#### `room.insert_ceiling_opening(x, z, d=0.025)` / `insert_floor_opening(x, z, d=0.025)`

Places a circular opening at `(x, dy, z)` or `(x, 0, z)`. `d` is passed to SALOME
as the circle's **radius**, so `d=0.1` gives a 0.2 m-wide opening. These become
the outlet patches, so a room with no openings has nowhere for air to leave.

Call these **before** `add()`.

#### `room.add_box_volume(...)` / `room.add_cilinder(...)`

```python
add_box_volume(x=1.5, z=1.5, theta=0, R_Tubo=0.1, R_Vol=0.33,
               H_Tubo=0.92, H_Vol=0.9, Filete=0.35, name='Box', person=None)

add_cilinder(salome_env=None, x=1.5, z=1.5, R_Tubo=0.05, R_Ponta=0.075,
             H_Tubo=1.2, H_Ponta=0.085, name='Box', dip=None)
```

Local mesh-refinement volumes placed around a person or a diffuser. Pass
`person=` or `dip=` to position them automatically. Commented out in the examples
— enable them when you need a finer mesh in the plume region.

### People

```python
Person_seated(x=1.5, z=1.5, theta=0, h=1.700, thickness=0.200,
              width=0.225, fillet_radius=0.030, name=..., T_Face=...)

Person_standing(x=1.0, z=1.5, theta=0, name=..., T_Face=...)
```

`theta` is the rotation in degrees about the vertical axis. `T_Face` sets the
skin-surface temperature in kelvin (a seated person is typically ~304 K).

### Diffusers (`Dip_type_00` … `Dip_type_03`)

```python
Dip_type_01(x=1.0, y=1.2, z=1.5, d=0.05, name=..., V_Flow=-1.2, T_Flow=291, T_Face=293)
```

Identical signatures; they differ in the nozzle geometry generated inside SALOME.
All four hang from the ceiling, their outlet placed at `room.H - 0.07 - y` — so
**`y` is the drop below the ceiling**, not an absolute height.

| Argument | Meaning |
|---|---|
| `x`, `z` | position on the floor plane |
| `y` | how far the outlet sits below the ceiling |
| `d` | nozzle diameter parameter |
| `V_Flow` | inlet velocity, m/s. **Negative blows downward into the room** |
| `T_Flow` | supply air temperature, K |
| `T_Face` | diffuser body wall temperature, K. **Omitted → adiabatic** (`zeroGradient`) |

Each diffuser produces two patches: `inlet_<name>` (the outlet face, classified as
`inlet`, gets `T_Flow`/`V_Flow`) and `<name>` (the body, classified as `wall`, gets
`T_Face` or zero gradient).

### Tables

```python
Table_retangular(x=1.5, y=0.6, z=1.5, dx=0.6, dy=0.02, dz=0.6, name=..., T_Face=300)
Table_circular(x=1.5, y=0.6, z=1.5, raio=0.35, espessura=0.02, name=..., T_Face=300)
```

`y` is the tabletop height; `dy` / `espessura` is its thickness.

### Inline boundary-condition keywords

These are stripped from the geometry call and used to write the `0/` fields:

| Keyword | Applies to | Effect today |
|---|---|---|
| `T_Face` (or `T_face`) | room, people, tables, diffusers | fixed wall temperature, K (diffusers: adiabatic if omitted) |
| `T_Flow` | diffusers | inlet air temperature, K |
| `V_Flow` | diffusers | inlet velocity, m/s |
| `metabolic_heat_W` | — | **accepted and ignored** |
| `emissivity` | — | **accepted and ignored** |
| `species_source` | — | **accepted and ignored** |
| `supply_T_C` | — | **accepted and ignored** |
| `supply_velocity_m_s` | — | **accepted and ignored** |
| `flow_profile` | — | **accepted and ignored** |
| `material` | — | **accepted and ignored** |

The bottom seven parse without complaint and then do nothing. Only the top three
reach OpenFOAM.

---

## Meshing

### `Mesh(room, preset=None, ...)`

```python
Mesh(room, "testing")                       # the usual call: a preset
Mesh(room, preset="accurate", fineness=4)   # a preset with one global overridden
Mesh(room)                                  # no preset: "testing"
```

A preset sets everything the mesh needs:
- the NETGEN globals;
- the local volume refinement around people and diffuser jets;
- per patch type, the surface element size and the prism (viscous) layers.

The four tiers come from the mesh specification written for k-ω SST and suit
`kEpsilon` too.

| Preset | Alias | Use it for | Cells¹ | Peak RAM¹ | Target y⁺ |
|---|---|---|---|---|---|
| `"validation"` | `"tier1"` | benchmark validation; the finest grid of a mesh study | 22–35 M | 45–80 GB — more than a 64 GB workstation | ≤ 1 |
| `"accurate"` | `"tier2"` | everyday accurate runs on 64 GB | 7–11 M | 16–26 GB | 1–2 |
| `"testing"` (default) | `"tier3"` | sweeps and everyday testing; fits 32 GB | 3.5–5.5 M | 8–14 GB | 1.5–3 |
| `"quick"` | `"tier4"` | checking geometry, boundary conditions and dictionaries | 1.2–2.0 M | 3–6 GB | 2–5 |
| `"legacy"` | — | re-meshing older cases exactly: the mesh NEMOS built before presets | 3.5–4.5 M | 8–12 GB | ≈ 0.3–4 (estimate) |

¹ Estimates for the example rooms, taken from the specification. They grow with
the room size and the number of objects.

Names are case-insensitive, and spaces, `-` and `_` are ignored, so `"Tier 2"`
works. An unknown name raises `ValueError` as soon as `Mesh(...)` runs in your
script, before SALOME starts. At that point the script prints the preset it will
build and any overrides. SALOME prints the full parameter set when it meshes.

Each cell below gives the surface size, then the prism layers as total
thickness / number / growth rate:

| | `quick` | `testing` | `accurate` | `validation` | `legacy` |
|---|---|---|---|---|---|
| fineness | 2 | 3 | 3 | 4 | 3 |
| surface size min–max | 0.02–0.2 m | 0.015–0.16 m | 0.01–0.12 m | 0.005–0.08 m | 0.02–0.2 m |
| volume size min–max | 0.002–0.1 m | 0.001–0.075 m | 0.001–0.06 m | 0.0005–0.04 m | 0.001–0.075 m |
| person box / jet / diffuser tip | 35 / 15 / 10 mm | 22 / 10 / 6.5 mm | 18 / 8 / 5 mm | 12 / 6 / 3 mm | 20 / 10 / 6.5 mm |
| room walls | 80 mm; 36.2 mm / 5 / 1.30 | 60 mm; 41.3 mm / 7 / 1.28 | 50 mm; 51.6 mm / 9 / 1.25 | 30 mm; 32.2 mm / 11 / 1.20 | 50 mm; 30 mm / 5 / 1.2 |
| people, tables | 35 mm; 10.9 mm / 5 / 1.30 | 25 mm; 13.2 mm / 7 / 1.28 | 20 mm; 12.9 mm / 9 / 1.25 | 12 mm; 9.6 mm / 11 / 1.20 | 20 mm; 10 mm / 5 / 1.2 |
| diffuser body | 8 mm; 3.6 mm / 5 / 1.30 | 6 mm; 5.0 mm / 7 / 1.28 | 5 mm; 6.5 mm / 9 / 1.25 | 3 mm; 4.8 mm / 11 / 1.20 | 5 mm; 2.5 mm / 5 / 1.2 |
| diffuser exit (inlet) | 8 mm | 6 mm | 5 mm | 3 mm | 30 mm |
| openings (outlet) | 35 mm | 30 mm | 25 mm | 15 mm | 30 mm |

Within a preset every layered group has the same number of layers: SALOME
refuses different counts on faces that touch (walls meet people at the floor
and diffusers at the ceiling) and would leave the walls without layers. Each
group keeps the specification's first-layer height, so the total thickness
differs from the specification's.

The exact numbers are in `MESH_PRESETS` in [`src/GeoMesh.py`](../src/GeoMesh.py).

| Argument | Default | Meaning |
|---|---|---|
| `preset` | `None`, i.e. `"testing"` | the preset — second positional argument or keyword |
| `m2DMaxSize` / `m2DMinSize` | from the preset | override the surface element size bounds, m |
| `m3DMaxSize` / `m3DMinSize` | from the preset | override the volume element size bounds, m |
| `fineness` | from the preset | override the NETGEN fineness: 2 = Moderate, 3 = Fine, 4 = Very Fine |

An override changes only the global it names. Surface sizes, prism layers and
local refinements always come from the preset.

> **The default changed.** Before presets, `Mesh(room, ...)` built what is now
> `"legacy"`. A script that passes only global sizes now gets the `"testing"`
> surface sizes and prism layers, with its own globals on top. Pass `"legacy"`
> to rebuild an older mesh. Case folders that already contain `Mesh_1.unv` are
> never re-meshed, so they keep their old mesh either way.

> **Re-copy `GeoMesh.py` into SALOME after updating** — the presets live there.
> With an outdated copy, SALOME fails with a `TypeError` on the preset.

Sweeping presets with `Manager`, as in
[`04_sweep_mesh.py`](../examples/04_sweep_mesh.py):

```python
Mesh_Preset = ["quick", "testing", "accurate"]
mesh = nemos.Mesh(a, preset=Mesh_Preset)   # one preset per SIM; every SIM meshes
```

A typo anywhere in the list is reported before the first SIM starts.

### `mesh.create_mesh(K_mesh=1, export=False, caminho='')`

Computes the mesh. **`export=True` is required** — it is what makes NEMOS inject
the export path and write `<case>/Mesh_1.unv`. Without it SALOME meshes and then
throws the result away.

`K_mesh` multiplies the preset's volume max size and its three local volume
sizes. Surface sizes and prism layers are not scaled.

### `mesh.check_quality(name_metric, element_type, comparison, threshold, create_group=False)`

```python
mesh.check_quality("AspectRatio", element_type="FACE", comparison=">", threshold=5)
```

| Argument | Accepts |
|---|---|
| `name_metric` | any SMESH filter name, e.g. `"AspectRatio"`, `"Warping"`, `"Skew"` |
| `element_type` | `"FACE"` or `"VOLUME"` |
| `comparison` | `">"`, `"<"`, `"="` / `"=="` |
| `threshold` | numeric cutoff |
| `create_group` | `True` also creates a SALOME group of the flagged elements |

NEMOS translates the friendly strings into SMESH constants and writes
`<case>/<name_metric>_summary.txt`: how many elements were flagged, the value
range, and a per-region breakdown. It is a report, not a gate — nothing stops
because the mesh is poor.

---

## `Manager` — parameter sweeps

```python
import Manager as nemos

sim = nemos.Simulation(script_path=__file__, case_path=..., **config)
```

Note the extra `script_path=__file__`: Manager parses its own script text to find
the sweep lists. The geometry classes have the same names and signatures as
above.

**Every top-level list in the script is a sweep parameter.** They must all have
the same, non-zero length; that length is the number of simulations.

The configuration keywords given to Manager's `Simulation` (including
`turbulenceModel`) are copied unchanged into every SIM; they cannot be swept.

| Call | Does |
|---|---|
| `sim.build_machine_script()` | Creates `SIM_0/` … `SIM_N/` and one `scripts/script_i.py` each; returns the list of script paths |
| `nemos.main(scripts)` | Runs them sequentially, logging to `logs/script_i.log`, stopping at the first failure |
| `nemos.resume(case_root)` | Re-runs only the `SIM_i` without a `.nemos_done` marker |

If no sweep list feeds the `Mesh(...)` call, only `SIM_0` meshes and the rest
import its mesh.

---

## Post-processing

```python
import NEMOS_SimulationAnalysis as nemos
```

Requires the case to have finished and `caso.foam` at its root. Parallel runs
reconstruct their last time step automatically, so only that time (plus `0/`) is
visible; cases that finished before this feature need a manual
`reconstructPar -latestTime`.

### `LoadSimulation(sim_path, time_step=None)`

`time_step=None` loads the last written time.

| Member | Is |
|---|---|
| `.available_times` | list of times on disk |
| `.time_step` | the active time |
| `.internal_mesh` | the volume as a PyVista mesh |
| `.boundaries` | dict of patch name → `pv.PolyData` |
| `.set_time(t)` | switch time — **do this before constructing the analysis objects, which freeze the mesh** |

### `SimulationAnalysis(load_simulation)`

| Method | Does |
|---|---|
| `.plot(field, out_dir, plane, value=None, clim=None)` | Slice through `"xy"`/`"xz"`/`"yz"` and save a PNG. Vectors become magnitudes (`U` → `U_mag`) |
| `.get_point_value(point, field, geometric_type=None, interpolation_radius=None)` | Sample a point, `"sphere"`, `"plane"` or `"box"`. **Prints** the statistics and returns `None` |
| `.get_probe_data(probe_name, field, magnitude=False, return_dataframe=False)` | Time history from a `probes` functionObject |
| `.probe_to_excel(probe_name, field, output_excel=...)` | Probe history to `.xlsx` |
| `.plot_probe(probe_name, field, magnitude=False)` | matplotlib plot; blocks until closed |

Probes need a `probes` block in `system/controlDict`, which NEMOS does not write.
[`07_analysis_full.py`](../examples/07_analysis_full.py) shows the block to paste.

### `Regularization(load_simulation)`

Resamples the unstructured mesh onto a regular grid. Points outside the domain
(inside a manikin, say) become `NaN` and are dropped.

| Method | Returns |
|---|---|
| `.reg2D(out_dir, n1, n2, plane, value=None)` | `(DataFrame, plane)`, and writes an `.xlsx` |
| `.reg3D(nx, ny, nz, out_dir)` | `(DataFrame, grid)` — mind the cube: 60³ ≈ 216k points |
| `.save_plot_2D_reg(plane, scalar, filename, out_dir, clim=None)` | writes a PNG |
| `.save_plot_3D_reg(grid, scalar, filename, out_dir, clim=None)` | writes a PNG |
| `.plot_2D(...)` / `.plot_reg_3D(...)` | interactive PyVista windows; block until closed |

`NEMOS_MeshAnalysis` offers a parallel `LoadSimulation` focused on mesh metrics.
