"""
06 - Post-processing a finished case
====================================

Reads a finished NEMOS case and writes two folders inside it:

    <case>/Mesh_data/    the mesh: pictures of it, cell quality, and the
                         growth rate of the near-wall prism layers
    <case>/Analysis/     the flow: temperature and velocity slices, values
                         at points and regions, regular-grid exports

Demonstrates : Mesh_Analysis.MeshVerification
               Simulation_Analysis.LoadSimulation, SimulationAnalysis,
               Regularization
Runtime      : a few minutes (about 1 min on a 1.1 M-cell "quick" mesh)
Produces     : <case>/Mesh_data/
                   slices/        mesh_<plane>.png
                   quality/       cell_quality.csv, quality_summary.csv,
                                  <measure>_<plane>.png
                   growth_rate/   growth_rate.csv, growth_rate_by_patch.csv,
                                  growth_rate_<plane>.png
               <case>/Analysis/
                   slices/T/, slices/U/, slices/other_fields/   PNGs
                   point_values.csv
                   regular_grid/  Sim_points_2D_*.xlsx, Sim_points_3D_*.csv,
                                  reg2D_*.png, reg3D_*.png

Prerequisites
-------------
1. The case has finished (a `.nemos_done` marker exists in its folder).
2. PARALLEL runs reconstruct their last time step automatically when the
   solver finishes (only that time is visible here). Cases that finished
   before this was added need it done once by hand -- otherwise only
   `processor*/` folders exist and the reader sees no timestep past 0:
       wsl bash -c "source /usr/lib/openfoam/openfoam2312/etc/bashrc && \
                    cd /mnt/c/.../your_case && reconstructPar -latestTime"
3. `caso.foam` at the case root. NEMOS writes it during setup; this script
   creates it if missing (e.g. for a case built by an older version).
4. Packages: pyvista, numpy, pandas, scipy, openpyxl (for .xlsx).

Usage
-----
    python examples/06_analysis.py                 # the case in CASE_PATH
    python examples/06_analysis.py <case folder>   # any other finished case
"""

import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyvista as pv

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import Mesh_Analysis
import Simulation_Analysis

# =========================================================
# 0. CONFIGURATION
# =========================================================

# EDIT THIS (or pass the folder on the command line): a finished case.
CASE_PATH = str(Path(__file__).resolve().parents[1] / "cases" / "01_single_run")

if len(sys.argv) > 1:
    CASE_PATH = os.path.abspath(sys.argv[1])

# Time step to analyse. None = the last one written.
TIME_STEP = None

# --- Where to cut ----------------------------------------------------------
# NEMOS rooms are y-up (gravity along -y), so:
#   "xy" = vertical plane at a given z     "yz" = vertical plane at a given x
#   "xz" = horizontal plane at a given height y
# A position of None means the middle of the room.

# Main symmetry plane. In example 01 both people, both diffusers and the
# table sit on z = 1.5 m, the middle of the 3 m room.
SYMMETRY_PLANE = ("xy", None)

# Horizontal cuts for the flow pictures, at the comfort heights of ISO 7730 /
# ASHRAE 55: ankles 0.1 m, seated waist 0.6 m, seated head 1.1 m and
# standing head 1.7 m.
HEIGHTS = [0.1, 0.6, 1.1, 1.7]

# Seated-head height: horizontal cut for the mesh pictures, quality maps and
# regular 2D grid, and height of the "between the people" region.
HEAD_HEIGHT = 1.1

# Every person also gets a vertical cut through the head (yz plane), which
# shows the thermal plume and the diffuser jet above it. People are found in
# the case's .nemos_state.json.
CUT_THROUGH_PEOPLE = True

# --- Colour ranges ---------------------------------------------------------
# One range per field for all pictures, so they can be compared.
# None = the full range of the case.
T_RANGE = None
# The diffuser jets reach ~2 m/s while room air moves at a few cm/s, so a
# full-range scale paints the whole room dark blue. 0-0.5 m/s shows the
# draught levels of ISO 7730; the jets saturate in red.
U_RANGE = (0.0, 0.5)

# --- What to compute -------------------------------------------------------
# Cell-quality measures. NEMOS meshes are tetrahedra + prism layers:
#   scaled_jacobian  1 = ideal shape, <= 0 degenerate   (tets and prisms)
#   aspect_ratio     1 = ideal                          (tets only)
#   volume           cell size: shows refinement zones  (all cells)
# Other measures that work here: condition, shape, min_angle (tets only).
QUALITY_MEASURES = ["scaled_jacobian", "aspect_ratio", "volume"]

# Fields drawn on the symmetry plane besides T and U (missing ones skipped:
# epsilon exists in kEpsilon cases, omega in kOmegaSST cases).
OTHER_FIELDS = ["p_rgh", "k", "epsilon", "omega", "nut", "alphat"]

# Regular-grid resolution. Mind the 3D cube: 60^3 = 216 k points is heavy.
GRID_2D = (150, 150)
GRID_3D = (50, 50, 50)

# Interactive windows (plot_mesh, plot_2D, plot_reg_3D) block the script
# until they are closed. Leave False for an unattended run.
SHOW_INTERACTIVE = False

# --- Output folders --------------------------------------------------------
MESH_DIR = os.path.join(CASE_PATH, "Mesh_data")
MESH_SLICES_DIR = os.path.join(MESH_DIR, "slices")
QUALITY_DIR = os.path.join(MESH_DIR, "quality")
GROWTH_DIR = os.path.join(MESH_DIR, "growth_rate")

ANALYSIS_DIR = os.path.join(CASE_PATH, "Analysis")
T_DIR = os.path.join(ANALYSIS_DIR, "slices", "T")
U_DIR = os.path.join(ANALYSIS_DIR, "slices", "U")
OTHER_DIR = os.path.join(ANALYSIS_DIR, "slices", "other_fields")
GRID_DIR = os.path.join(ANALYSIS_DIR, "regular_grid")


# =========================================================
# HELPERS
# =========================================================

AXIS = {"xy": 2, "xz": 1, "yz": 0}  # axis normal to each plane


def slice_name(plane, value):
    """('xz', 1.1) -> 'xz_y1.100', the same tag the modules put in file names."""
    return f"{plane}_{'xyz'[AXIS[plane]]}{value:.3f}"


def unique(slices):
    """Drop repeated cuts (two people at the same x, a height used twice...)."""
    seen, kept = set(), []
    for label, plane, value in slices:
        key = (plane, round(value, 3))
        if key not in seen:
            seen.add(key)
            kept.append((label, plane, value))
    return kept


def find_heads(sim, case_path):
    """{person: (x, y, z)} of the top of each head, from the patch geometry.

    People are the objects of type "person" in the case's .nemos_state.json
    (each has a patch of the same name); without that file, patches whose
    name starts with "Person" are used.
    """
    state_file = os.path.join(case_path, ".nemos_state.json")
    if os.path.exists(state_file):
        with open(state_file, encoding="utf-8") as f:
            object_types = json.load(f).get("object_types", {})
        people = [name for name, kind in object_types.items() if kind == "person"]
    else:
        people = [name for name in sim.boundaries if name.lower().startswith("person")]

    heads = {}
    for name in people:
        patch = sim.boundaries.get(name)
        if patch is None or patch.n_points == 0:
            continue
        points = np.asarray(patch.points)
        top = points[:, 1].max()
        head = points[points[:, 1] > top - 0.15]  # the top of the head
        heads[name] = (head[:, 0].mean(), top, head[:, 2].mean())
    return heads


def quality_summary(df, measure):
    """Per cell type: how many cells, min/mean/max, share outside the
    acceptable range of the Verdict library (where pyvista knows it)."""
    rows = []
    for cell_type, group in df.groupby("cell_type"):
        values = group[measure].dropna()
        row = {"measure": measure, "cell_type": cell_type,
               "cells": len(group), "defined": len(values)}
        if len(values):
            row.update(min=values.min(), mean=values.mean(), max=values.max())
            try:
                low, high = pv.cell_quality_info(cell_type, measure).acceptable_range
                row["acceptable_range"] = f"{low:g} to {high:g}"
                row["outside_acceptable_%"] = 100 * ((values < low) | (values > high)).mean()
            except Exception:  # no reference range for this cell type/measure
                pass
        rows.append(row)
    return rows


# =========================================================
# 1. LOAD THE CASE
# =========================================================

if not os.path.isdir(CASE_PATH):
    sys.exit(
        f"Case folder not found: {CASE_PATH}\n"
        "Run example 01 first, or pass a finished case: "
        "python examples/06_analysis.py <case folder>"
    )

if not os.path.exists(os.path.join(CASE_PATH, ".nemos_done")):
    print("Warning: no .nemos_done marker -- the case may not have finished.")

foam_file = os.path.join(CASE_PATH, "caso.foam")
if not os.path.exists(foam_file):
    open(foam_file, "w").close()  # empty file, ParaView convention
    print(f"caso.foam created at: {foam_file}")

sim = Simulation_Analysis.LoadSimulation(CASE_PATH, time_step=TIME_STEP)
mesh = sim.internal_mesh

print("\n===== CASE =====")
print(sim)
print("Time steps on disk :", sim.available_times)
print("Analysing time     :", sim.time_step)
print(f"Cells / points     : {mesh.n_cells:,} / {mesh.n_points:,}")
print("Domain (m)         : x {:.3g} to {:.3g}, y {:.3g} to {:.3g}, "
      "z {:.3g} to {:.3g}".format(*mesh.bounds))
print("Patches            :", ", ".join(sim.boundaries))
print("Fields             :", ", ".join(sorted(set(mesh.array_names))))

x_min, x_max, y_min, y_max, z_min, z_max = mesh.bounds
center = [(x_min + x_max) / 2, (y_min + y_max) / 2, (z_min + z_max) / 2]

# The cuts, with every position resolved to a number
sym_plane = SYMMETRY_PLANE[0]
sym_value = SYMMETRY_PLANE[1]
if sym_value is None:
    sym_value = center[AXIS[sym_plane]]

symmetry = ("symmetry plane", sym_plane, sym_value)
head_cut = ("seated-head height", "xz", HEAD_HEIGHT)

heads = find_heads(sim, CASE_PATH) if CUT_THROUGH_PEOPLE else {}
people_cuts = [(f"through {name}", "yz", head[0]) for name, head in heads.items()]

heights = [h for h in HEIGHTS if y_min < h < y_max]
height_cuts = [(f"height {h:g} m", "xz", h) for h in heights]

print("People found       :", ", ".join(heads) if heads else "none")

# Common colour ranges
T_values = np.asarray(mesh.point_data["T"])
U_values = np.linalg.norm(np.asarray(mesh.point_data["U"]), axis=1)
CLIM_T = T_RANGE or (float(T_values.min()), float(T_values.max()))
CLIM_U = U_RANGE or (0.0, float(U_values.max()))

if CLIM_T[1] - CLIM_T[0] < 1e-6:  # uniform field, e.g. at t = 0
    CLIM_T = (CLIM_T[0] - 0.5, CLIM_T[1] + 0.5)
if CLIM_U[1] - CLIM_U[0] < 1e-6:
    CLIM_U = (0.0, 0.5)


# =========================================================
# 2. MESH  ->  <case>/Mesh_data
# =========================================================
# MeshVerification only needs the mesh and the patches, so it reuses the
# case loaded above (Mesh_Analysis.LoadSimulation(CASE_PATH) works too).

print("\n===== MESH (Mesh_data) =====")

mesh_check = Mesh_Analysis.MeshVerification(sim)

# ---------------------------------------------------------
# 2.1 Pictures of the mesh: symmetry plane, head height, people
# ---------------------------------------------------------

for label, plane, value in unique([symmetry, head_cut] + people_cuts):
    mesh_check.save_plot_mesh(
        filename=f"mesh_{slice_name(plane, value)}.png",
        out_dir=MESH_SLICES_DIR, plane=plane, value=value,
    )

if SHOW_INTERACTIVE:
    mesh_check.plot_mesh(plane=sym_plane, value=sym_value)

# ---------------------------------------------------------
# 2.2 Cell quality: one table with every measure + maps
# ---------------------------------------------------------
# quality_df gives one row per cell. Cells a measure does not cover
# (aspect_ratio on prisms) are NaN; maps show them in grey.

cell_table = None
summary_rows = []

for measure in QUALITY_MEASURES:

    df = mesh_check.quality_df(measure)
    summary_rows += quality_summary(df, measure)

    if cell_table is None:
        cell_table = df[["cell_id", "cell_type", "x", "y", "z"]].copy()
    cell_table[measure] = df[measure]

    for label, plane, value in unique([symmetry, head_cut]):
        mesh_check.quality_plot(
            measure, filename=f"{measure}_{slice_name(plane, value)}.png",
            plane=plane, out_dir=QUALITY_DIR, value=value,
        )

# float32 keeps 7 significant digits and halves the size of this big file
# (about 70 MB per million cells)
cell_table = cell_table.astype({col: "float32" for col in ["x", "y", "z"] + QUALITY_MEASURES})
mesh_check.quality_df_to_csv(cell_table, filename="cell_quality.csv", out_dir=QUALITY_DIR)

quality = pd.DataFrame(summary_rows)
quality.to_csv(os.path.join(QUALITY_DIR, "quality_summary.csv"), index=False)

print("\nCell quality:")
print(quality.to_string(index=False, na_rep="-", float_format=lambda v: f"{v:.4g}"))

# ---------------------------------------------------------
# 2.3 Growth rate of the near-wall cells
# ---------------------------------------------------------
# One row per boundary face: height of the first cell and how much the
# next cell grows. Inside prism layers this is the growth ratio of the mesh
# preset (1.30 for "quick"); inlets and outlets have no layers.

mesh_check.growth_rate_df_to_csv(filename="growth_rate.csv", out_dir=GROWTH_DIR)

growth = mesh_check.growth_rate_df()

by_patch = growth.groupby("patch").agg(
    faces=("growth_rate", "size"),
    first_cell_height_mm=("first_cell_height", lambda h: 1000 * h.median()),
    growth_rate_median=("growth_rate", "median"),
    growth_rate_p95=("growth_rate", lambda g: g.quantile(0.95)),
)
by_patch.to_csv(os.path.join(GROWTH_DIR, "growth_rate_by_patch.csv"))

print("\nNear-wall growth rate (per patch):")
print(by_patch.to_string(float_format=lambda v: f"{v:.3f}"))

for label, plane, value in unique([symmetry, head_cut]):
    mesh_check.plot_growth_rate(
        filename=f"growth_rate_{slice_name(plane, value)}.png",
        plane=plane, out_dir=GROWTH_DIR, value=value,
    )


# =========================================================
# 3. FLOW SLICES  ->  <case>/Analysis/slices
# =========================================================
# plot() names each file <field>_<plane>_<position>_t<time>.png.

print("\n===== FLOW SLICES (Analysis/slices) =====")
print(f"Colour ranges: T {CLIM_T[0]:.2f} to {CLIM_T[1]:.2f} K, "
      f"|U| {CLIM_U[0]:g} to {CLIM_U[1]:g} m/s")

analysis = Simulation_Analysis.SimulationAnalysis(sim)

for label, plane, value in unique([symmetry] + height_cuts + people_cuts):
    analysis.plot("T", out_dir=T_DIR, plane=plane, value=value, clim=CLIM_T)
    analysis.plot("U", out_dir=U_DIR, plane=plane, value=value, clim=CLIM_U)
    print(f"  T and U: {label} ({slice_name(plane, value)})")

# Colour range from the 1st to the 99th percentile: a few extreme cells
# (k at a diffuser lip, omega at a wall) would otherwise wash out the picture.
for field in OTHER_FIELDS:
    if field in mesh.array_names:
        low, high = np.percentile(np.asarray(mesh.point_data[field]), [1, 99])
        clim = (low, high) if high > low else None
        analysis.plot(field, out_dir=OTHER_DIR, plane=sym_plane, value=sym_value, clim=clim)
        print(f"  {field}: symmetry plane")


# =========================================================
# 4. VALUES AT POINTS AND REGIONS  ->  Analysis/point_values.csv
# =========================================================
# get_point_value samples a point, or fills a region with sample points:
#   "sphere" radius r, "box" cube of half-side r, "plane" square of
#   half-side r in the xy plane. U is reduced to its magnitude.

print("\n===== POINT AND REGION VALUES (Analysis/point_values.csv) =====")

regions = [
    ("room centre", center, None, 0.1),
    ("between the people, seated-head height",
     [center[0], HEAD_HEIGHT, center[2]], "plane", 0.25),
    ("largest cube that fits in the room",
     center, "box", min(x_max - x_min, y_max - y_min, z_max - z_min) / 2),
]
for name, head in heads.items():
    regions.append((f"above the head of {name}",
                    [head[0], head[1] + 0.2, head[2]], "sphere", 0.1))

rows = []
for label, point, shape, radius in regions:
    for field in ("T", "U"):
        print(f"{label}, {field}:")
        try:
            stats = analysis.get_point_value(point, geometric_type=shape,
                                             interpolation_radius=radius, field=field)
        except ValueError as exc:  # e.g. the point lies inside an object
            print(f"  skipped: {exc}")
            continue
        rows.append({"location": label, "x": point[0], "y": point[1], "z": point[2],
                     "shape": shape or "point", "radius": radius if shape else None,
                     **stats})

os.makedirs(ANALYSIS_DIR, exist_ok=True)
pd.DataFrame(rows).to_csv(os.path.join(ANALYSIS_DIR, "point_values.csv"), index=False)


# =========================================================
# 5. REGULAR GRIDS  ->  Analysis/regular_grid
# =========================================================
# The unstructured OpenFOAM mesh resampled on evenly spaced points, for
# Excel/MATLAB or comparing cases with different meshes. Points inside
# objects are left out of the tables and transparent in the pictures.

print("\n===== REGULAR GRIDS (Analysis/regular_grid) =====")

reg = Simulation_Analysis.Regularization(sim)

grids_2d = {}
for label, plane, value in unique([symmetry, head_cut]):
    df_2d, grids_2d[label] = reg.reg2D(out_dir=GRID_DIR, n1=GRID_2D[0], n2=GRID_2D[1],
                                       plane=plane, value=value)
    print(f"  2D {label}: {len(df_2d):,} points in the fluid")

    tag = slice_name(plane, value)
    reg.save_plot_2D_reg(grids_2d[label], scalar="T", filename=f"reg2D_T_{tag}.png",
                         out_dir=GRID_DIR, clim=CLIM_T)
    reg.save_plot_2D_reg(grids_2d[label], scalar="U", filename=f"reg2D_U_{tag}.png",
                         out_dir=GRID_DIR, clim=CLIM_U)

if SHOW_INTERACTIVE:
    reg.plot_2D(grids_2d["symmetry plane"], scalar="T", clim=CLIM_T)

df_3d, grid_3d = reg.reg3D(*GRID_3D, out_dir=GRID_DIR)
print(f"  3D {'x'.join(map(str, GRID_3D))}: {len(df_3d):,} points in the fluid")

reg.save_plot_3D_reg(grid_3d, scalar="T", filename="reg3D_T.png", out_dir=GRID_DIR, clim=CLIM_T)
reg.save_plot_3D_reg(grid_3d, scalar="U", filename="reg3D_U.png", out_dir=GRID_DIR, clim=CLIM_U)

if SHOW_INTERACTIVE:
    reg.plot_reg_3D(grid_3d, scalar="T", clim=CLIM_T)


# =========================================================
# DONE
# =========================================================

print("\n===== DONE =====")
for top in (MESH_DIR, ANALYSIS_DIR):
    print(top)
    for folder, _, files in sorted(os.walk(top)):
        if files:
            print(f"  {os.path.relpath(folder, top):24s} {len(files)} files")
