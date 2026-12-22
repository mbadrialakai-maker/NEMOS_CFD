"""
04 - Parameter sweep: mesh refinement
=====================================

A mesh-independence study. Same room and same boundary conditions in all three
simulations; only the mesh preset changes, coarse to fine:

    SIM_0  "quick"     tier 4   ~1.2-2.0 M cells,  3-6 GB peak RAM
    SIM_1  "testing"   tier 3   ~3.5-5.5 M cells,  8-14 GB
    SIM_2  "accurate"  tier 2   ~7-11 M cells,    16-26 GB

"validation" (tier 1, 22-35 M cells, 45-80 GB) is left out on purpose: it does
not fit a 64 GB workstation. Add it to the list only on a larger machine.

Because the sweep list feeds the Mesh() call, the shared-mesh optimisation does
NOT apply here -- every SIM builds its own mesh in SALOME. This is the slowest
example in the repository.

Demonstrates : sweeping mesh presets
Runtime      : 3 meshes + 3 solver runs -- expect many hours
Produces     : cases/04_sweep_mesh/SIM_0 .. SIM_2
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import Manager as nemos

CASE_PATH = Path(__file__).resolve().parents[1] / "cases" / "04_sweep_mesh"

sim = nemos.Simulation(
	script_path=__file__,
	case_path=str(CASE_PATH),
	startTime=0,
	endTime=10,
	delta=0.1,
	writeInterval=10,
	parallel="Y",
    cores=4,
	turbulenceModel="kOmegaSST",
	T_internalField="uniform 300",
	p_internalField="uniform 101322",
	k_internalField="uniform 3.4e-4",
	omega_internalField="uniform 0.65"
)

a = nemos.Room(dx=3.0, dy=3.0, dz=3.0, T_Face=300, name = "Room")
b = nemos.Person_seated(x=2.025, z=1.5, theta=0, thickness=0.15, T_Face=305, name = "Person_1")
c = nemos.Person_seated(x=0.975, z=1.5, theta=180, thickness=0.15, T_Face=305, name = "Person_2")
d = nemos.Dip_type_01(x=2.025, y=1.0, z=1.5, V_Flow=1.2, T_Flow=293, name = "Dip_1")
e = nemos.Dip_type_01(x=0.975, y=1.2, z=1.5, V_Flow=-1.2, T_Flow=293, name = "Dip_2")
f = nemos.Table_circular(x=1.5, y=0.6, z=1.5, T_Face=300, name = "Table")
a.insert_ceiling_opening(x=0.5, z=2.5, d=0.1)
a.insert_ceiling_opening(x=2.5, z=0.5, d=0.1)
a.insert_ceiling_opening(x=0.5, z=0.5, d=0.1)
a.insert_ceiling_opening(x=2.5, z=2.5, d=0.1)
a.add([b, c, d, e, f])
a.add_box_volume(person=b, H_Tubo=1.2)
a.add_box_volume(person=c)
a.add_cilinder(dip=d)
a.add_cilinder(dip=e)

# --- Sweep parameter: one mesh preset per simulation, coarse to fine --------
# Single values can still override a preset in every SIM (e.g. fineness=4),
# and the globals can be swept too: m3DMaxSize=[...] next to the presets.
Mesh_Preset = ["quick", "testing", "accurate","validation"]

mesh = nemos.Mesh(a, preset=Mesh_Preset)
mesh.create_mesh(export=True)
#mesh.check_quality("AspectRatio", element_type="FACE", comparison=">", threshold=5)

scripts = sim.build_machine_script()
nemos.main(scripts)
