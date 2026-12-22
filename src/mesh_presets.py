"""Mesh presets as seen from the host (Simulation.py and Manager.py).

The presets live in GeoMesh.py (DEFAULT_MESH_PRESET and MESH_PRESETS), which
runs inside SALOME and cannot be imported here. This module reads those two
literals with ast.literal_eval, so that a script naming an unknown preset fails
before SALOME starts, and so that the script can report what will be built.

Only the GeoMesh.py next to this file is read. SALOME runs its own installed
copy, so re-copy GeoMesh.py into SALOME's site-packages after changing presets.
"""
import ast
import re
from pathlib import Path

GEOMESH_PATH = Path(__file__).resolve().with_name("GeoMesh.py")

# Mesh() arguments that override a preset's global values.
GLOBAL_KEYS = ("m2DMaxSize", "m2DMinSize", "m3DMaxSize", "m3DMinSize", "fineness")

_cache = {}


def load(path=GEOMESH_PATH):
    """(MESH_PRESETS, DEFAULT_MESH_PRESET) as defined in GeoMesh.py.

    Returns None, after one warning, if they cannot be read; callers then skip
    the check and leave it to SALOME.
    """
    key = str(path)
    if key not in _cache:
        try:
            tree = ast.parse(Path(path).read_text(encoding="utf-8"))
            found = {}
            for node in tree.body:
                if (
                    isinstance(node, ast.Assign)
                    and len(node.targets) == 1
                    and isinstance(node.targets[0], ast.Name)
                    and node.targets[0].id in ("MESH_PRESETS", "DEFAULT_MESH_PRESET")
                ):
                    found[node.targets[0].id] = ast.literal_eval(node.value)
            _cache[key] = (found["MESH_PRESETS"], found["DEFAULT_MESH_PRESET"])
        except (OSError, SyntaxError, ValueError, KeyError) as exc:
            print(
                f"Warning: could not read the mesh presets from {path} ({exc!r}); "
                "the preset name will only be checked inside SALOME."
            )
            _cache[key] = None
    return _cache[key]


def preset_names():
    """Names of the presets defined in GeoMesh.py (empty if unreadable)."""
    loaded = load()
    return list(loaded[0]) if loaded else []


def resolve_preset(name, presets=None):
    """Canonical preset name; the same rule as GeoMesh.resolve_mesh_preset.

    Case, spaces, '-' and '_' are ignored, and 'tier1' ... 'tier4' select the
    tiers. Raises ValueError for an unknown name.
    """
    if presets is None:
        loaded = load()
        if loaded is None:
            return str(name)
        presets = loaded[0]
    key = re.sub(r"[\s_\-]", "", str(name)).lower()
    for preset_name, preset in presets.items():
        if key == preset_name:
            return preset_name
        if preset.get("tier") is not None and key == "tier" + str(preset["tier"]):
            return preset_name
    valid = ", ".join(repr(preset_name) for preset_name in presets)
    raise ValueError(f"Unknown mesh preset {name!r}. Valid presets: {valid} (or 'tier1' ... 'tier4').")


def check_mesh_call(args, kwargs, allow_sweep=False):
    """Check the preset of a recorded Mesh(room, preset, ...) call.

    The preset is kwargs["preset"] or the second positional argument; None
    means the default. Returns a short summary of what will be built (None if
    the presets could not be read) and raises ValueError for an unknown name.
    With allow_sweep (Manager), a list or tuple is a sweep and every element
    is checked.
    """
    loaded = load()
    if loaded is None:
        return None
    presets, default = loaded

    if "preset" in kwargs:
        value = kwargs["preset"]
    elif len(args) > 1:
        value = args[1]
    else:
        value = None

    if isinstance(value, (list, tuple)):
        if not allow_sweep:
            raise ValueError(
                f"Mesh preset must be a single name here, got {value!r}. "
                "A list of presets is a parameter sweep: use Manager."
            )
        names = [resolve_preset(default if item is None else item, presets) for item in value]
        summary = "Mesh presets (sweep): " + ", ".join(names)
    else:
        name = resolve_preset(default if value is None else value, presets)
        preset = presets[name]
        tier = f"tier {preset['tier']}" if preset.get("tier") is not None else "not a tier"
        if value is None:
            tier = "default, " + tier
        summary = f"Mesh preset: {name} ({tier}) - {preset['estimate']}"

    overrides = [f"{key}={kwargs[key]!r}" for key in GLOBAL_KEYS if key in kwargs]
    if overrides:
        summary += "\n  overrides: " + ", ".join(overrides)
    return summary
