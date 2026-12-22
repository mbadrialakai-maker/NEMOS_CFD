"""Interface and shared helpers of the turbulence model profiles.

A profile owns every OpenFOAM file whose content depends on the turbulence
model:

  constant/  g, thermophysicalProperties, turbulenceProperties
  system/    controlDict, fvOptions, fvSchemes, fvSolution
  0/         the field files and their boundary conditions

Simulation.py keeps what does not depend on the model: the case folders,
decomposeParDict, caso.foam, the classification of patches (wall / inlet /
outlet) and the per-object values (T_Face, T_Flow, V_Flow). BoundaryManager
resolves those values for each patch into a PatchContext, and the profile
turns that into boundary-condition text.
"""
from dataclasses import dataclass
from typing import Optional


@dataclass
class PatchContext:
    """Values the library has resolved for one patch of constant/polyMesh/boundary.

    Only the entries that apply to the patch type are filled in; the rest stay None.
    """

    name: str
    # Patch type as written in constant/polyMesh/boundary: wall | inlet | outlet | patch.
    patch_type: str
    # What the patch belongs to: wall (room envelope) | person | table | dip |
    # inlet | outlet, or None when the name matches no object.
    semantic: Optional[str] = None
    # Walls: fixed surface temperature in K, or None for an adiabatic surface
    # (a diffuser body without T_Face).
    wall_temperature: Optional[float] = None
    # Inlets: supply air temperature in K (T_Flow).
    inlet_temperature: Optional[float] = None
    # Inlets: V_Flow in m/s, signed (negative blows into the room for the current
    # diffusers), or None when the diffuser gives no V_Flow.
    inlet_v_flow: Optional[float] = None
    # Inlets: the global fallback velocity (fields.U.value) as an OpenFOAM vector,
    # e.g. "uniform (0 -1 0)"; used when inlet_v_flow is None.
    inlet_u_fallback: Optional[str] = None
    # Outlets: temperature in K of air that flows back in through an opening.
    backflow_temperature: Optional[float] = None


_BANNER = (
    "/*--------------------------------*- C++ -*----------------------------------*\\\n"
    "| =========                 |                                                 |\n"
    "| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |\n"
    "|  \\\\    /   O peration     | Version:  v2312                                 |\n"
    "|   \\\\  /    A nd           | Website:  www.openfoam.com                      |\n"
    "|    \\\\/     M anipulation  |                                                 |\n"
    "\\*---------------------------------------------------------------------------*/\n"
)
_SEPARATOR = "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n"
_FOOTER = "// ************************************************************************* //\n"


def foam_file(foam_class, foam_object, body, location=None) -> str:
    """A complete OpenFOAM file in the standard layout.

    Banner, FoamFile header, `body` (leading/trailing blank lines are trimmed)
    and the closing rule.
    """
    header = [
        "FoamFile",
        "{",
        "    version     2.0;",
        "    format      ascii;",
        f"    class       {foam_class};",
    ]
    if location:
        header.append(f'    location    "{location}";')
    header += [f"    object      {foam_object};", "}"]
    return (
        _BANNER
        + "\n".join(header) + "\n"
        + _SEPARATOR + "\n"
        + body.strip("\n") + "\n\n"
        + _FOOTER
    )


def uniform_scalar(value, fallback) -> str:
    """internalField text: a number becomes 'uniform <n>', a string is kept as typed."""
    if value is None:
        return f"uniform {fallback}"
    if isinstance(value, (int, float)):
        return f"uniform {value}"
    s = str(value).strip()
    if not s:
        return f"uniform {fallback}"
    return s


class TurbulenceModel:
    """Base class of a turbulence model profile.

    Subclasses set the class attributes and implement the five methods below.
    Register a new subclass in turbulence_models/__init__.py.
    """

    #: OpenFOAM RAS model name, also the value users pass as turbulenceModel=.
    name = None
    #: The field that distinguishes this model's 0/ folder ("epsilon", "omega").
    #: The case guard uses it to detect a 0/ written for another model.
    dissipation_field = None
    #: Default internalField of the turbulence fields this model solves.
    default_fields = {}

    def constant_files(self) -> dict:
        """{file name: content} for constant/."""
        raise NotImplementedError

    def system_files(self, start_time, end_time, delta_t, write_interval) -> dict:
        """{file name: content} for system/, except decomposeParDict."""
        raise NotImplementedError

    def fields_config(self, fields_cfg) -> dict:
        """Ordered {field: {class, dimensions, internalField}} for 0/.

        Keep T last: OpenFOAMCase.fields_ready() treats 0/T as the sign that
        every field was written.
        """
        raise NotImplementedError

    def boundary_condition(self, field_name, ctx) -> str:
        """Body of one patch entry (the lines between its braces)."""
        raise NotImplementedError

    def render_field_file(self, field_name, config, entries) -> str:
        """Whole 0/<field_name> file. `entries` is a list of (patch name, body)."""
        raise NotImplementedError

    def internal_field(self, fields_cfg, field_name, fallback) -> str:
        """internalField of a field: the user's value, else this model's default."""
        field_cfg = (fields_cfg or {}).get(field_name) or {}
        value = field_cfg.get("internalField")
        if value is None:
            value = self.default_fields.get(field_name)
        return uniform_scalar(value, fallback)
