"""Turbulence model profiles: the model-dependent OpenFOAM files of a NEMOS case.

One module per model, each writing the complete set of files that depend on
the turbulence model (see base.py for what that covers):

  k_omega_sst.py  kOmegaSST  Menter k-omega SST with the model-review fixes F1-F11 (default)
  k_epsilon.py    kEpsilon   standard k-epsilon, the original NEMOS case

Users pick one with Simulation(..., turbulenceModel="kOmegaSST").

To add a model: subclass base.TurbulenceModel in a new module and add an
instance to _MODELS below.
"""
import re

from .base import PatchContext, TurbulenceModel, foam_file, uniform_scalar
from .k_epsilon import KEpsilon
from .k_omega_sst import KOmegaSST

__all__ = [
    "DEFAULT_MODEL",
    "KEpsilon",
    "KOmegaSST",
    "PatchContext",
    "TurbulenceModel",
    "available_models",
    "dissipation_fields",
    "foam_file",
    "get_model",
    "resolve_model_name",
    "uniform_scalar",
]

DEFAULT_MODEL = KOmegaSST.name

_MODELS = {model.name: model for model in (KOmegaSST(), KEpsilon())}


def _key(name):
    """Spelling-insensitive key: 'k-omega SST', 'k_omega_sst' -> 'komegasst'."""
    return re.sub(r"[\s_\-]", "", name).lower()


_LOOKUP = {_key(name): name for name in _MODELS}


def available_models():
    """Canonical names of the selectable models, default first."""
    return list(_MODELS)


def dissipation_fields():
    """The model-specific 0/ fields ('epsilon', 'omega', ...)."""
    return {model.dissipation_field for model in _MODELS.values()}


def resolve_model_name(raw=None):
    """Canonical model name for a user value.

    Case, '-', '_' and spaces are ignored ('k-omega-SST' -> 'kOmegaSST').
    None or an empty string selects the default, kOmegaSST. (State files saved
    before the option existed are kEpsilon cases: Simulation.load_state says so
    explicitly instead of relying on this default.)
    """
    valid = ", ".join(repr(name) for name in _MODELS)
    if raw is None or (isinstance(raw, str) and not raw.strip()):
        return DEFAULT_MODEL
    if not isinstance(raw, str):
        raise ValueError(
            f"turbulenceModel must be a string, one of {valid}; got {raw!r}. "
            "A parameter sweep cannot vary the turbulence model."
        )
    name = _LOOKUP.get(_key(raw))
    if name is None:
        raise ValueError(f"turbulenceModel must be one of {valid}; got {raw!r}")
    return name


def get_model(name_or_config=None):
    """The profile for a model name, or for a simulation_config dict.

    With a dict, reads turbulenceProperties.model; a missing section or name
    selects the default, kOmegaSST.
    """
    if isinstance(name_or_config, dict):
        section = name_or_config.get("turbulenceProperties")
        name_or_config = section.get("model") if isinstance(section, dict) else None
    return _MODELS[resolve_model_name(name_or_config)]
