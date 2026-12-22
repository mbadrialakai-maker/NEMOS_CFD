"""k-omega SST profile ("kOmegaSST"): Menter's SST plus the model-review fixes.

Built from the reviewed base case (NEMOS_CFD_Model_Review.pdf, findings F1-F11)
for buoyantSimpleFoam in OpenFOAM v2312. Besides the turbulence model, this
profile also carries the review's other fixes, so a kOmegaSST case differs from
a kEpsilon case in more than the turbulence model:

  F1   real air properties at 300 K (thermophysicalProperties)
  F2   openings: uniform p_rgh, p calculated, defined backflow temperature
  F3   kOmegaSST with omegaWallFunction, nutUSpaldingWallFunction and wallDist
  F4   second-order bounded schemes for U and h (k and omega first order,
       limited gradients), non-orthogonal correction
  F5   buoyancyTurbSource (in compressible solvers it adds G_b to k only)
  F7   inlet k from 5% intensity and omega from a 5 mm mixing length; inlet
       velocity normal to the diffuser face
  F8   initial k and omega near equilibrium (nu_t/nu ~ 32)
  F10  temperature guard widened to 250-350 K
  F11  monitors: yPlus, wallHeatFlux, fieldMinMax, outlet flow, probes

Writes
  constant/  g, thermophysicalProperties, turbulenceProperties (model kOmegaSST)
  system/    controlDict, fvOptions, fvSchemes, fvSolution
  0/         U alphat omega k nut p p_rgh T

Deliberate differences from the uploaded base files:
  - one entry per patch rather than regex groups such as "Person.*", because
    patch names come from each object's free-form name=;
  - wall and inlet values come from T_Face / T_Flow / V_Flow, not fixed numbers;
  - inlet U is surfaceNormalFixedValue driven by V_Flow: flowRateInletVelocity
    needs a flow rate, and NEMOS diffusers are given a speed;
  - alphat uses compressible::alphatJayatillekeWallFunction, the v2312 name;
  - turbulenceProperties uses the `model` keyword (RASModel is a legacy alias);
  - the probes function object is named `probes`, which is what
    examples/07_analysis_full.py reads.
"""
import re

from .base import TurbulenceModel, foam_file


# --- constant/ ---------------------------------------------------------------
_G = """\
dimensions      [0 1 -2 0 0 0 0];
value           (0 -9.81 0);
"""

_THERMOPHYSICAL_PROPERTIES = """\
thermoType
{
    type            heRhoThermo;
    mixture         pureMixture;
    transport       const;
    thermo          hConst;
    equationOfState Boussinesq;
    specie          specie;
    energy          sensibleEnthalpy;
}

// Real air properties at 300 K, 1 atm (Incropera Table A.4 - Finding F1)
mixture
{
    specie
    {
        molWeight   28.96;
    }
    equationOfState
    {
        rho0        1.161;
        T0          300;
        beta        3.33e-03;
    }
    thermodynamics
    {
        Cp          1007;
        Hf          0;
    }
    transport
    {
        mu          1.846e-05;
        Pr          0.707;
    }
}
"""

_TURBULENCE_PROPERTIES = """\
simulationType  RAS;

RAS
{
    model           kOmegaSST;

    turbulence      on;

    printCoeffs     on;
}
"""

# --- system/ (decomposeParDict is model-independent: see Simulation.py) ------
# Run control comes from the Simulation(...) call. The values are substituted
# through these tokens, not a regex: a regex on `writeInterval` would also hit
# the function objects' own writeInterval entries.
_CONTROL_DICT = """\
application     buoyantSimpleFoam;

startFrom       latestTime;

startTime       @START_TIME@;

stopAt          endTime;

// With deltaT = 1, endTime is the exact iteration count (Finding F11)
endTime         @END_TIME@;

deltaT          @DELTA_T@;

writeControl    timeStep;

writeInterval   @WRITE_INTERVAL@;

purgeWrite      0;

writeFormat     ascii;

writePrecision  6;

writeCompression off;

timeFormat      general;

timePrecision   6;

runTimeModifiable true;

// Convergence and quality monitors (Finding F11)
functions
{
    yPlus1
    {
        type            yPlus;
        libs            (fieldFunctionObjects);
        writeControl    writeTime;
    }

    qWall
    {
        type            wallHeatFlux;
        libs            (fieldFunctionObjects);
        writeControl    writeTime;
    }

    minMax
    {
        type            fieldMinMax;
        libs            (fieldFunctionObjects);
        writeControl    timeStep;
        writeInterval   50;
        fields          (T U k omega);
    }

    outFlow
    {
        type            surfaceFieldValue;
        libs            (fieldFunctionObjects);
        writeControl    timeStep;
        writeInterval   50;
        regionType      patch;
        name            outlet;
        operation       sum;
        fields          (phi);
        writeFields     false;
    }

    // Probes at ankle (0.1 m), seated head (1.1 m), and standing head (1.7 m)
    // height, at x = z = 1.5 m. Move them if that point is not representative
    // of your room (a probe inside a solid is skipped with a warning).
    probes
    {
        type            probes;
        libs            (sampling);
        writeControl    timeStep;
        writeInterval   50;
        fields          (T U k);
        probeLocations
        (
            (1.5 0.1 1.5)
            (1.5 1.1 1.5)
            (1.5 1.7 1.5)
        );
    }
}
"""

_FV_OPTIONS = """\
// Buoyancy production/destruction of turbulence (Finding F5). In compressible
// solvers such as buoyantSimpleFoam, OpenFOAM v2312 applies this source to the
// k equation only (Devolder et al. 2018); omega gets no direct source.
buoyancyTurbSource1
{
    type            buoyancyTurbSource;
    active          true;
    selectionMode   all;
    rho             rho;
}

// Widened temperature guard (Finding F10)
// Verify with fieldMinMax that no cells are clamped at convergence.
limitT
{
    type            limitTemperature;
    active          true;
    selectionMode   all;
    min             250;
    max             350;
}

// Velocity damping guard (Finding F10)
velocityDamping
{
    type            velocityDampingConstraint;
    active          true;
    selectionMode   all;
    UMax            10;
}
"""

_FV_SCHEMES = """\
ddtSchemes
{
    default         steadyState;
}

gradSchemes
{
    default         Gauss linear;
    grad(U)         cellLimited Gauss linear 1;
    grad(k)         cellLimited Gauss linear 1;
    grad(omega)     cellLimited Gauss linear 1;
}

// Second-order bounded schemes for U and h (Finding F4). k and omega are
// first order: next to the diffusers omega jumps from ~7e4 (wall function on
// sub-millimetre prisms) to ~1 within a few cells, limitedLinear drove it
// negative there in the first iteration, and the clipped cells then blew up.
divSchemes
{
    default         none;

    div(phi,U)      bounded Gauss linearUpwind grad(U);
    div(phi,h)      bounded Gauss limitedLinear 1;
    div(phi,K)      bounded Gauss limitedLinear 1;
    div(phi,k)      bounded Gauss upwind;
    div(phi,omega)  bounded Gauss upwind;

    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}

// Non-orthogonal correction for tetrahedral/prism meshes (Finding F4)
laplacianSchemes
{
    default         Gauss linear limited corrected 0.33;
}

interpolationSchemes
{
    default         linear;
}

snGradSchemes
{
    default         limited corrected 0.33;
}

// Required by kOmegaSST (Finding F3)
wallDist
{
    method          meshWave;
}
"""

_FV_SOLUTION = """\
solvers
{
    p_rgh
    {
        solver          GAMG;
        smoother        GaussSeidel;
        tolerance       1e-8;
        relTol          0.01;
    }

    "(U|h|k|omega)"
    {
        solver          PBiCGStab;
        preconditioner  DILU;
        tolerance       1e-7;
        relTol          0.1;
    }
}

SIMPLE
{
    momentumPredictor           no;
    nNonOrthogonalCorrectors    1;

    residualControl
    {
        p_rgh           1e-5;
        U               1e-5;
        h               1e-5;
        "(k|omega)"     1e-5;
    }
}

relaxationFactors
{
    fields
    {
        p_rgh           0.7;
    }
    equations
    {
        U               0.3;
        h               0.3;
        k               0.7;
        omega           0.7;
    }
}
"""


# --- 0/: boundary conditions -------------------------------------------------
def _bc(*pairs):
    """Body of one patch entry: aligned `keyword value;` lines."""
    return "\n".join(f"        {key:<15} {value};" for key, value in pairs)


def _num(value):
    """Plain number for a dictionary entry: 304.0 -> '304', -1.2 -> '-1.2'."""
    return format(float(value), ".10g")


_ZERO_GRADIENT = _bc(("type", "zeroGradient"))

# Patch-type conditions that do not depend on per-object values. T (walls,
# inlets, outlet) and U on inlets are built in KOmegaSST.boundary_condition().
_CONDITIONS = {
    "U": {
        "wall": (("type", "noSlip"),),
        "outlet": (("type", "pressureInletOutletVelocity"), ("value", "$internalField")),
    },
    "alphat": {
        "wall": (
            ("type", "compressible::alphatJayatillekeWallFunction"),
            ("Prt", "0.85"),
            ("value", "uniform 0"),
        ),
        "inlet": (("type", "calculated"), ("value", "uniform 0")),
        "outlet": (("type", "calculated"), ("value", "uniform 0")),
    },
    "omega": {
        "wall": (("type", "omegaWallFunction"), ("value", "$internalField")),
        "inlet": (
            ("type", "turbulentMixingLengthFrequencyInlet"),
            ("mixingLength", "0.005"),
            ("value", "$internalField"),
        ),
        "outlet": (
            ("type", "inletOutlet"),
            ("inletValue", "$internalField"),
            ("value", "$internalField"),
        ),
    },
    "k": {
        "wall": (("type", "kqRWallFunction"), ("value", "$internalField")),
        "inlet": (
            ("type", "turbulentIntensityKineticEnergyInlet"),
            ("intensity", "0.05"),
            ("value", "$internalField"),
        ),
        "outlet": (
            ("type", "inletOutlet"),
            ("inletValue", "$internalField"),
            ("value", "$internalField"),
        ),
    },
    "nut": {
        "wall": (("type", "nutUSpaldingWallFunction"), ("value", "uniform 0")),
        "inlet": (("type", "calculated"), ("value", "uniform 0")),
        "outlet": (("type", "calculated"), ("value", "uniform 0")),
    },
    "p": {
        "wall": (("type", "calculated"), ("value", "$internalField")),
        "inlet": (("type", "calculated"), ("value", "$internalField")),
        "outlet": (("type", "calculated"), ("value", "$internalField")),
    },
    "p_rgh": {
        "wall": (("type", "fixedFluxPressure"), ("value", "$internalField")),
        "inlet": (("type", "fixedFluxPressure"), ("value", "$internalField")),
        "outlet": (("type", "fixedValue"), ("value", "uniform 101325")),
    },
}

# Comments written into the field files. The internalField note only appears
# when the default value is used, since it describes that value.
_INTERNAL_NOTES = {
    "k": "Derived from U_room ~ 0.15 m/s, I ~ 10% (Finding F8)",
    "omega": "Consistent with k0 = 3.4e-4, L = 0.05 m (nu_t/nu ~ 32, Finding F8)",
}
_BOUNDARY_NOTES = {
    "U": (
        "Inlets: V_Flow applied normal to the diffuser face, independent of its",
        "orientation; negative = into the room (Finding F7)",
    ),
    "nut": ("Walls: continuous wall function valid at any y+ (Finding F3)",),
    "omega": (
        "Walls: blended viscous/log-law wall function for y+ ~ 1-5 (Finding F3)",
        "Inlets: mixing length ~ 0.07 * Dh for a 7 cm diffuser (Findings F3, F7)",
    ),
    "k": ("Inlets: tied to the diffuser velocity via the intensity (Finding F7)",),
    "p_rgh": ("Outlet: uniform p_rgh is hydrostatic at any opening height (Finding F2)",),
    "T": ("Outlet: air flowing back in through the openings enters at the room T_Face (Finding F2)",),
}

_VECTOR_RE = re.compile(r"\(\s*(\S+)\s+(\S+)\s+(\S+)\s*\)")


def _inlet_normal_speed(ctx):
    """Signed speed normal to an inlet face, in m/s (negative = into the room).

    V_Flow when the diffuser gives one, otherwise the y-component of the global
    fallback velocity (fields.U.value), which k-epsilon applies along y; -1
    if that cannot be read.
    """
    if ctx.inlet_v_flow is not None:
        return ctx.inlet_v_flow
    text = str(ctx.inlet_u_fallback or "")
    match = _VECTOR_RE.search(text)
    candidate = match.group(2) if match else text.replace("uniform", "").strip()
    try:
        return float(candidate)
    except ValueError:
        return -1.0


class KOmegaSST(TurbulenceModel):
    """Menter k-omega SST (Menter 1994), OpenFOAM `kOmegaSST`."""

    name = "kOmegaSST"
    dissipation_field = "omega"
    default_fields = {"k": "uniform 3.4e-4", "omega": "uniform 0.65"}

    def constant_files(self):
        return {
            "g": foam_file("uniformDimensionedVectorField", "g", _G, location="constant"),
            "thermophysicalProperties": foam_file(
                "dictionary", "thermophysicalProperties", _THERMOPHYSICAL_PROPERTIES, location="constant"
            ),
            "turbulenceProperties": foam_file(
                "dictionary", "turbulenceProperties", _TURBULENCE_PROPERTIES, location="constant"
            ),
        }

    def system_files(self, start_time, end_time, delta_t, write_interval):
        control = _CONTROL_DICT
        for token, value in (
            ("@START_TIME@", start_time),
            ("@END_TIME@", end_time),
            ("@DELTA_T@", delta_t),
            ("@WRITE_INTERVAL@", write_interval),
        ):
            control = control.replace(token, str(value))
        return {
            "controlDict": foam_file("dictionary", "controlDict", control, location="system"),
            "fvOptions": foam_file("dictionary", "fvOptions", _FV_OPTIONS, location="system"),
            "fvSchemes": foam_file("dictionary", "fvSchemes", _FV_SCHEMES, location="system"),
            "fvSolution": foam_file("dictionary", "fvSolution", _FV_SOLUTION, location="system"),
        }

    def fields_config(self, fields_cfg):
        return {
            "U": {
                "class": "volVectorField",
                "dimensions": "[0 1 -1 0 0 0 0]",
                "internalField": "uniform (0 0 0)",
            },
            "alphat": {
                "class": "volScalarField",
                "dimensions": "[1 -1 -1 0 0 0 0]",
                "internalField": "uniform 0",
            },
            "omega": {
                "class": "volScalarField",
                "dimensions": "[0 0 -1 0 0 0 0]",
                "internalField": self.internal_field(fields_cfg, "omega", 0.65),
            },
            "k": {
                "class": "volScalarField",
                "dimensions": "[0 2 -2 0 0 0 0]",
                "internalField": self.internal_field(fields_cfg, "k", 3.4e-4),
            },
            "nut": {
                "class": "volScalarField",
                "dimensions": "[0 2 -1 0 0 0 0]",
                "internalField": "uniform 0",
            },
            "p": {
                "class": "volScalarField",
                "dimensions": "[1 -1 -2 0 0 0 0]",
                "internalField": self.internal_field(fields_cfg, "p", 101325),
            },
            "p_rgh": {
                "class": "volScalarField",
                "dimensions": "[1 -1 -2 0 0 0 0]",
                "internalField": "uniform 101325",
            },
            # T last: fields_ready() takes 0/T as proof that every field was written.
            "T": {
                "class": "volScalarField",
                "dimensions": "[0 0 0 1 0 0 0]",
                "internalField": self.internal_field(fields_cfg, "T", 300),
            },
        }

    def boundary_condition(self, field_name, ctx):
        if field_name == "T":
            if ctx.patch_type == "wall":
                if ctx.wall_temperature is None:
                    # Dip body without T_Face: adiabatic.
                    return _ZERO_GRADIENT
                return _bc(("type", "fixedValue"), ("value", f"uniform {_num(ctx.wall_temperature)}"))
            if ctx.patch_type == "inlet":
                return _bc(("type", "fixedValue"), ("value", f"uniform {_num(ctx.inlet_temperature)}"))
            if ctx.patch_type == "outlet":
                return _bc(
                    ("type", "inletOutlet"),
                    ("inletValue", f"uniform {_num(ctx.backflow_temperature)}"),
                    ("value", "$internalField"),
                )
            return _ZERO_GRADIENT
        if field_name == "U" and ctx.patch_type == "inlet":
            return _bc(
                ("type", "surfaceNormalFixedValue"),
                ("refValue", f"uniform {_num(_inlet_normal_speed(ctx))}"),
            )
        pairs = _CONDITIONS.get(field_name, {}).get(ctx.patch_type)
        return _bc(*pairs) if pairs else _ZERO_GRADIENT

    def render_field_file(self, field_name, config, entries):
        lines = [f"dimensions      {config['dimensions']};", ""]
        note = _INTERNAL_NOTES.get(field_name)
        if note and config["internalField"] == self.default_fields.get(field_name):
            lines.append(f"// {note}")
        lines += [f"internalField   {config['internalField']};", "", "boundaryField", "{"]
        notes = _BOUNDARY_NOTES.get(field_name, ())
        if notes:
            lines += [f"    // {text}" for text in notes] + [""]
        blocks = [f"    {patch_name}\n    {{\n{cond}\n    }}" for patch_name, cond in entries]
        body = "\n".join(lines) + "\n" + "\n\n".join(blocks) + "\n}\n"
        return foam_file(config["class"], field_name, body)
