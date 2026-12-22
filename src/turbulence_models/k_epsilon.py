"""Standard k-epsilon profile ("kEpsilon"): the case NEMOS has always written.

Every template in this module was moved verbatim from Simulation.py, so a
kEpsilon case is byte-for-byte the case NEMOS wrote before turbulence models
became selectable. Do not reformat the strings: the indentation inside the
triple quotes, odd as it looks, is part of the generated files.

Writes
  constant/  g, thermophysicalProperties, turbulenceProperties (model kEpsilon)
  system/    controlDict, fvOptions, fvSchemes, fvSolution
  0/         U alphat epsilon k nut p p_rgh T

Model: standard high-Reynolds k-epsilon with log-law wall functions
(nutkWallFunction, epsilonWallFunction, kqRWallFunction,
compressible::alphatJayatillekeWallFunction) and first-order upwind
convection.
"""
import re

from .base import TurbulenceModel


# --- constant/ ---------------------------------------------------------------
_CONSTANT_FILES = {
    "g": """/*--------------------------------*- C++ -*----------------------------------*\\
    | =========                 |                                                 |
    | \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
    |  \\\\    /   O peration     | Version:  v2312                                 |
    |   \\\\  /    A nd           | Website:  www.openfoam.com                      |
    |    \\\\/     M anipulation  |                                                 |
    \\*---------------------------------------------------------------------------*/
    FoamFile
    {
        version     2.0;\
        format      ascii;
        class       uniformDimensionedVectorField;
        object      g;
    }
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    dimensions      [0 1 -2 0 0 0 0];
    value           (0 -9.81 0);


    // ************************************************************************* //
    """,
    "thermophysicalProperties": """/*--------------------------------*- C++ -*----------------------------------*\\
    | =========                 |                                                 |
    | \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
    |  \\\\    /   O peration     | Version:  v2312                                 |
    |   \\\\  /    A nd           | Website:  www.openfoam.com                      |
    |    \\\\/     M anipulation  |                                                 |
    \\*---------------------------------------------------------------------------*/
    FoamFile
    {
        version     2.0;
        format      ascii;
        class       dictionary;
        object      thermophysicalProperties;
    }
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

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

    mixture
    {
        specie
        {
            molWeight       28.9;
        }
        equationOfState
        {
            rho0            1;
            T0              300;
            beta            3e-03;
        }
        thermodynamics
        {
            Cp              1040;
            Hf              0;
        }
        transport
        {
            mu              1e-05;
            Pr              0.7;
        }
    }


    // ************************************************************************* //
    """,
    "turbulenceProperties": """/*--------------------------------*- C++ -*----------------------------------*\\
    | =========                 |                                                 |
    | \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
    |  \\\\    /   O peration     | Version:  v2312                                 |
    |   \\\\  /    A nd           | Website:  www.openfoam.com                      |
    |    \\\\/     M anipulation  |                                                 |
    \\*---------------------------------------------------------------------------*/
    FoamFile
    {
        version     2.0;
        format      ascii;
        class       dictionary;
        object      turbulenceProperties;
    }
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    simulationType RAS;

    RAS
    {
        model      kEpsilon;
    }


    // ************************************************************************* //
    """
}

# --- system/ (decomposeParDict is model-independent: see Simulation.py) ------
_SYSTEM_FILES = {
    "controlDict": """/*--------------------------------*- C++ -*----------------------------------*\\
    | =========                 |                                                 |
    | \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
    |  \\\\    /   O peration     | Version:  v2312                                 |
    |   \\\\  /    A nd           | Website:  www.openfoam.com                      |
    |    \\\\/     M anipulation  |                                                 |
    \\*---------------------------------------------------------------------------*/
    FoamFile
    {
        version     2.0;
        format      ascii;
        class       dictionary;
        object      controlDict;
    }
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    application     buoyantSimpleFoam;

    startFrom       latestTime;

    startTime       0;

    stopAt          endTime;

    endTime         3500;

    deltaT          0.1;

    writeControl    timeStep;

    writeInterval   200;

    purgeWrite      0;

    writeFormat     ascii;

    writePrecision  8;

    writeCompression off;

    timeFormat      general;

    timePrecision   6;

    runTimeModifiable false;


    // ************************************************************************* //
    """,
    "fvOptions": """/*--------------------------------*- C++ -*----------------------------------*\\
    | =========                 |                                                 |
    | \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
    |  \\\\    /   O peration     | Version:  v2312                                 |
    |   \\\\  /    A nd           | Website:  www.openfoam.com                      |
    |    \\\\/     M anipulation  |                                                 |
    \\*---------------------------------------------------------------------------*/
    FoamFile
    {
        version     2.0;
        format      ascii;
        class       dictionary;
        object      fvOptions;
    }
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    limitTAir
    {
        type       limitTemperature;
        min        280;
        max        310;
        selectionMode all;
        active      yes;
    }

    dampVelocity
    {
        type        velocityDampingConstraint;
        active      yes;

        velocityDampingConstraintCoeffs
        {
            selectionMode all;
            UMax 10;
        }
    }


    // ************************************************************************* //
    """,
    "fvSchemes": """/*--------------------------------*- C++ -*----------------------------------*\\
    | =========                 |                                                 |
    | \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
    |  \\\\    /   O peration     | Version:  v2312                                 |
    |   \\\\  /    A nd           | Website:  www.openfoam.com                      |
    |    \\\\/     M anipulation  |                                                 |
    \\*---------------------------------------------------------------------------*/
    FoamFile
    {
        version     2.0;
        format      ascii;
        class       dictionary;
        object      fvSchemes;
    }
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    ddtSchemes
    {
        default         steadyState;
    }

    gradSchemes
    {
        default         Gauss linear;
    }

    divSchemes
    {
        default         none;

        div(phi,U)      bounded Gauss upwind;
        div(phi,h)      bounded Gauss upwind;

        div(phi,k)      bounded Gauss upwind;
        div(phi,epsilon) bounded Gauss upwind;
        div(phi,K)      bounded Gauss upwind;

        div(phi,Ekp)    bounded Gauss linear;

        div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;

        div(phi,age)    bounded Gauss upwind;
    }

    laplacianSchemes
    {
        default         Gauss linear orthogonal;
    }

    interpolationSchemes
    {
        default         linear;
    }

    snGradSchemes
    {
        default         orthogonal;
    }


    // ************************************************************************* //
    """,
    "fvSolution": """/*--------------------------------*- C++ -*----------------------------------*\\
    | =========                 |                                                 |
    | \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
    |  \\\\    /   O peration     | Version:  v2312                                 |
    |   \\\\  /    A nd           | Website:  www.openfoam.com                      |
    |    \\\\/     M anipulation  |                                                 |
    \\*---------------------------------------------------------------------------*/
    FoamFile
    {
        version     2.0;
        format      ascii;
        class       dictionary;
        object      fvSolution;
    }
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    solvers
    {
        p_rgh
        {
            solver          GAMG;
            smoother        GaussSeidel;
            tolerance       1e-8;
            relTol          0.01;
        }

        "(U|h|k|epsilon)"
        {
            solver          PBiCGStab;
            preconditioner  DILU;
            tolerance       1e-7;
            relTol          0.1;
        }

        age
        {
            $U;
            relTol          0.001;
        }
    }

    SIMPLE
    {
        momentumPredictor false;
        nNonOrthogonalCorrectors 0;

        residualControl
        {
            p_rgh           1e-6;
            U               1e-6;
            h               1e-6;
            "(k|epsilon)"   1e-6;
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
            "(k|epsilon|R)" 0.7;
            age             1;
        }
    }


    // ************************************************************************* //
    """,
}

# --- 0/: boundary condition per field and patch type ------------------------
# T on walls and inlets and U on inlets depend on each object's T_Face, T_Flow
# and V_Flow, so KEpsilon.boundary_condition() builds those per patch.
_ZERO_GRADIENT = """        type            zeroGradient;"""

_FIELD_CONDITIONS = {
    'U': {
        'wall': """        type            noSlip;""",
        'inlet': """        type            fixedValue;
                value           uniform (0 -1 0);""",
        'outlet': """        type            pressureInletOutletVelocity;
                value           $internalField;""",
    },
    'alphat': {
        'wall': """        type            compressible::alphatJayatillekeWallFunction;
                Prt             0.85;
                value           $internalField;""",
        'inlet': """        type            calculated;
                value           $internalField;""",
        'outlet': """        type            calculated;
                value           $internalField;""",
    },
    'epsilon': {
        'wall': """        type            epsilonWallFunction;
                value           $internalField;""",
        'inlet': """        type            turbulentMixingLengthDissipationRateInlet;
                mixingLength    0.0168;
                value           $internalField;""",
        'outlet': """        type            inletOutlet;
                inletValue      $internalField;""",
    },
    'k': {
        'wall': """        type            kqRWallFunction;
                value           $internalField;""",
        'inlet': """        type            fixedValue;
                value           uniform 0.00375;""",
        'outlet': """        type            inletOutlet;
                inletValue      $internalField;""",
    },
    'nut': {
        'wall': """        type            nutkWallFunction;
                value           $internalField;""",
        'inlet': """        type            calculated;
                value           $internalField;""",
        'outlet': """        type            calculated;
                value           $internalField;""",
    },
    'p': {
        'wall': """        type            calculated;
                value           $internalField;""",
        'inlet': """        type            calculated;
                value           $internalField;""",
        'outlet': """        type            fixedValue;
                value           $internalField;""",
    },
    'p_rgh': {
        'wall': """        type            fixedFluxPressure;
                value           $internalField;""",
        'inlet': """        type            fixedFluxPressure;
                value           $internalField;""",
        'outlet': """        type            prghPressure;
                p               $internalField;
                value           $internalField;""",
    },
    'T': {
        # Walls and inlets are built per patch in boundary_condition() from
        # T_Face / T_Flow; only 'outlet' is read from this table.
        'inlet': """        type            fixedValue;
                value           uniform 293;""",
        'outlet': """        type            zeroGradient;""",
    }
}


class KEpsilon(TurbulenceModel):
    """Standard k-epsilon (Launder & Spalding 1974), OpenFOAM `kEpsilon`."""

    name = "kEpsilon"
    dissipation_field = "epsilon"
    default_fields = {"k": "uniform 0.001", "epsilon": "uniform 1e-5"}

    def constant_files(self):
        return dict(_CONSTANT_FILES)

    def system_files(self, start_time, end_time, delta_t, write_interval):
        arquivos_system = dict(_SYSTEM_FILES)

        # Parametriza apenas os comandos solicitados, mantendo o restante intacto.
        control_text = arquivos_system.get("controlDict", "")
        control_text = re.sub(
            r"(?m)^(\s*startTime\s+).*(;\s*)$",
            r"\g<1>" + str(start_time) + r"\g<2>",
            control_text,
        )
        control_text = re.sub(
            r"(?m)^(\s*endTime\s+).*(;\s*)$",
            r"\g<1>" + str(end_time) + r"\g<2>",
            control_text,
        )
        control_text = re.sub(
            r"(?m)^(\s*deltaT\s+).*(;\s*)$",
            r"\g<1>" + str(delta_t) + r"\g<2>",
            control_text,
        )
        control_text = re.sub(
            r"(?m)^(\s*writeInterval\s+).*(;\s*)$",
            r"\g<1>" + str(write_interval) + r"\g<2>",
            control_text,
        )
        arquivos_system["controlDict"] = control_text
        return arquivos_system

    def fields_config(self, fields_cfg):
        t_internal = self.internal_field(fields_cfg, "T", 300)
        p_internal = self.internal_field(fields_cfg, "p", 101325)
        k_internal = self.internal_field(fields_cfg, "k", 0.001)
        eps_internal = self.internal_field(fields_cfg, "epsilon", 1e-5)

        return {
            'U': {
                'class': 'volVectorField',
                'dimensions': '[0 1 -1 0 0 0 0]',
                'internalField': 'uniform (0 0 0)',
            },
            'alphat': {
                'class': 'volScalarField',
                'dimensions': '[1 -1 -1 0 0 0 0]',
                'internalField': 'uniform 0',
            },
            'epsilon': {
                'class': 'volScalarField',
                'dimensions': '[0 2 -3 0 0 0 0]',
                'internalField': eps_internal,
            },
            'k': {
                'class': 'volScalarField',
                'dimensions': '[0 2 -2 0 0 0 0]',
                'internalField': k_internal,
            },
            'nut': {
                'class': 'volScalarField',
                'dimensions': '[0 2 -1 0 0 0 0]',
                'internalField': 'uniform 0',
            },
            'p': {
                'class': 'volScalarField',
                'dimensions': '[1 -1 -2 0 0 0 0]',
                'internalField': p_internal,
            },
            'p_rgh': {
                'class': 'volScalarField',
                'dimensions': '[1 -1 -2 0 0 0 0]',
                'internalField': 'uniform 101325',
            },
            'T': {
                'class': 'volScalarField',
                'dimensions': '[0 0 0 1 0 0 0]',
                'internalField': t_internal,
            },
        }

    def boundary_condition(self, field_name, ctx):
        if field_name == 'T':
            if ctx.patch_type == 'inlet':
                return f"""        type            fixedValue;
            value           uniform {ctx.inlet_temperature};"""
            if ctx.patch_type == 'wall':
                if ctx.wall_temperature is None:
                    # Dip body without T_Face: adiabatic.
                    return _ZERO_GRADIENT
                return f"""        type            fixedValue;
            value           uniform {ctx.wall_temperature};"""
        elif field_name == 'U' and ctx.patch_type == 'inlet':
            if ctx.inlet_v_flow is not None:
                value_str = f"uniform (0 {ctx.inlet_v_flow} 0)"
            else:
                value_str = ctx.inlet_u_fallback
            return f"""        type            fixedValue;
                value           {value_str};"""
        return _FIELD_CONDITIONS.get(field_name, {}).get(ctx.patch_type, _ZERO_GRADIENT)

    def render_field_file(self, field_name, config, entries):
        header = f"""/*--------------------------------*- C++ -*----------------------------------*\\
    | =========                 |                                                 |
    | \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
    |  \\\\    /   O peration     | Version:  v2312                                 |
    |   \\\\  /    A nd           | Website:  www.openfoam.com                      |
    |    \\\\/     M anipulation  |                                                 |
    \\*---------------------------------------------------------------------------*/
    FoamFile
    {{
        version     2.0;
        format      ascii;
        class       {config['class']};
        object      {field_name};
    }}
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    dimensions      {config['dimensions']};

    internalField   {config['internalField']};

    boundaryField
    {{\n"""

        body = ""
        for patch_name, cond in entries:
            body += f"    {patch_name}\n    {{\n{cond}\n    }}\n"

        footer = """}


    // ************************************************************************* //
    """
        return header + body + footer
