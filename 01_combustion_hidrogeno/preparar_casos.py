#!/usr/bin/env python3
"""Genera cinco variantes del quemador coaxial en OpenFOAM Foundation 10."""

import argparse
from math import cos, radians, sin
from pathlib import Path


ROOT = Path(__file__).resolve().parent
CASES = {
    "Caso1_dx3_dr1_Co04": (50, 5, 0.4, 5),
    "Caso2_dx15_dr05_Co04": (100, 10, 0.4, 5),
    "Caso3_dx075_dr025_Co04": (200, 20, 0.4, 0.3),
    "Caso4_dx15_dr05_Co08": (100, 10, 0.8, 5),
    "Caso5_dx15_dr05_Co02": (100, 10, 0.2, 2.2),
}
AXIAL_LENGTH = 150
RADII = (0, 5, 10, 30)
HALF_WEDGE_ANGLE = 2.5
SPECIES = ("H2", "O2", "H2O", "N2")
AIR = (0, 0.233, 0, 0.767)
ATMOSPHERIC_PRESSURE = 101325
INLET_TEMPERATURE = 293
INITIAL_TEMPERATURE = 2000


def save(case, path, text):
    with (case / path).open("w", encoding="utf-8", newline="\n") as stream:
        stream.write(text.rstrip() + "\n")


def dictionary(case, path, text, klass="dictionary"):
    name = Path(path).name
    header = f"""FoamFile
{{
    version  2.0;
    format   ascii;
    class    {klass};
    object   {name};
}}
"""
    save(case, path, header + "\n" + text)


def index_vertex(coords, vertex_ids, x, r, sign):
    coordinate = (x, r, sign if r else 0)
    if coordinate not in vertex_ids:
        vertex_ids[coordinate] = len(coords)
        theta = radians(HALF_WEDGE_ANGLE)
        coords.append((x, r * cos(theta), sign * r * sin(theta) if r else 0))
    return vertex_ids[coordinate]


def mesh(case, axial_cells, five_mm_cells):
    coords = []
    vertex_ids = {}
    patches = {
        "fuel": ("patch", []),
        "air": ("patch", []),
        "outlet": ("patch", []),
        "walls": ("wall", []),
        "azimutMenos": ("wedge", []),
        "azimutMas": ("wedge", []),
        "eje": ("empty", []),
    }
    blocks = []
    for band, (lo, hi) in enumerate(zip(RADII, RADII[1:])):
        a, b, c, d, e, f, g, h = [
            index_vertex(coords, vertex_ids, x, r, sign)
            for sign in (-1, 1)
            for x, r in ((0, lo), (AXIAL_LENGTH, lo), (AXIAL_LENGTH, hi), (0, hi))
        ]
        nr = (hi - lo) * five_mm_cells // 5
        blocks.append(f"    hex ({a} {b} {c} {d} {e} {f} {g} {h}) "
                      f"({axial_cells} {nr} 1) simpleGrading (1 1 1)")
        patches[("fuel", "walls", "air")[band]][1].append((a, e, h, d))
        patches["outlet"][1].append((b, c, g, f))
        patches["azimutMenos"][1].append((a, d, c, b))
        patches["azimutMas"][1].append((e, f, g, h))
        if band == 0:
            patches["eje"][1].append((a, b, f, e))
        if band == len(RADII) - 2:
            patches["walls"][1].append((d, h, g, c))

    vertices = "\n".join(f"    ({x:.12g} {y:.12g} {z:.12g})" for x, y, z in coords)
    patch_defs = []
    for name, (patch_type, faces) in patches.items():
        face_defs = "\n".join("            (" + " ".join(map(str, face)) + ")" for face in faces)
        patch_defs.append(f"""    {name}
    {{
        type {patch_type};
        faces
        (
{face_defs}
        );
    }}""")
    dictionary(case, "system/blockMeshDict", f"""scale 0.001;

vertices
(
{vertices}
);

blocks
(
{chr(10).join(blocks)}
);

boundary
(
{chr(10).join(patch_defs)}
);
""")


def field(case, name, dimensions, initial, fuel, air, outlet, wall="type zeroGradient;"):
    klass = "volVectorField" if name == "U" else "volScalarField"
    patches = {
        "fuel": fuel,
        "air": air,
        "outlet": outlet,
        "walls": wall,
        "azimutMenos": "type wedge;",
        "azimutMas": "type wedge;",
        "eje": "type empty;",
    }
    boundary_lines = "\n".join(f"    {patch}\n    {{\n        {body}\n    }}"
                               for patch, body in patches.items())
    dictionary(case, f"0/{name}", f"""dimensions      {dimensions};
internalField   uniform {initial};

boundaryField
{{
{boundary_lines}
}}
""", klass)


def fixed_value(value):
    return f"type fixedValue;\n        value uniform {value};"


def inlet_outlet(value):
    return f"type inletOutlet;\n        inletValue uniform {value};\n        value uniform {value};"


def initial_fields(case):
    field(case, "U", "[0 1 -1 0 0 0 0]", "(0 0 0)", fixed_value("(0.4 0 0)"),
          fixed_value("(0.1 0 0)"),
          "type pressureInletOutletVelocity;\n        value uniform (0 0 0);", "type noSlip;")
    field(case, "p", "[1 -1 -2 0 0 0 0]", ATMOSPHERIC_PRESSURE, "type zeroGradient;",
          "type zeroGradient;", fixed_value(ATMOSPHERIC_PRESSURE))
    field(case, "T", "[0 0 0 1 0 0 0]", INITIAL_TEMPERATURE, fixed_value(INLET_TEMPERATURE),
          fixed_value(INLET_TEMPERATURE), inlet_outlet(INLET_TEMPERATURE))
    for name, ambient in zip(SPECIES, AIR):
        field(case, name, "[0 0 0 0 0 0 0]", int(name == "N2"), fixed_value(int(name == "H2")),
              fixed_value(ambient), inlet_outlet(ambient))


def physics(case):
    dictionary(case, "constant/physicalProperties", """thermoType
{
    type            hePsiThermo;
    mixture         coefficientWilkeMultiComponentMixture;
    transport       sutherland;
    thermo          janaf;
    equationOfState perfectGas;
    specie          specie;
    energy          sensibleEnthalpy;
}

defaultSpecie N2;
#include "thermo.GRI"
""")
    save(case, "constant/thermo.GRI", (ROOT / "thermo.GRI").read_text(encoding="utf-8"))
    dictionary(case, "constant/momentumTransport", "simulationType laminar;")
    dictionary(case, "constant/thermophysicalTransport", """laminar
{
    model unityLewisFourier;
}
""")
    dictionary(case, "constant/combustionProperties", "combustionModel laminar;")
    dictionary(case, "constant/chemistryProperties", """chemistryType
{
    solver EulerImplicit;
}

chemistry on;
initialChemicalTimeStep 1e-7;

EulerImplicitCoeffs
{
    cTauChem 1;
}

#include "reactions"
""")
    save(case, "constant/reactions", """reactions
{
    hydrogenGlobal
    {
        type      irreversibleArrhenius;
        reaction  "2H2 + O2 = 2H2O";
        A         1.4e13;
        beta      0;
        Ta        12995;
    }
}
""")


def discretization(case):
    dictionary(case, "system/fvSchemes", """ddtSchemes
{
    default Euler;
}

gradSchemes
{
    default Gauss linear;
}

divSchemes
{
    default none;
    div(phi,U) Gauss limitedLinearV 1;
    div(phi,Yi_h) Gauss limitedLinear 1;
    div(phi,K) Gauss limitedLinear 1;
    div(phid,p) Gauss limitedLinear 1;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}

laplacianSchemes
{
    default Gauss linear orthogonal;
}

interpolationSchemes
{
    default linear;
}

snGradSchemes
{
    default orthogonal;
}
""")
    dictionary(case, "system/fvSolution", """solvers
{
    "rho.*"
    {
        solver diagonal;
    }

    p
    {
        solver GAMG;
        smoother DICGaussSeidel;
        tolerance 1e-6;
        relTol 0.05;
    }

    pFinal
    {
        $p;
        relTol 0;
    }

    "(U|h)"
    {
        solver smoothSolver;
        smoother symGaussSeidel;
        tolerance 1e-8;
        relTol 0.05;
    }

    "(U|h)Final"
    {
        solver smoothSolver;
        smoother symGaussSeidel;
        tolerance 1e-8;
        relTol 0;
    }

    "Yi.*"
    {
        solver smoothSolver;
        smoother symGaussSeidel;
        tolerance 1e-9;
        relTol 0;
    }
}

PIMPLE
{
    momentumPredictor yes;
    nOuterCorrectors 1;
    nCorrectors 2;
    nNonOrthogonalCorrectors 0;
}
""")


def flux_monitor(patch):
    return f"""    caudal{patch.capitalize()}
    {{
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        writeControl    timeStep;
        writeInterval   5;
        log             false;
        writeFields     false;
        regionType      patch;
        name            {patch};
        operation       sum;
        fields          (phi);
    }}
"""


def control(case, courant, end_time):
    monitors = "\n".join(flux_monitor(name) for name in ("fuel", "air", "outlet"))
    dictionary(case, "system/controlDict", f"""application         reactingFoam;
startFrom           startTime;
startTime           0;
stopAt              endTime;
endTime             {end_time:g};
deltaT              1e-6;
writeControl        adjustableRunTime;
writeInterval       0.1;
purgeWrite          3;
writeFormat         ascii;
writePrecision      12;
writeCompression    off;
timeFormat          general;
timePrecision       12;
runTimeModifiable   true;
adjustTimeStep      yes;
maxCo               {courant:g};
maxDeltaT           0.02;

functions
{{
    probes
    {{
        type                probes;
        libs                ("libsampling.so");
        writeControl        timeStep;
        writeInterval       5;
        probeLocations      ((0.05 0.004875 0));
        fixedLocations      true;
        interpolationScheme cellPoint;
        fields              (p U T H2 O2 H2O N2);
    }}

    residuals
    {{
        type            residuals;
        libs            ("libutilityFunctionObjects.so");
        writeControl    timeStep;
        writeInterval   1;
        fields          (p U h H2 O2 H2O);
    }}

    Qdot
    {{
        type            Qdot;
        libs            ("libcombustionModels.so");
        executeControl  timeStep;
        executeInterval 5;
        writeControl    writeTime;
    }}

    calorTotal
    {{
        type            volFieldValue;
        libs            ("libfieldFunctionObjects.so");
        writeControl    timeStep;
        writeInterval   5;
        log             false;
        writeFields     false;
        regionType      all;
        operation       volIntegrate;
        fields          (Qdot);
    }}

{monitors}
}}
""")


def create_case(case, axial_cells, five_mm_cells, courant, end_time):
    case.mkdir(parents=True)
    for folder in ("0", "constant", "system"):
        (case / folder).mkdir()
    mesh(case, axial_cells, five_mm_cells)
    initial_fields(case)
    physics(case)
    discretization(case)
    control(case, courant, end_time)
    template = (ROOT / "Allrun.plantilla").read_text(encoding="utf-8-sig")
    save(case, "Allrun", template.replace("runApplication -o ", "runApplication "))
    (case / "Allrun").chmod(0o755)
    save(case, "quemador.foam", "")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--destino", type=Path, default=ROOT / "casos")
    parser.add_argument("--caso", action="append", choices=CASES)
    parser.add_argument("--fin", type=float)
    args = parser.parse_args()
    if args.fin is not None and args.fin <= 0:
        parser.error("El tiempo final debe ser positivo.")
    names = args.caso or CASES
    existing = [name for name in names if (args.destino / name).exists()]
    if existing:
        parser.error("Elija un destino nuevo para " + ", ".join(existing))
    for name in names:
        axial_cells, five_mm_cells, courant, end_time = CASES[name]
        create_case(args.destino / name, axial_cells, five_mm_cells, courant,
                    end_time if args.fin is None else args.fin)


if __name__ == "__main__":
    main()
