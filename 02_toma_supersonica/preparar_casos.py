#!/usr/bin/env python3
"""Crea variantes reproducibles de la toma para OpenFOAM Foundation 10."""

import argparse
from math import sqrt
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
INLET_PRESSURE = 101325
INLET_TEMPERATURE = 288.15
MOLAR_MASS = 28.9652
GAS_CONSTANT = 8314.46261815324 / MOLAR_MASS
CP = 1004.675
GAMMA = CP / (CP - GAS_CONSTANT)
BACKFLOW_TEMPERATURE = INLET_TEMPERATURE * (1 + (GAMMA - 1) / 2 * 1.5**2)

MATRIX = {
    "M150_malla_media_Co020": (1.5, 1.5, 0.2, 10000),
    "M150_malla_gruesa_Co020": (1.5, 1, 0.2, 6000),
    "M150_malla_fina_Co020": (1.5, 2, 0.2, 10000),
    "M150_malla_media_Co010": (1.5, 1.5, 0.1, 16000),
    "M150_malla_media_Co040": (1.5, 1.5, 0.4, 9000),
    "M125_malla_media_Co020": (1.25, 1.5, 0.2, 12000),
    "M160_malla_media_Co020": (1.6, 1.5, 0.2, 10000),
}

DIMENSIONS = {
    "p": "[1 -1 -2 0 0 0 0]",
    "U": "[0 1 -1 0 0 0 0]",
    "T": "[0 0 0 1 0 0 0]",
}


def save(case, path, body):
    dest = case / path
    with dest.open("w", encoding="utf-8", newline="\n") as stream:
        stream.write(body.rstrip() + "\n")


def dictionary(case, path, body, klass="dictionary"):
    name = Path(path).name
    header = f"""FoamFile
{{
    version  2.0;
    format   ascii;
    class    {klass};
    object   {name};
}}
"""
    save(case, path, header + "\n" + body)


def field(case, name, inlet, motor, exterior):
    wall = "slip" if name == "U" else "zeroGradient"
    klass = "volVectorField" if name == "U" else "volScalarField"
    dictionary(case, f"0/{name}", f"""dimensions      {DIMENSIONS[name]};
internalField   uniform {inlet};

boundaryField
{{
    entrada
    {{
        type    fixedValue;
        value   uniform {inlet};
    }}
    salidaMotor
    {{
{motor}
    }}
    salidaExterior
    {{
{exterior}
    }}
    "(cono|carena|paredTunel)"
    {{
        type    {wall};
    }}
    "(azimutMenos|azimutMas)"
    {{
        type    wedge;
    }}
    eje
    {{
        type    empty;
    }}
}}
""", klass)


def boundary_fields(case, mach, pressure_motor):
    speed = mach * sqrt(GAMMA * GAS_CONSTANT * INLET_TEMPERATURE)
    field(case, "p", INLET_PRESSURE, f"""        type    fixedValue;
        value   uniform {pressure_motor:g};""", f"""        type    waveTransmissive;
        gamma   {GAMMA:.12g};
        value   uniform {INLET_PRESSURE};""")
    field(case, "U", f"({speed:.12g} 0 0)", f"""        type    pressureInletOutletVelocity;
        value   uniform ({speed:.12g} 0 0);""", "        type    zeroGradient;")
    field(case, "T", INLET_TEMPERATURE, f"""        type        inletOutlet;
        inletValue  uniform {BACKFLOW_TEMPERATURE:.12g};
        value       uniform {INLET_TEMPERATURE};""", "        type    zeroGradient;")


def mass_flow_functions():
    return "\n".join(f"""    caudal{label}
    {{
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        writeControl    timeStep;
        writeInterval   10;
        log             false;
        writeFields     false;
        regionType      patch;
        name            {patch};
        operation       sum;
        fields          (phi);
    }}
""" for label, patch in (("Entrada", "entrada"), ("Motor", "salidaMotor"),
                       ("Exterior", "salidaExterior")))


def control(case, courant, end_time, global_time):
    delta_t = "1e-8" if global_time else "1"
    write_control = "adjustableRunTime" if global_time else "timeStep"
    write_interval = "0.0005" if global_time else "100"
    dictionary(case, "system/controlDict", f"""application         rhoCentralFoam;
startFrom           startTime;
startTime           0;
stopAt              endTime;
endTime             {end_time:g};
deltaT              {delta_t};
writeControl        {write_control};
writeInterval       {write_interval};
purgeWrite          2;
writeFormat         ascii;
writePrecision      12;
writeCompression    off;
timeFormat          general;
timePrecision       12;
runTimeModifiable   true;
adjustTimeStep      yes;
maxCo               {courant:g};
maxDeltaT           1e-5;
rDeltaTSmoothingCoeff 0.2;

functions
{{
    Ma
    {{
        type            MachNo;
        libs            ("libfieldFunctionObjects.so");
        executeControl  writeTime;
        writeControl    writeTime;
    }}
{mass_flow_functions()}
}}
""")


def create_case(case, mach, refinement, courant, end_time, pressure_motor, global_time):
    case.mkdir(parents=True)
    for subdir in ("0", "constant", "system"):
        (case / subdir).mkdir()
    mesh = (ROOT / "blockMeshDict_original").read_text(encoding="ascii")

    def refine(block):
        axial, radial = (int(value) for value in block.groups()[1:])
        nx = int(axial * refinement + 0.5)
        nr = int(radial * refinement + 0.5)
        return f"{block[1]} ({nx} {nr} 1)"

    mesh, block_count = re.subn(r"(hex\s*\([^)]*\)(?:\s+conducto)?)\s*\((\d+) (\d+) 1\)", refine, mesh)
    if block_count != 14:
        raise ValueError(f"Se esperaban 14 bloques; se han encontrado {block_count}")
    save(case, "system/blockMeshDict", mesh)
    run_script = (ROOT / "Allrun.plantilla").read_text(encoding="utf-8-sig")
    save(case, "Allrun", run_script.replace("runApplication -o ", "runApplication "))
    (case / "Allrun").chmod(0o755)
    save(case, "toma.foam", "")
    boundary_fields(case, mach, pressure_motor)
    dictionary(case, "constant/physicalProperties", f"""thermoType
{{
    type            hePsiThermo;
    mixture         pureMixture;
    transport       const;
    thermo          hConst;
    equationOfState perfectGas;
    specie          specie;
    energy          sensibleInternalEnergy;
}}

mixture
{{
    specie
    {{
        molWeight   {MOLAR_MASS};
    }}
    thermodynamics
    {{
        Cp          {CP};
        Hf          0;
    }}
    transport
    {{
        mu          0;
        Pr          1;
    }}
}}
""")
    dictionary(case, "constant/momentumTransport", "simulationType laminar;")
    ddt = "Euler" if global_time else "localEuler"
    dictionary(case, "system/fvSchemes", """fluxScheme      Kurganov;

ddtSchemes
{
    default         TIME_SCHEME;
}
gradSchemes
{
    default         Gauss linear;
}
divSchemes
{
    default         none;
    div(tauMC)      Gauss linear;
}
laplacianSchemes
{
    default         Gauss linear corrected;
}
interpolationSchemes
{
    default         linear;
    reconstruct(rho) vanLeer;
    reconstruct(U)  vanLeerV;
    reconstruct(T)  vanLeer;
}
snGradSchemes
{
    default         corrected;
}
""".replace("TIME_SCHEME", ddt))
    dictionary(case, "system/fvSolution", """solvers
{
    "(rho|rhoU|rhoE)"
    {
        solver      diagonal;
    }
}
""")
    control(case, courant, end_time, global_time)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--destino", type=Path, default=ROOT / "casos")
    parser.add_argument("--fin", type=float, help="Tiempo fisico o iteracion final")
    parser.add_argument("--tiempo-global", action="store_true", help="Usa Euler con paso global")
    parser.add_argument("--presion-motor", type=float, default=285000)
    parser.add_argument("--caso", action="append", choices=MATRIX)
    args = parser.parse_args()
    if (args.fin is not None and args.fin <= 0) or args.presion_motor <= 0:
        parser.error("El tiempo final y la presion de salida deben ser positivos")
    cases = args.caso or MATRIX
    existing = [name for name in cases if (args.destino / name).exists()]
    if existing:
        parser.error(f"Ya existen los casos {', '.join(existing)}. Utiliza otro destino.")
    for name in cases:
        mach, refinement, courant, iterations = MATRIX[name]
        end_time = args.fin if args.fin is not None else (0.006 if args.tiempo_global else iterations)
        create_case(args.destino / name, mach, refinement, courant, end_time,
                    args.presion_motor, args.tiempo_global)


if __name__ == "__main__":
    main()
