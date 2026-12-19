#!/usr/bin/env python3
"""Comprueba el balance estacionario de H₂ del quemador a partir de campos ASCII.

Requiere Python 3 y NumPy. Los caudales usan normal saliente y se refieren al
quemador completo. La potencia se estima por ese balance y por el campo Qdot.
"""
import argparse
import csv
import math
from pathlib import Path
import re

import numpy as np


SPECIES = ("H2", "O2", "H2O", "N2")
PATCHES = ("fuel", "air", "outlet")
RU = 8314.46261815324
T_REF = 298.15
T_IN = 293.0
TIME_NAME = re.compile(r"[0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?")


def foam_text(path):
    return re.sub(r"/\*.*?\*/|//[^\n]*", "", path.read_text(encoding="ascii"), flags=re.S)


def foam_list(path):
    match = re.search(r"\}\s*(\d+)\s*\((.*?)\)\s*;?\s*\Z", foam_text(path), re.S)
    return int(match[1]), match[2]


def patch_entry(path, patch):
    return re.search(rf"\b{patch}\s*\{{([^{{}}]*)\}}", foam_text(path), re.S)[1]


def scalar_entry(text, name):
    return float(re.search(fr"\b{name}\s+([^;]+);", text)[1])


def patch_faces(boundary, name):
    entry = patch_entry(boundary, name)
    count = int(scalar_entry(entry, "nFaces"))
    start = int(scalar_entry(entry, "startFace"))
    return slice(start, start + count)


def scalar_field(path, count, patch=None):
    text = patch_entry(path, patch) if patch else foam_text(path)
    key = "value" if patch else "internalField"
    uniform = re.search(rf"\b{key}\s+uniform\s+([^;]*);", text)
    if uniform:
        return np.full(count, float(uniform[1]))
    match = re.search(rf"\b{key}\s+nonuniform\s+\S+\s+(\d+)\s*\((.*?)\)\s*;", text, re.S)
    if not match or int(match[1]) != count:
        raise ValueError(f"No se reconoce el campo escalar {path} (parche {patch}).")
    values = np.fromstring(match[2], sep=" ")
    if len(values) != count:
        raise ValueError(f"Número de elementos incorrecto en {path} (parche {patch}).")
    return values


def properties(thermo, name):
    entry = re.search(rf"^{name}\s*\{{(.+?)^\}}", thermo, re.S | re.M)[1]
    weight = scalar_entry(entry, "molWeight")
    coeffs = np.fromstring(re.search(r"lowCpCoeffs\s+\(([^)]*)\)", entry)[1], sep=" ")
    gas_constant = RU / weight
    cp = gas_constant * sum(c * T_IN**i for i, c in enumerate(coeffs[:5]))
    mu = scalar_entry(entry, "As") * math.sqrt(T_IN) / (1 + scalar_entry(entry, "Ts") / T_IN)
    kappa = mu * (1.32 * (cp - gas_constant) + 1.77 * gas_constant)
    h_form = RU * (coeffs[5] + sum(c * T_REF ** (i + 1) / (i + 1)
                                   for i, c in enumerate(coeffs[:5])))
    return weight, cp, mu, kappa, h_form


def mass_diffusion_coefficient(thermo, fractions):
    mass, cp, mu, conductivity, _ = thermo.T
    mole = fractions / mass
    mole /= mole.sum()
    mass_ratio = mass[np.newaxis, :] / mass[:, np.newaxis]
    mu_ratio = mu[:, np.newaxis] / mu[np.newaxis, :]
    phi_wilke = (1 + np.sqrt(mu_ratio * np.sqrt(mass_ratio))) ** 2 / np.sqrt(8 * (1 + 1 / mass_ratio))
    weights = mole / (phi_wilke @ mole)
    return (weights @ conductivity) / (fractions @ cp)


def result(case, time_name):
    mesh = case / "constant" / "polyMesh"
    boundary = mesh / "boundary"
    point_count, contents = foam_list(mesh / "points")
    points = np.fromstring(contents.translate(str.maketrans("()", "  ")), sep=" ").reshape(point_count, 3)
    _, contents = foam_list(mesh / "owner")
    owners = np.fromstring(contents, sep=" ", dtype=int)
    _, contents = foam_list(mesh / "faces")
    faces = [np.fromstring(indices, sep=" ", dtype=int)
             for indices in re.findall(r"\d+\s*\(([^()]*)\)", contents)]
    cell_count = int(owners.max()) + 1
    x_positions = np.unique(points[:, 0])
    dx_in = x_positions[1] - x_positions[0]
    dx_out = x_positions[-1] - x_positions[-2]
    off_axis = points[points[:, 1] > 0]
    sector = np.ptp(np.arctan2(off_axis[:, 2], off_axis[:, 1]))
    factor = 2 * math.pi / sector

    if time_name:
        snapshot = case / time_name
    else:
        snapshots = [item for item in case.iterdir() if item.is_dir()
                     and TIME_NAME.fullmatch(item.name) and (item / "phi").is_file()]
        snapshot = max(snapshots, key=lambda item: float(item.name))

    thermo = foam_text(case / "constant" / "thermo.GRI")
    thermo_values = np.array([properties(thermo, name) for name in SPECIES])
    h_h2, h_o2, h_h2o, _ = thermo_values[:, 4]
    lhv = (2 * h_h2 + h_o2 - 2 * h_h2o) / (2 * thermo_values[0, 0])
    pure_h2 = np.array([1.0, 0.0, 0.0, 0.0])
    air = np.array([scalar_field(case / "0" / name, 1, "air")[0] for name in SPECIES])

    cell_h2 = scalar_field(snapshot / "H2", cell_count)
    answer = {"caso": case.name, "t_s": float(snapshot.name), "sector_grados": math.degrees(sector),
              "calor_especifico_J_kg": lhv}
    for patch in PATCHES:
        ids = patch_faces(boundary, patch)
        areas = []
        for face in faces[ids]:
            y, z = points[face, 1:].T
            areas.append(abs(y @ np.roll(z, -1) - z @ np.roll(y, -1)) / 2)
        yi = scalar_field(snapshot / "H2", len(areas), patch)
        flux = scalar_field(snapshot / "phi", len(areas), patch)
        composition = pure_h2 if patch == "fuel" else air
        rho_d = mass_diffusion_coefficient(thermo_values, composition)
        # En las salidas efectivas de un inletOutlet, el gradiente normal es nulo.
        active = flux < 0 if patch == "outlet" else np.ones(len(areas), dtype=bool)
        distance = 0.5 * (dx_out if patch == "outlet" else dx_in)
        gradient = (yi - cell_h2[owners[ids]]) * active / distance
        diff = -rho_d * (gradient @ areas)
        answer[f"h2_{patch}_conv_kg_s"] = factor * (flux @ yi)
        answer[f"h2_{patch}_dif_kg_s"] = factor * diff

    wedge = patch_faces(boundary, "azimutMas")
    wedge_owners = owners[wedge]
    if not np.array_equal(np.sort(wedge_owners), np.arange(cell_count)):
        raise ValueError("Se esperaba una cara de azimutMas por celda.")
    volumes = []
    for face in faces[wedge]:
        vertices = points[face]
        r_squared = np.sum(vertices[:, 1:] ** 2, axis=1)
        volumes.append(0.5 * math.sin(sector) * np.ptp(r_squared) * np.ptp(vertices[:, 0]))
    qdot = scalar_field(snapshot / "Qdot", cell_count)
    heat_integral = factor * (qdot[wedge_owners] @ volumes)
    consumption = -sum(value for key, value in answer.items() if key.endswith("_kg_s"))
    power = consumption * lhv
    answer.update({
        "h2_consumo_balance_kg_s": consumption,
        "potencia_balance_H2_W": power,
        "potencia_Qdot_W": heat_integral,
        "diferencia_pct": 100 * (power - heat_integral) / heat_integral if heat_integral else None,
    })
    return answer


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("caso", type=Path, help="Carpeta de caso de OpenFOAM.")
    parser.add_argument("--tiempo", help="Carpeta de tiempo. Por defecto, último estado disponible.")
    parser.add_argument("--salida", type=Path, help="CSV de una fila. Por defecto, salida estándar.")
    args = parser.parse_args()
    row = result(args.caso, args.tiempo)
    if args.salida:
        with args.salida.open("w", newline="", encoding="utf-8") as file:
            csv_output = csv.DictWriter(file, fieldnames=row)
            csv_output.writeheader()
            csv_output.writerow(row)
    else:
        for key, value in row.items():
            print(f"{key}: {value}")


if __name__ == "__main__":
    main()
