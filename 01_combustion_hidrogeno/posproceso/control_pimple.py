#!/usr/bin/env python3
"""Comprueba la señal de P y la continuidad en las continuaciones de la malla fina."""
import argparse
import re
from pathlib import Path

import numpy as np
from postprocesar import (ANNULUS, COLORS, format_axis, probe_data, read_control,
                          save, scalar_series, write_rows)
import matplotlib.pyplot as plt

HEADER = "t_s,Y_H2,T_K,Q_W,masa_cuna_kg,fuel_cuna_kg_s,air_cuna_kg_s,outlet_cuna_kg_s"


def extract(case, path):
    if not np.isclose(read_control(case, "maxCo"), 0.4):
        raise ValueError(f"{case}: se esperaba Co máximo 0,4")
    probe = probe_data(case)
    columns = [probe[:, 0], probe[:, 1], probe[:, 6]]
    for key in ("calorTotal", "masa", "caudalFuel", "caudalAir", "caudalOutlet"):
        record = scalar_series(case, key)
        if record is None or not np.array_equal(record[:, 0], probe[:, 0]):
            raise ValueError(f"{case}: revisar tiempos de {key}")
        columns.append(record[:, 1] * (ANNULUS if key == "calorTotal" else 1))
    np.savetxt(path, np.column_stack(columns), delimiter=",", header=HEADER, comments="")


def window(t, y, a, b):
    grid = np.r_[a, t[(t > a) & (t < b)], b]
    v = np.interp(grid, t, y)
    mean = np.trapezoid(v, grid) / (b - a)
    std = np.sqrt(np.trapezoid((v - mean)**2, grid) / (b - a))
    return mean, std, v.min(), v.max()


def summary(data, outer, a, b):
    t, y, temp, power, mass, fuel, air, outlet = data.T
    i, j = [int(np.argmin(abs(t - x))) for x in (a, b)]
    if not np.allclose(t[[i, j]], (a, b), rtol=0, atol=1e-8) or np.any(np.diff(t) <= 0):
        raise ValueError("Los extremos del intervalo deben coincidir con tiempos guardados.")
    row = dict(iteraciones_exteriores=outer, inicio_s=a, fin_s=b, pasos=j-i)
    for name, value in [("H2", y), ("T_K", temp), ("Q_W", power)]:
        # Qdot vale cero justo al reiniciar. La primera evaluación es la del primer paso.
        first = 1 if name == "Q_W" and power[0] == 0 else 0
        stats = window(t[first:], value[first:], max(a, t[first]), b)
        row.update({name + "_" + key: v for key, v in
                    zip(("media", "desv", "min", "max"), stats)})
    # Euler implícito evalúa el flujo en el extremo derecho de cada paso.
    dt = np.diff(t[i:j+1])
    incoming = -(fuel + air)[i+1:j+1] @ dt
    net = incoming - outlet[i+1:j+1] @ dt
    delta = mass[j] - mass[i]
    row.update(masa_admitida_kg=incoming, entrada_neta_kg=net,
               variacion_masa_kg=delta, error_rel_admision_pct=100*abs(delta-net)/incoming)
    rises = crossings_h2(data[i:j+1])
    row["primer_cruce_s"] = rises[0] if rises.size else None
    row["T_2p3_K"] = np.interp(2.3, t, temp)
    return row


def crossings_h2(data):
    t, y = data[:, :2].T
    k = np.flatnonzero((y[1:] >= 0.01) & (y[:-1] < 0.01))
    crossings = t[k] + (0.01-y[k])*(t[k+1]-t[k])/(y[k+1]-y[k])
    return crossings


def cycles(data):
    t, y = data[:, :2].T
    crossings = crossings_h2(data)
    result = []
    for a, b in zip(crossings, crossings[1:]):
        avg, std, low, high = window(t, y, a, b)
        result.append(dict(inicio_s=a, fin_s=b, periodo_s=b-a,
                           H2_media=avg, H2_desv=std, H2_min=low, H2_max=high))
    return result


def compare(series, output):
    fig, axes = plt.subplots(2, 1, figsize=(7.1, 4.1), sharex=True, layout="constrained")
    for n, data in enumerate(series, 1):
        t, y, temp = data[:, :3].T
        label = "Una iteración exterior" if n == 1 else "Dos iteraciones exteriores"
        for ax, signal in zip(axes, (y, temp)):
            ax.plot(t, signal, color=COLORS[n-1], lw=1.2, label=label)
    for ax, label in zip(axes, ("Y(H₂) en P", "T en P [K]")):
        ax.axvspan(2.2, 2.4, color="#e1eaf2", zorder=-1)
        ax.grid(axis="y", alpha=0.2)
        ax.set_ylabel(label)
        format_axis(ax)
    axes[-1].set(xlim=(2.2, 2.8), xlabel="Tiempo físico [s]")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, loc="outside upper center", ncol=2)
    save(fig, output / "control_pimple.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--casos", nargs=2, type=Path, metavar=("UNA", "DOS"))
    source.add_argument("--datos", type=Path, help="Carpeta con los dos CSV de cada paso")
    parser.add_argument("--salida", type=Path, required=True)
    args = parser.parse_args()
    args.salida.mkdir(exist_ok=True, parents=True)
    if args.casos:
        left, right = args.casos
        for item in ["constant/polyMesh/points", "constant/polyMesh/faces", "system/fvSchemes",
                     "constant/reactions", "constant/physicalProperties", "constant/thermo.GRI",
                     *["2.2/" + key for key in ("U", "p", "T", "H2", "O2", "H2O", "N2", "phi")]]:
            if (left / item).read_bytes() != (right / item).read_bytes():
                raise ValueError(f"Las continuaciones difieren en {item}")
    series = []
    for n in (1, 2):
        path = (args.datos or args.salida) / f"pasos_pimple_{n}.csv"
        if args.casos:
            case = args.casos[n-1]
            solution = (case / "system/fvSolution").read_text(encoding="utf-8")
            if not re.search(rf"nOuterCorrectors\s+{n}\s*;", solution):
                raise ValueError(f"{case}: se esperaban {n} iteraciones exteriores")
            extract(case, path)
        series.append(np.loadtxt(path, delimiter=",", skiprows=1))
    if not np.allclose(series[0][0, :3], series[1][0, :3], rtol=1e-8, atol=1e-12):
        raise ValueError("Revisar el estado inicial de la sonda en las dos continuaciones")
    rows = [summary(data, n, 2.2, 2.4) for n, data in enumerate(series, 1)]
    rows.append(summary(series[0], 1, 2.2, 2.8))
    write_rows(args.salida / "control_pimple.csv", rows)
    periods = cycles(series[0])
    if periods:
        write_rows(args.salida / "ciclos_fina.csv", periods)
    compare(series, args.salida)


if __name__ == "__main__":
    main()
