#!/usr/bin/env python3
"""Compara el caso 3 y su continuación con menor Courant en la misma malla."""

import argparse
import re
from pathlib import Path

import numpy as np

from postprocesar import (
    ANNULUS, COLORS, SPECIES, field, foam_text, format_axis, mesh_geometry, probe_data,
    read_control, save, scalar_series, snapshots, write_rows,
)

import matplotlib.pyplot as plt


def verify_restart(original, control, restart):
    time = f"{restart:g}"
    paths = [
        "constant/polyMesh/points", "constant/polyMesh/faces", "constant/polyMesh/owner",
        "constant/polyMesh/neighbour", "constant/polyMesh/boundary",
        "constant/physicalProperties", "constant/chemistryProperties",
        "constant/combustionProperties", "constant/thermo.GRI", "constant/reactions",
        "constant/thermophysicalTransport", "constant/momentumTransport",
        "system/fvSchemes", "system/fvSolution",
        *(f"{time}/{name}" for name in ("U", "p", "T", "H2", "O2", "H2O", "N2", "phi", "uniform/time")),
    ]
    for path in paths:
        if (original / path).read_bytes() != (control / path).read_bytes():
            raise ValueError(f"El archivo {path} debe ser el mismo en ambos casos.")


def describe(data, start, end):
    t, y = data.T
    step = np.median(np.diff(t[-30:]))
    if start < t[0] or end - t[-1] > 2 * step:
        raise ValueError(f"La serie no cubre el intervalo {start:g}–{end:g} s.")
    grid = np.r_[start, t[(t > start) & (t < end)], end]
    samples = np.interp(grid, t, y)
    mean = np.trapezoid(samples, grid) / (end - start)
    deviation = np.sqrt(np.trapezoid((samples - mean) ** 2, grid) / (end - start))
    return mean, samples.min(), samples.max(), deviation


def power_restarts(case):
    return {float(file.parent.name) for file in
            (case / "postProcessing" / "calorTotal").glob("*/volFieldValue.dat")
            if float(file.parent.name) > 0}


def collect(case, start, end):
    if end > float(snapshots(case)[-1].name) + 1e-8:
        raise ValueError(f"{case}: no se ha guardado aún el estado a {end:g} s.")
    probe = probe_data(case)
    power = scalar_series(case, "calorTotal") * (1, ANNULUS)
    initialization = np.isin(power[:, 0], sorted(power_restarts(case))) & (power[:, 1] == 0)
    measures = {
        "H2": probe[:, [0, 1]], "T_K": probe[:, [0, 6]], "U_m_s": probe[:, [0, 5]],
        "Q_W": power[~initialization],
    }
    record = {"caso": case.name, "Co_max": read_control(case, "maxCo"), "t_ini_s": start, "t_fin_s": end}
    for label, series in measures.items():
        record.update({f"{label}_{name}": val for name, val in zip(
            ("media", "min", "max", "desv"), describe(series, start, end))})
    inlet, air, outlet = [describe(scalar_series(case, name), start, end)[0] for name in
                         ("caudalFuel", "caudalAir", "caudalOutlet")]
    record["balance_masa_pct"] = 100 * (inlet + air + outlet) / abs(inlet + air)
    return record, measures


def write_control_monitors(case, restart, output):
    monitors = [dict(scalar_series(case, name)) for name in
                ("caudalFuel", "caudalAir", "caudalOutlet", "calorTotal")]
    times = sorted(t for t in set.intersection(*(set(data) for data in monitors)) if t >= restart)
    starts = power_restarts(case)
    rows = [[t, *(ANNULUS * data[t] for data in monitors),
             int(t in starts and monitors[-1][t] == 0)] for t in times]
    np.savetxt(output, rows, delimiter=",", comments="",
               header="t_s,fuel_kg_s,air_kg_s,outlet_kg_s,Q_W,Q_inicio_reinicio")


def check_stored_mass(case, output):
    # La retícula meridional de este quemador es ortogonal en x y r.
    polygons, cells = mesh_geometry(case)
    sector = 2 * np.pi / ANNULUS
    volumes = np.array([0.5 * np.sin(sector) * np.ptp(p[:, 0]) * np.ptp(p[:, 1] ** 2) * 1e-9
                        for p in polygons])
    thermo = foam_text(case / "constant" / "thermo.GRI")
    weights = [float(re.search(rf"\b{name}\s*\{{.*?molWeight\s+([^;]+);", thermo, re.S)[1])
               for name in SPECIES]
    before, last = snapshots(case)[-3::2]
    masses = []
    for time in (before, last):
        rmix = 8314.46261815324 * sum(field(time / name, len(cells))[:, 0][cells] / weight
                                     for name, weight in zip(SPECIES, weights))
        p = field(time / "p", len(cells))[:, 0][cells]
        t = field(time / "T", len(cells))[:, 0][cells]
        masses.append((p / (rmix * t)) @ volumes)
    a, b = map(float, (before.name, last.name))
    incoming = -(b - a) * sum(describe(scalar_series(case, name), a, b)[0] for name in
                              ("caudalFuel", "caudalAir", "caudalOutlet"))
    write_rows(output, [{"t_ini_s": a, "t_fin_s": b, "m_cuna_ini_kg": masses[0],
                         "m_cuna_fin_kg": masses[1], "delta_m_cuna_kg": masses[1] - masses[0],
                         "flujo_neto_integrado_entrante_cuna_kg": incoming}])


def plot(records, signals, restart, output):
    fig, axes = plt.subplots(3, 1, figsize=(7.1, 5.3), sharex=True, layout="constrained")
    start, end = records[0]["t_ini_s"], records[1]["t_fin_s"]
    for ax, field, label in zip(axes, ("H2", "T_K", "Q_W"),
                               ("Y(H₂) en P", "T en P [K]", "Potencia química [W]")):
        for i, series in enumerate(signals):
            time, value = series[field].T
            visible = (time >= start) & (time <= restart) if i == 0 else (time >= restart) & (time <= end)
            legend = f"Co {records[i]['Co_max']:.2f}".replace(".", ",")
            ax.plot(time[visible], value[visible], lw=1.0, color=COLORS[i], label=legend)
            ax.axvspan(records[i]["t_ini_s"], records[i]["t_fin_s"], color=COLORS[i], alpha=0.07, zorder=-1)
        ax.axvline(restart, ls=":", lw=0.9, color="0.35")
        ax.set_ylabel(label)
        ax.grid(axis="y", alpha=0.18)
        format_axis(ax)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, loc="outside upper center", ncol=2)
    axes[-1].set(xlabel="Tiempo físico [s]", xlim=(start, end))
    save(fig, output / "fina_courant_comparacion.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("control", type=Path)
    parser.add_argument("--reinicio", type=float, default=2.2)
    parser.add_argument("--ventana-original", type=float, nargs=2, default=(1.24, 2.2))
    parser.add_argument("--ventana-control", type=float, nargs=2, default=(2.5, 2.9))
    parser.add_argument("--salida", type=Path, required=True)
    args = parser.parse_args()
    a, b = args.ventana_original
    c, d = args.ventana_control
    if not 0 <= a < b <= args.reinicio <= c < d:
        parser.error("Las ventanas deben quedar antes y después del reinicio.")
    verify_restart(args.original, args.control, args.reinicio)
    rows_and_signals = [collect(args.original, a, b), collect(args.control, c, d)]
    rows, signals = zip(*rows_and_signals)
    args.salida.mkdir(parents=True, exist_ok=True)
    write_rows(args.salida / "fina_courant_metricas.csv", rows)
    probe = probe_data(args.control)
    probe = probe[probe[:, 0] >= args.reinicio]
    np.savetxt(args.salida / "fina_courant_sonda_control.csv", probe, delimiter=",",
               header="t_s,H2,O2,H2O,N2,U_mag_m_s,T_K,Ux_m_s,Uy_m_s,Uz_m_s", comments="")
    write_control_monitors(args.control, args.reinicio, args.salida / "fina_courant_monitores_control.csv")
    check_stored_mass(args.control, args.salida / "fina_courant_comprobacion_masa.csv")
    plot(rows, signals, args.reinicio, args.salida)


if __name__ == "__main__":
    main()
