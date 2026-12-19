#!/usr/bin/env python3
"""Reconstruye las figuras y las tablas del quemador desde las corridas de OpenFOAM 10."""

import argparse
import csv
import re
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.ticker import FuncFormatter


SPECIES = ("H2", "O2", "H2O", "N2")
SPECIES_LABELS = ("H₂", "O₂", "H₂O", "N₂")
PROBE_FIELDS = (*SPECIES, "U", "T")
NUMBER = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
COLORS = ("#1b5285", "#a04629", "#087b73", "#785798", "#b58a30")
DX_DR_MM = {1: (3, 1), 2: (1.5, 0.5), 3: (0.75, 0.25), 4: (1.5, 0.5), 5: (1.5, 0.5)}
OUTLET_PRESSURE = 101325
P_MM = (50, 4.875)
ANNULUS = 360 / 5
GLOBALS = ("caudalFuel", "caudalAir", "caudalOutlet", "calorTotal")

plt.rcParams.update({
    "font.size": 10, "axes.labelsize": 10, "axes.titlesize": 11,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.unicode_minus": False, "savefig.dpi": 270,
})


def foam_text(path):
    source = path.read_text(encoding="ascii")
    return re.sub(r"/\*.*?\*/|//[^\n]*", "", source, flags=re.S)


def foam_list(path):
    match = re.search(r"\}\s*(\d+)\s*\(\s*(.*?)\s*\)\s*;?\s*\Z", foam_text(path), re.S)
    if not match:
        raise ValueError(f"No se reconoce la lista ASCII de {path}")
    return int(match[1]), match[2]


def mesh_geometry(case):
    mesh = case / "constant" / "polyMesh"
    n_points, point_data = foam_list(mesh / "points")
    points = 1000 * np.fromstring(point_data.replace("(", " ").replace(")", " "), sep=" ").reshape(n_points, 3)
    _, owner_data = foam_list(mesh / "owner")
    owners = np.fromstring(owner_data, dtype=int, sep=" ")
    _, face_data = foam_list(mesh / "faces")
    faces = [np.fromstring(indices, dtype=int, sep=" ")
             for indices in re.findall(r"\d+\s*\(([^()]*)\)", face_data)]
    boundary = foam_text(mesh / "boundary")
    wedge = re.search(r"\{([^{}]*\btype\s+wedge;[^{}]*)\}", boundary)[1]
    n_faces = int(re.search(r"\bnFaces\s+(\d+);", wedge)[1])
    start = int(re.search(r"\bstartFace\s+(\d+);", wedge)[1])
    section = [points[face] for face in faces[start:start + n_faces]]
    meridian = [np.column_stack((face[:, 0], np.linalg.norm(face[:, 1:], axis=1))) for face in section]
    cells = owners[start:start + n_faces]
    if not np.array_equal(np.sort(cells), np.arange(np.max(owners) + 1)):
        raise ValueError(f"{case}: se esperaba una cara de cuña por celda")
    return meridian, cells


def field(path, count, components=1):
    data = foam_text(path)
    uniform = re.search(r"\binternalField\s+uniform\s+([^;]*);", data)
    if uniform:
        values = np.fromstring(uniform[1].strip().strip("()"), sep=" ")
        return np.tile(values, (count, 1)).reshape(count, components)
    match = re.search(r"\binternalField\s+nonuniform\s+\S+\s+(\d+)\s*\((.*?)\n\s*\)\s*;", data, re.S)
    if not match or int(match[1]) != count:
        raise ValueError(f"Campo interno no reconocido en {path}")
    return np.fromstring(match[2].replace("(", " ").replace(")", " "), sep=" ").reshape(count, components)


def snapshots(case):
    times = (p for p in case.iterdir() if p.is_dir() and re.fullmatch(NUMBER, p.name))
    return sorted((p for p in times if all((p / f).is_file() for f in (*PROBE_FIELDS, "p"))),
                  key=lambda p: float(p.name))


def scalar_series(case, name):
    # surfaceFieldValue y volFieldValue guardan cada reinicio bajo su tiempo de inicio.
    output = case / "postProcessing" / name
    records = {}
    for path in sorted(output.glob("*/*FieldValue.dat"), key=lambda p: float(p.parent.name)):
        data = np.loadtxt(path, comments="#", ndmin=2)
        if data.shape[1] == 2:
            records.update(dict(data))
    if not records:
        return None
    return np.array(sorted(records.items()))


def probe_data(case):
    groups = {}
    for path in (case / "postProcessing").glob("*/*/H2"):
        if all((path.parent / f).is_file() for f in PROBE_FIELDS):
            groups.setdefault(path.parent.parent, []).append(path.parent)
    if len(groups) != 1:
        raise ValueError(f"{case}: se esperaba un conjunto de sondas de P con {PROBE_FIELDS}")
    records = {name: {} for name in PROBE_FIELDS}
    for directory in sorted(next(iter(groups.values())), key=lambda p: float(p.name)):
        for name, entries in records.items():
            lines = (directory / name).read_text(encoding="ascii").splitlines()
            for line in lines:
                if not line.strip() or line.lstrip().startswith("#"):
                    continue
                numbers = np.fromstring(line.replace("(", " ").replace(")", " "), sep=" ")
                expected = 4 if name == "U" else 2
                if len(numbers) != expected:
                    raise ValueError(f"{directory / name}: se esperaba una sola sonda")
                entries[numbers[0]] = numbers[1:] if name == "U" else numbers[1]
    times = sorted(set.intersection(*(set(data) for data in records.values())))
    table = np.array([[t, *(records[name][t] for name in SPECIES), np.linalg.norm(records["U"][t]),
                       records["T"][t], *records["U"][t]] for t in times])
    if len(table) == 0:
        raise ValueError(f"No hay tiempos comunes en las sondas de {case}")
    return table


def parse_log(case):
    residuals = {}
    reports = {}
    latest = None
    last_co = np.nan
    estimated_co = np.nan
    previous_step = read_control(case, "deltaT")
    earlier = sorted((case / "etapas_anteriores").rglob("log.reactingFoam"),
                     key=lambda p: len(p.parts), reverse=True)
    for path in [*earlier, case / "log.reactingFoam"]:
        latest = None
        for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
            mesh_time = re.match(rf"Create mesh for time\s*=\s*({NUMBER})", line)
            if mesh_time:
                # Un reinicio recupera deltaT en uniform/time, no el valor inicial del controlDict.
                checkpoint = case / mesh_time[1] / "uniform" / "time"
                if checkpoint.is_file():
                    saved_dt = re.search(rf"\bdeltaT\s+({NUMBER})\s*;", foam_text(checkpoint))
                    if saved_dt:
                        previous_step = float(saved_dt[1])
            co = re.search(rf"Courant Number mean:\s*{NUMBER}\s*max:\s*({NUMBER})", line)
            if co:
                last_co = float(co[1])
            step = re.match(rf"deltaT\s*=\s*({NUMBER})", line)
            if step:
                dt = float(step[1])
                estimated_co = last_co * dt / previous_step
                previous_step = dt
            time = re.match(rf"Time\s*=\s*({NUMBER})", line)
            if time:
                latest = float(time[1])
                reports[latest] = (last_co, estimated_co)
            row = re.search(rf"Solving for (\w+), Initial residual = ({NUMBER})", line)
            if row and latest is not None:
                per_time = residuals.setdefault(row[1], {})
                per_time[latest] = max(per_time.get(latest, 0), float(row[2]))
    return ({k: np.array(sorted(v.items())) for k, v in residuals.items()},
            np.array([[t, *values] for t, values in sorted(reports.items())]))


def read_control(case, keyword):
    data = foam_text(case / "system" / "controlDict")
    return float(re.search(rf"\b{keyword}\s+({NUMBER})\s*;", data)[1])


def window_stats(series, start, end):
    times, values = series.T
    middle = (start + end) / 2
    bounds = np.r_[start, middle, end]
    window = np.unique(np.r_[bounds, times[(times > start) & (times < end)]])
    y = np.interp(window, times, values)
    half = window <= middle
    other_half = window >= middle
    mean = np.trapezoid(y, window) / (end - start)
    drift = (np.trapezoid(y[other_half], window[other_half]) - np.trapezoid(y[half], window[half])) / (middle - start)
    return mean, y.min(), y.max(), drift


def load_case(identifier, case, comparison=None):
    dx, dr = DX_DR_MM[identifier]
    num_cells = re.search(r"^\s*cells:\s+(\d+)", (case / "log.checkMesh").read_text(), re.M)
    available = snapshots(case)
    if not available or float(available[-1].name) <= 0:
        raise ValueError(f"No hay estado positivo guardado en {case}")
    final = available[-1]
    probe = probe_data(case)
    residuals, courant = parse_log(case)
    end = float(final.name)
    start = 0.8 * end
    if start < probe[0, 0] or end - probe[-1, 0] > max(1e-8, np.median(np.diff(probe[:, 0])) * 1.5):
        raise ValueError(f"El historial de {case} no cubre el último estado {end}")
    tail = {}
    for col, name in enumerate(PROBE_FIELDS, 1):
        mean, low, high, drift = window_stats(probe[:, [0, col]], start, end)
        tail.update({f"{name}_media": mean, f"{name}_min": low, f"{name}_max": high,
                     f"{name}_deriva": drift, f"{name}_final": float(np.interp(end, probe[:, 0], probe[:, col]))})
    if comparison:
        start_cmp, end_cmp = comparison
        if start_cmp < probe[0, 0] or end_cmp > end + 1e-8:
            raise ValueError(f"{case}: ventana de comparación fuera del intervalo calculado")
        tail.update({"comparacion_ini_s": start_cmp, "comparacion_fin_s": end_cmp})
        for col, name in ((1, "H2"), (5, "U"), (6, "T")):
            values = window_stats(probe[:, [0, col]], start_cmp, end_cmp)
            for key, value in zip(("media", "min", "max", "deriva"), values):
                tail[f"{name}_comun_{key}"] = value
    row = {
        "caso": identifier, "directorio": case.name, "dx_mm": dx, "dr_mm": dr,
        "celdas": int(num_cells[1]), "Co_limite": read_control(case, "maxCo"),
        "Co_max_log": np.nanmax(courant[:, 1]) if len(courant) else None,
        "Co_max_ventana": np.nanmax(courant[courant[:, 0] >= start, 1]) if len(courant) else None,
        "Co_max_estimado_paso": np.nanmax(courant[:, 2]) if len(courant) else None,
        "t_final_s": end, "ventana_ini_s": start, **tail,
    }
    return row, available, probe, residuals


def write_rows(path, rows):
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=list(dict.fromkeys(key for row in rows for key in row)))
        writer.writeheader()
        writer.writerows(rows)


def number_label(value, _=None):
    return f"{value:g}".replace(".", ",").replace("-", "\N{MINUS SIGN}")


def format_axis(ax):
    ax.xaxis.set_major_formatter(FuncFormatter(number_label))
    if ax.get_yscale() == "linear":
        ax.yaxis.set_major_formatter(FuncFormatter(number_label))


def save(fig, path):
    fig.savefig(path, facecolor="white", bbox_inches="tight", pad_inches=0.1)
    plt.close(fig)


def cell_map(fig, ax, polygons, values, cmap, label, mark_probe=False):
    plot = PolyCollection(polygons, array=values, cmap=cmap, edgecolors="face", linewidths=0.12)
    ax.add_collection(plot)
    ax.set(xlim=(0, 150), ylim=(0, 30), aspect="equal")
    if mark_probe:
        ax.plot(*P_MM, marker="o", markersize=4, markerfacecolor="white",
                markeredgecolor="#222222", label="P")
    ax.set_ylabel("r [mm]")
    format_axis(ax)
    bar = fig.colorbar(plot, ax=ax, pad=0.025, fraction=0.045, aspect=16, label=label)
    bar.ax.yaxis.set_major_formatter(FuncFormatter(number_label))


def plot_fields(case, available, output, stationary=False):
    polygons, cells = mesh_geometry(case)
    centers = np.array([points.mean(axis=0) for points in polygons])
    final = available[-1]
    row = []
    values = {}
    for name in ("U", "T", "p", *SPECIES):
        components = 3 if name == "U" else 1
        current = field(final / name, len(cells), components)[cells]
        if name == "U":
            values[name] = np.linalg.norm(current, axis=1)
        else:
            values[name] = current[:, 0]
        change = ""
        if len(available) > 1:
            prior = field(available[-2] / name, len(cells), components)[cells]
            norm = np.linalg.norm(current - OUTLET_PRESSURE) if name == "p" else np.linalg.norm(current)
            change = 100 * np.linalg.norm(current - prior) / norm if norm > 0 else None
        maximum = np.argmax(values[name])
        row.append({"campo": name, "min": values[name].min(), "max": values[name].max(),
                    "x_max_mm": centers[maximum, 0], "r_max_mm": centers[maximum, 1],
                    "cambio_L2_pct": change, "t_final_s": float(final.name),
                    "t_anterior_s": float(available[-2].name) if len(available) > 1 else ""})
    species_sum = sum(values[name] for name in SPECIES)
    row.append({"campo": "suma_Y", "min": species_sum.min(), "max": species_sum.max(),
                "cambio_L2_pct": "", "t_final_s": float(final.name), "t_anterior_s": ""})
    suffix = "_estacionario" if stationary else ""
    table_name = "campos_estacionario.csv" if stationary else "campos_referencia.csv"
    write_rows(output / table_name, row)
    fig, axes = plt.subplots(3, 1, figsize=(7.1, 5.1), layout="constrained")
    for ax, name, cmap, label in zip(
        axes, ("T", "U", "p"), ("inferno", "viridis", "cividis"),
        ("T [K]", "|U| [m/s]", "p − 101 325 Pa [Pa]"),
    ):
        data = values[name] if name != "p" else values[name] - OUTLET_PRESSURE
        cell_map(fig, ax, polygons, data, cmap, label, mark_probe=True)
    axes[-1].set_xlabel("x [mm]")
    save(fig, output / f"campos_flujo{suffix}.png")

    fig, axes = plt.subplots(2, 2, figsize=(7.4, 3.4), layout="constrained")
    for ax, species, label in zip(axes.flat, SPECIES, SPECIES_LABELS):
        cell_map(fig, ax, polygons, values[species], "viridis", f"Y({label})")
    for ax in axes[-1]:
        ax.set_xlabel("x [mm]")
    save(fig, output / f"campos_especies{suffix}.png")


def mark_window(axes, start, end):
    for ax in axes:
        ax.axvspan(start, end, color="#e1eaf2", zorder=-1)
        ax.grid(axis="y", alpha=0.2)
        format_axis(ax)
    axes[-1].set_xlabel("Tiempo físico [s]")


def plot_probe(row, probe, output):
    fig, axes = plt.subplots(4, 1, figsize=(7.1, 6.1), sharex=True, layout="constrained")
    for i in (3, 4):
        axes[0].plot(probe[:, 0], probe[:, i], color=COLORS[i - 1], label=SPECIES_LABELS[i - 1])
    axes[0].set_ylabel("Fracción másica")
    axes[0].legend(frameon=False, loc="center right", ncol=2)
    # Las escalas de los reactivos difieren en tres órdenes de magnitud.
    for i, factor, label in [(1, 1e3, "H₂ × 10³"), (2, 1e6, "O₂ × 10⁶")]:
        axes[1].plot(probe[:, 0], probe[:, i] * factor, color=COLORS[i - 1], label=label, lw=0.85)
    axes[1].legend(frameon=False, loc="upper right", ncol=2)
    axes[1].set_ylim(bottom=0, top=1.38 * axes[1].get_ylim()[1])
    axes[1].set_ylabel("Fracción escalada")
    axes[2].plot(probe[:, 0], probe[:, 5], color=COLORS[0])
    axes[2].set_ylabel("|U| [m/s]")
    axes[3].plot(probe[:, 0], probe[:, 6], color=COLORS[1])
    axes[3].set_ylabel("T [K]")
    mark_window(axes, row["ventana_ini_s"], row["t_final_s"])
    save(fig, output / "evolucion_punto.png")


def plot_fine_probe(row, probe, output):
    fig, axes = plt.subplots(2, 1, figsize=(7.1, 4), sharex=True, layout="constrained")
    for ax, col, field_name, label in [
        (axes[0], 1, "H2", "Y(H₂) en P"),
        (axes[1], 6, "T", "T en P [K]"),
    ]:
        ax.plot(probe[:, 0], probe[:, col], color=COLORS[0], lw=1.0)
        start = row.get("comparacion_ini_s", row["ventana_ini_s"])
        end = row.get("comparacion_fin_s", row["t_final_s"])
        mean = row.get(f"{field_name}_comun_media", row[f"{field_name}_media"])
        ax.hlines(mean, start, end,
                  color=COLORS[1], linewidth=1.2, linestyle="--")
        ax.set_ylabel(label)
    mark_window(axes, start, end)
    save(fig, output / "evolucion_malla_fina.png")


def plot_residuals(row, residuals, output, stationary=False):
    fig, axes = plt.subplots(2, 1, figsize=(7.1, 4.3), sharex=True, layout="constrained")
    series = {}
    for ax, group in zip(axes, (("p", "Ux", "Uy", "h", "e"), SPECIES)):
        for i, field_name in enumerate(group):
            if field_name not in residuals:
                continue
            data = residuals[field_name]
            series[field_name] = dict(data)
            valid = np.isfinite(data[:, 1]) & (data[:, 1] > 0)
            ax.semilogy(*data[valid].T, color=COLORS[i], lw=0.85, label=field_name)
        ax.set_ylabel("Residuo inicial máximo")
        if ax.lines:
            ax.legend(frameon=False, loc="best", ncol=4)
    mark_window(axes, row["ventana_ini_s"], row["t_final_s"])
    image = "residuos_estacionario.png" if stationary else "residuos_ref.png"
    save(fig, output / image)
    timeline = sorted(set.union(*(set(values) for values in series.values())))
    table = "residuos_estacionario.csv" if stationary else "residuos_referencia.csv"
    write_rows(output / table, [
        {"t_s": time, **{name: values.get(time) for name, values in series.items()}} for time in timeline
    ])


def process_global(case, row, output):
    monitors = {name: scalar_series(case, name) for name in GLOBALS}
    if any(values is None for values in monitors.values()):
        return
    names = tuple(monitors)
    records = {name: dict(monitors[name]) for name in names}
    times = np.array(sorted(set.intersection(*(set(data) for data in records.values()))))
    data = ANNULUS * np.array([[records[name][t] for name in names] for t in times])
    mass_ref = np.abs(data[:, 0] + data[:, 1])
    balance = np.divide(100 * np.sum(data[:, :3], axis=1), mass_ref,
                        out=np.full_like(mass_ref, np.nan), where=mass_ref > 0)
    start, end = row["ventana_ini_s"], row["t_final_s"]
    average = [window_stats(np.column_stack((times, values)), start, end)[0] for values in data.T]
    row.update(dict(zip(("fuel_media_kg_s", "air_media_kg_s", "outlet_media_kg_s", "calor_media_W"), average)))
    row["balance_masa_pct"] = 100 * sum(average[:3]) / abs(sum(average[:2]))
    _, row["calor_min_W"], row["calor_max_W"], row["calor_deriva_W"] = window_stats(
        np.column_stack((times, data[:, 3])), start, end)
    mean_squared, _, _, _ = window_stats(np.column_stack((times, data[:, 3]**2)), start, end)
    row["calor_rms_W"] = np.sqrt(max(0, mean_squared - row["calor_media_W"]**2))
    identifier = row["caso"]
    table = "monitores_referencia.csv" if identifier == 2 else f"monitores_caso_{identifier}.csv"
    np.savetxt(output / table, np.column_stack((times, data, balance)), delimiter=",",
               header="t_s,fuel_kg_s,air_kg_s,outlet_kg_s,calor_W,balance_masa_pct", comments="")
    if identifier not in (2, 5):
        return
    fig, axes = plt.subplots(2, 1, figsize=(7.1, 3.9), sharex=True, layout="constrained")
    axes[0].plot(times, data[:, 3], color=COLORS[1], lw=1.2)
    axes[0].set_ylabel("Potencia química [W]")
    axes[1].plot(times, balance, color=COLORS[0], lw=1.2)
    axes[1].set_yscale("symlog", linthresh=0.1)
    axes[1].set_ylabel("Desbalance firmado [%]")
    mark_window(axes, start, end)
    image = "monitores_ref.png" if identifier == 2 else "monitores_estacionario.png"
    save(fig, output / image)


def plot_sensitivity(rows, output):
    by_id = {row["caso"]: row for row in rows}
    if set(by_id) != set(DX_DR_MM):
        return
    metric = "H2_comun" if "H2_comun_media" in by_id[2] else "H2"
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.85), layout="constrained")
    for ax, selected, xfield, label in [
        (axes[0], (1, 2, 3), "celdas", "Número de celdas"),
        (axes[1], (5, 2, 4), "Co_limite", "Courant máximo configurado"),
    ]:
        x = [by_id[i][xfield] for i in selected]
        y = [by_id[i][f"{metric}_media"] for i in selected]
        low = [max(0, mean - by_id[i][f"{metric}_min"]) for i, mean in zip(selected, y)]
        high = [max(0, by_id[i][f"{metric}_max"] - mean) for i, mean in zip(selected, y)]
        ax.errorbar(x, y, yerr=(low, high), fmt="o-", color=COLORS[0], markersize=4,
                    capsize=3, elinewidth=0.8)
        ax.scatter(by_id[2][xfield], by_id[2][f"{metric}_media"], s=65,
                   facecolors="none", edgecolors=COLORS[1], lw=1.5, label="Caso de entrega")
        ax.set(xlabel=label, xticks=x)
        ax.grid(axis="y", alpha=0.2)
        format_axis(ax)
    axes[0].set_ylabel("Y(H₂) media en P")
    axes[1].legend(frameon=False)
    save(fig, output / "sensibilidad.png")


def add_relative_differences(rows):
    by_id = {row["caso"]: row for row in rows}
    metric = "H2_comun_media" if "H2_comun_media" in rows[0] else "H2_media"
    for name, reference, selection in (("malla", 3, (1, 2, 3)), ("Co", 5, (2, 4, 5))):
        if reference not in by_id:
            continue
        reference_value = by_id[reference][metric]
        if reference_value == 0:
            continue
        for identifier in selection:
            if identifier in by_id:
                row = by_id[identifier]
                row[f"variacion_{name}_pct"] = 100 * abs(row[metric] - reference_value) / abs(reference_value)


def setting(argument):
    name, path = argument.split("=", 1)
    identifier = int(name)
    if identifier not in DX_DR_MM:
        raise argparse.ArgumentTypeError(f"Caso desconocido: {identifier}")
    return identifier, Path(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--caso", type=setting, action="append", required=True, metavar="ID=DIRECTORIO")
    parser.add_argument("--salida", type=Path, required=True)
    parser.add_argument("--ventana-comparacion", type=float, nargs=2, metavar=("INICIO", "FIN"),
                        help="Intervalo físico común en segundos para los estudios de sensibilidad.")
    args = parser.parse_args()
    cases = dict(args.caso)
    if 2 not in cases:
        parser.error("Indica el caso 2 como referencia de entrega.")
    if args.ventana_comparacion and not 0 <= args.ventana_comparacion[0] < args.ventana_comparacion[1]:
        parser.error("El intervalo de comparación debe ser creciente y no negativo.")
    args.salida.mkdir(parents=True, exist_ok=True)

    rows = []
    for identifier, case in sorted(cases.items()):
        row, available, probe, residuals = load_case(identifier, case, args.ventana_comparacion)
        rows.append(row)
        np.savetxt(args.salida / f"punto_P_caso_{identifier}.csv", probe, delimiter=",",
                   header="t_s,H2,O2,H2O,N2,U_mag_m_s,T_K,Ux_m_s,Uy_m_s,Uz_m_s", comments="")
        process_global(case, row, args.salida)
        if identifier == 2:
            plot_fields(case, available, args.salida)
            plot_probe(row, probe, args.salida)
            plot_residuals(row, residuals, args.salida)
        if identifier == 3:
            plot_fine_probe(row, probe, args.salida)
        if identifier == 5:
            plot_fields(case, available, args.salida, stationary=True)
            plot_residuals(row, residuals, args.salida, stationary=True)

    add_relative_differences(rows)
    write_rows(args.salida / "resumen_casos.csv", rows)
    plot_sensitivity(rows, args.salida)


if __name__ == "__main__":
    main()
