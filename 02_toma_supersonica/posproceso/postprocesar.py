#!/usr/bin/env python3
"""Reconstruye tablas y figuras desde resultados ASCII de OpenFOAM 10."""

import argparse
import csv
import re
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.ticker import FuncFormatter


WEDGE_ANGLE = 5
ANNULUS = 360 / WEDGE_ANGLE
PROBE_RADIUS = 24
NUMBER = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
PATCHES = {"entrada": "caudalEntrada", "motor": "caudalMotor", "exterior": "caudalExterior"}
COLORS = ["#175284", "#c15b27", "#087b73"]

plt.rcParams.update({
    "font.size": 10, "axes.labelsize": 10, "axes.titlesize": 11,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.formatter.use_locale": False, "axes.unicode_minus": False,
    "figure.dpi": 180, "savefig.dpi": 260,
})


def foam_text(path):
    source = path.read_text(encoding="ascii")
    return re.sub(r"/\*.*?\*/|//[^\n]*", "", source, flags=re.S)


def foam_list(path):
    data = foam_text(path)
    match = re.search(r"\}\s*(\d+)\s*\(\s*(.*?)\s*\)\s*;?\s*\Z", data, re.S)
    return int(match[1]), match[2]


def patch_faces(boundary, name):
    item = re.search(rf"\b{name}\s*\{{([^}}]+)\}}", boundary)[1]
    count = int(re.search(r"\bnFaces\s+(\d+);", item)[1])
    start = int(re.search(r"\bstartFace\s+(\d+);", item)[1])
    return slice(start, start + count)


def mesh_geometry(case):
    mesh = case / "constant" / "polyMesh"
    n_points, point_data = foam_list(mesh / "points")
    points = np.fromstring(point_data.replace("(", " ").replace(")", " "), sep=" ")
    points = points.reshape(n_points, 3) * 1000
    _, owner_data = foam_list(mesh / "owner")
    owners = np.fromstring(owner_data, dtype=int, sep=" ")
    _, face_data = foam_list(mesh / "faces")
    faces = [np.fromstring(indices, dtype=int, sep=" ")
             for indices in re.findall(r"\d+\s*\(([^()]*)\)", face_data)]
    boundary = foam_text(mesh / "boundary")
    wedge = patch_faces(boundary, "azimutMas")
    wall_edges = []
    for wall in ("cono", "carena", "paredTunel"):
        for face in faces[patch_faces(boundary, wall)]:
            section = points[face]
            edge = np.unique(np.column_stack((section[:, 0], np.linalg.norm(section[:, 1:], axis=1))), axis=0)
            if len(edge) == 2:
                wall_edges.append(edge)
    section = [points[face] for face in faces[wedge]]
    meridian = [np.column_stack((face[:, 0], np.linalg.norm(face[:, 1:], axis=1)))
                for face in section]
    cells = owners[wedge]
    if not np.array_equal(np.sort(cells), np.arange(np.max(owners) + 1)):
        raise ValueError(f"{case}: se esperaba una cara por celda en azimutMas")
    motor_areas = []
    for face in faces[patch_faces(boundary, "salidaMotor")]:
        yz = points[face, 1:] / 1000
        yn, zn = np.roll(yz, -1, axis=0).T
        y, z = yz.T
        motor_areas.append(abs(np.sum(y * zn - z * yn)) / 2)
    return meridian, cells, wall_edges, np.asarray(motor_areas)


def field(path, count, components=1, patch=None):
    data = foam_text(path)
    key = "internalField"
    if patch:
        data = re.search(rf"\b{patch}\s*\{{([^}}]+)\}}", data, re.S)[1]
        key = "value"
    uniform = re.search(rf"\b{key}\s+uniform\s+([^;]*);", data)
    if uniform:
        values = np.fromstring(uniform[1].strip().strip("()"), sep=" ")
        return np.tile(values, (count, 1)).reshape(count, components)
    match = re.search(rf"\b{key}\s+nonuniform\s+\S+\s+(\d+)\s*\((.*?)\n\s*\)\s*;", data, re.S)
    if not match or int(match[1]) != count:
        raise ValueError(f"Campo interno no reconocido en {path}")
    values = np.fromstring(match[2].replace("(", " ").replace(")", " "), sep=" ")
    return values.reshape(count, components)


def saved_times(case):
    times = [folder for folder in case.iterdir() if folder.is_dir()
             and re.fullmatch(NUMBER, folder.name)
             and all((folder / name).is_file() for name in ("U", "p", "T"))]
    return sorted(times, key=lambda folder: float(folder.name))


def last_time(case):
    return saved_times(case)[-1]


def uses_local_time(case):
    return bool(re.search(r"\bdefault\s+localEuler\s*;", foam_text(case / "system" / "fvSchemes")))


def read_flux(case, name):
    folder = case / "postProcessing" / name
    values = {}
    for path in sorted(folder.glob("*/surfaceFieldValue.dat"), key=lambda item: float(item.parent.name)):
        rows = np.loadtxt(path, comments="#", ndmin=2)
        if rows.shape[1] != 2:
            raise ValueError(f"{path}: se esperaba tiempo y un caudal másico")
        for time, flux in rows:
            values[time] = ANNULUS * flux
    if not values:
        raise FileNotFoundError(f"No hay registros en {folder}")
    return values


def history(case):
    patches = {patch: read_flux(case, name) for patch, name in PATCHES.items()}
    times = sorted(set.intersection(*(set(data) for data in patches.values())))
    flux = np.array([[patches[patch][time] for patch in PATCHES] for time in times])
    return np.asarray(times), flux


def mesh_quality(case):
    path = case / "log.checkMesh"
    data = path.read_text(encoding="utf-8", errors="replace")
    metrics = {"malla_ok": "Mesh OK." in data}
    for name, pattern in {
        "celdas": r"^\s*cells:\s+(\d+)",
        "aspecto_max": rf"Max aspect ratio\s*=\s*({NUMBER})",
        "no_ortogonalidad_max_deg": rf"non-orthogonality Max:\s*({NUMBER})",
        "skewness_max": rf"Max skewness\s*=\s*({NUMBER})",
    }.items():
        match = re.search(pattern, data, re.I | re.M)
        metrics[name] = (int(match[1]) if name == "celdas" else float(match[1])) if match else None
    return metrics


def solver_history(case):
    results = {}
    courant, flow_steps = [], []
    time = None
    for line in (case / "log.rhoCentralFoam").read_text(encoding="utf-8", errors="replace").splitlines():
        match = re.match(rf"Time\s*=\s*({NUMBER})", line)
        if match:
            time = float(match[1])
        residual = re.search(rf"Solving for (\w+), Initial residual = ({NUMBER})", line)
        if residual and time is not None:
            times, values = results.setdefault(residual[1], ([], []))
            times.append(time)
            values.append(float(residual[2]))
        co = re.search(rf"Mean and max Courant Numbers =\s*{NUMBER}\s+({NUMBER})", line)
        if co:
            courant.append(float(co[1]))
        local_step = re.search(rf"Flow time scale min/max =\s*({NUMBER}),\s*({NUMBER})", line)
        if local_step:
            flow_steps.append(tuple(float(value) for value in local_step.groups()))
    return results, np.asarray(courant), flow_steps


def axial_profile(polygons, pressure, mach, radius):
    samples = []
    for poly, p, m in zip(polygons, pressure, mach):
        crossings = []
        for a, b in zip(poly, np.roll(poly, -1, axis=0)):
            if min(a[1], b[1]) <= radius < max(a[1], b[1]):
                fraction = (radius - a[1]) / (b[1] - a[1])
                crossings.append(a[0] + fraction * (b[0] - a[0]))
        if len(crossings) == 2:
            samples.append((min(crossings), max(crossings), p / 1000, m))
    return np.asarray(sorted(samples))


def shock_candidate(profile, limits):
    left, right, pressure, mach = profile.T
    dx = np.diff((left + right) / 2)
    position = (right[:-1] + left[1:]) / 2
    pressure_jump = np.diff(pressure)
    contiguous = np.isclose(right[:-1], left[1:], atol=1e-6) & (dx > 0)
    candidate = contiguous & (position > limits[0]) & (position < limits[1]) & (np.diff(mach) < 0)
    if not np.any(candidate):
        return None, None
    with np.errstate(divide="ignore", invalid="ignore"):
        slopes = np.where(candidate, pressure_jump / dx, -np.inf)
    peak = np.argmax(slopes)
    if slopes[peak] <= 0:
        return None, None
    return float(position[peak]), float(slopes[peak])


def gas_properties(case):
    physical = foam_text(case / "constant" / "physicalProperties")
    cp = float(re.search(rf"\bCp\s+({NUMBER});", physical)[1])
    r_air = 8314.46261815324 / float(re.search(rf"\bmolWeight\s+({NUMBER});", physical)[1])
    return cp / (cp - r_air), r_air


def case_data(case, snapshot=None):
    polygons, cells, walls, _ = mesh_geometry(case)
    final = snapshot or last_time(case)
    p = field(final / "p", len(cells))[:, 0][cells]
    t = field(final / "T", len(cells))[:, 0][cells]
    u = field(final / "U", len(cells), 3)[cells]
    gamma, r_air = gas_properties(case)
    mach = np.linalg.norm(u, axis=1) / np.sqrt(gamma * r_air * t)
    if not np.all(np.isfinite(mach)) or np.any(p <= 0):
        raise ValueError(f"Campos no físicos en {final}")
    return final, polygons, walls, p, mach


def number_label(value, _=None):
    return f"{value:g}".replace(".", ",").replace("-", "\N{MINUS SIGN}")


def configure_axis(ax):
    ax.xaxis.set_major_formatter(FuncFormatter(number_label))
    ax.yaxis.set_major_formatter(FuncFormatter(number_label))


def save(fig, path):
    fig.savefig(path, facecolor="white", bbox_inches="tight", pad_inches=0.1)
    plt.close(fig)


def cell_map(fig, ax, polygons, walls, values, limits, cmap, color_label):
    plot = PolyCollection(polygons, array=values, cmap=cmap, clim=limits,
                          edgecolors="face", linewidths=0.15)
    ax.add_collection(plot)
    ax.add_collection(LineCollection(walls, color="#263746", linewidth=1))
    ax.set(xlim=(-115, 170), ylim=(0, 180), aspect="equal")
    ax.set_ylabel("r [mm]")
    configure_axis(ax)
    colorbar = fig.colorbar(plot, ax=ax, pad=0.02, aspect=18, label=color_label)
    colorbar.ax.yaxis.set_major_formatter(FuncFormatter(number_label))


def plot_reference(case, output):
    _, polygons, walls, p, mach = case_data(case)
    fig, axes = plt.subplots(2, 1, figsize=(7.1, 6.0), layout="constrained")
    cell_map(fig, axes[0], polygons, walls, mach, (0, np.ceil(mach.max() * 4) / 4), "viridis", "Mach local")
    pressure_limits = (np.floor(p.min() / 10000) * 10, np.ceil(p.max() / 10000) * 10)
    cell_map(fig, axes[1], polygons, walls, p / 1000, pressure_limits, "cividis", "p [kPa]")
    axes[-1].set_xlabel("x [mm]")
    save(fig, output / "mach_presion_ref.png")


def plot_history(case, output):
    times, flux = history(case)
    residuals, _, _ = solver_history(case)
    local_time = uses_local_time(case)
    scale = 1 if local_time else 1000
    fig, axes = plt.subplots(2, 1, figsize=(7.1, 4.8), sharex=True, layout="constrained")
    axes[0].plot(scale * times, flux[:, 1], color=COLORS[0], lw=1.5, label="Motor")
    axes[0].axhline(0, color="0.5", lw=0.7)
    axes[0].set_ylabel("Caudal al motor [kg/s]")
    labels = {"rho": "ρ", "rhoUx": "ρUₓ", "rhoUy": "ρUᵣ", "rhoE": "ρE", "e": "e"}
    for name, (step_times, values) in residuals.items():
        residual = np.asarray(values)
        valid = residual > 0
        if name in labels and np.any(valid):
            axes[1].semilogy(scale * np.asarray(step_times)[valid], residual[valid], lw=0.9, label=labels[name])
    if axes[1].lines:
        axes[1].set_ylabel("Residuo inicial")
        axes[1].legend(loc="best", frameon=False, ncol=3)
    else:
        imbalance = np.abs(flux.sum(axis=1) / flux[:, 0]) * 100
        axes[1].plot(scale * times, imbalance, color=COLORS[2], lw=1)
        axes[1].set_ylabel("Desbalance másico [%]")
    axes[1].set_xlabel("Pseudoiteración" if local_time else "Tiempo físico [ms]")
    for ax in axes:
        ax.axvspan(scale * times[-1] * 0.8, scale * times[-1], color="#dce8f1", zorder=-1)
        ax.xaxis.set_major_formatter(FuncFormatter(number_label))
        ax.grid(axis="y", alpha=0.18)
    save(fig, output / "historial_ref.png")


def plot_sensitivity(mesh_rows, co_rows, reference, output):
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.85), layout="constrained")
    for ax, rows, key, label in [
        (axes[0], mesh_rows, "celdas", "Número de celdas"),
        (axes[1], co_rows, "nivel", "Courant máximo configurado"),
    ]:
        order = sorted(rows, key=lambda row: row[key])
        x = [row[key] for row in order]
        y = [row["motor_media"] for row in order]
        ax.plot(x, y, "o-", color=COLORS[0], markersize=4, lw=1.1)
        selected = next(row for row in order if row["caso"] == reference.name)
        ax.scatter(selected[key], selected["motor_media"], s=65, facecolors="none",
                   edgecolors=COLORS[1], lw=1.6, zorder=3, label="Caso base")
        ax.set(xlabel=label, xticks=x)
        ax.grid(axis="y", alpha=0.2)
        configure_axis(ax)
    axes[0].set_ylabel("Caudal al motor [kg/s]")
    axes[1].legend(frameon=False, loc="best")
    save(fig, output / "sensibilidad.png")


def front_checks(mach_cases, output):
    """Magnitudes locales a ambos lados de los máximos gradientes de presión."""
    rows = []
    for value, case in mach_cases:
        fields = sorted((p for p in case.iterdir() if re.fullmatch(NUMBER, p.name)
                         and float(p.name) > 0 and (p / "p").exists()), key=lambda p: float(p.name))
        for snapshot in fields[-2:]:
            _, polygons, _, pressure, mach = case_data(case, snapshot)
            profile = axial_profile(polygons, pressure, mach, PROBE_RADIUS)
            interfaces = (profile[:-1, 1] + profile[1:, 0]) / 2
            for region, limits in [("exterior", (-110, 15)), ("interior", (45, 168))]:
                pos, slope = shock_candidate(profile, limits)
                if pos is None:
                    continue
                i = np.argmin(abs(interfaces - pos))
                rows.append(dict(mach_entrada=value, iteracion=snapshot.name, tramo=region,
                                 x_mm=pos, gradiente_kPa_mm=slope, M_izq=profile[i, 3],
                                 M_der=profile[i + 1, 3], p_izq_kPa=profile[i, 2],
                                 p_der_kPa=profile[i + 1, 2]))
    if rows:
        write_csv(output / "comprobacion_frentes.csv", rows)


def plot_comparison(mach_cases, output):
    front_checks(mach_cases, output)
    fig, axes = plt.subplots(len(mach_cases), 1, figsize=(7.1, 3.0 * len(mach_cases)), layout="constrained")
    fig_probe, ax_probe = plt.subplots(figsize=(7.1, 3.15), layout="constrained")
    results = []
    displayed_x = (-90, 170)
    cases = [(value, case_data(case)) for value, case in mach_cases]
    mach_limit = np.ceil(max(data[-1].max() for _, data in cases) * 4) / 4
    for (value, (_, polygons, walls, p, mach)), ax, color in zip(cases, np.atleast_1d(axes), COLORS):
        label = f"M∞ = {number_label(value)}"
        cell_map(fig, ax, polygons, walls, mach, (0, mach_limit), "viridis", "Mach local")
        profile = axial_profile(polygons, p, mach, PROBE_RADIUS)
        shock, gradient = shock_candidate(profile, (-110, 15))
        internal, internal_slope = shock_candidate(profile, (45, 168))
        ax.hlines(PROBE_RADIUS, -110, 168, colors="white", linestyles="--", linewidth=0.7)
        # Un máximo de dp/dx también puede corresponder a una compresión subsónica.
        both_subsonic = all(
            np.max(profile[i:i + 2, 3]) < 1
            for x in (shock, internal) if x is not None
            for i in [int(np.argmin(abs(profile[:-1, 1] - x)))]
        )
        note = "   ·   Compresiones subsónicas en el corte" if both_subsonic and shock is not None else ""
        ax.set_title(label + note, loc="left", fontsize=11)
        left, right, pressure, _ = profile.T
        visible = (right > displayed_x[0]) & (left < displayed_x[1])
        segments = np.column_stack((left[visible], right[visible])).clip(*displayed_x)
        ax_probe.plot(segments.ravel(), np.repeat(pressure[visible], 2),
                      label=label, color=color, lw=1.2)
        if shock is not None:
            ax.scatter(shock, PROBE_RADIUS, s=22, facecolor="none", edgecolor="white")
            ax_probe.axvline(shock, lw=0.75, ls=":", color=color, alpha=0.8)
        if internal is not None and internal_slope > 2:
            ax.scatter(internal, PROBE_RADIUS, s=20, marker="s", facecolor="none", edgecolor="white")
            ax_probe.axvline(internal, lw=0.75, ls=":", color=color, alpha=0.8)
        results.append({"mach_entrada": value, "r_mm": PROBE_RADIUS,
                        "x_choque_mm": shock, "gradiente_kPa_mm": gradient,
                        "x_compresion_interna_mm": internal, "gradiente_interno_kPa_mm": internal_slope})
        write_csv(output / f"perfil_M{round(100 * value)}.csv",
                  [dict(zip(("x_izq_mm", "x_der_mm", "p_kPa", "mach"), row)) for row in profile])
    np.atleast_1d(axes)[-1].set_xlabel("x [mm]")
    save(fig, output / "mach_comparacion.png")
    ax_probe.legend(frameon=False, ncol=3)
    ax_probe.set(xlim=displayed_x, xlabel="x [mm]", ylabel="Presión estática [kPa]")
    ax_probe.grid(axis="y", alpha=0.2)
    configure_axis(ax_probe)
    save(fig_probe, output / "choque.png")
    write_csv(output / "choques.csv", results)


def summarize(series, level, case, output):
    times, flux = history(case)
    final_time = float(last_time(case).name)
    tolerance = 1e-6 * final_time
    valid = times <= final_time + tolerance
    times, flux = times[valid], flux[valid]
    start = 0.8 * final_time
    if times[0] > start or abs(times[-1] - final_time) > tolerance:
        raise ValueError(f"{case}: el historial no cubre la ventana final hasta {final_time}")
    # Pondera por tiempo físico si deltaT varía y por paso nominal si se usa LTS.
    window = np.r_[start, times[times > start]]
    tail = np.column_stack([np.interp(window, times, flux[:, col]) for col in range(flux.shape[1])])
    means = np.trapezoid(tail, window, axis=0) / (window[-1] - window[0])
    middle = (start + window[-1]) / 2
    halves = [np.r_[start, window[(window > start) & (window < middle)], middle],
              np.r_[middle, window[window > middle]]]
    half_means = [np.trapezoid(np.interp(half, times, flux[:, 1]), half) / np.ptp(half) for half in halves]
    _, co, local_steps = solver_history(case)
    advance = "pseudoiteracion" if uses_local_time(case) else "t_s"
    local_min, local_max = local_steps[-1] if local_steps else (None, None)
    quality = mesh_quality(case)
    snapshots = saved_times(case)
    changes = {}
    if len(snapshots) > 1:
        old, new = snapshots[-2:]
        changes["avance_penultimo"] = float(old.name)
        for field_name, size in (("p", 1), ("U", 3)):
            previous = field(old / field_name, quality["celdas"], size)
            current = field(new / field_name, quality["celdas"], size)
            changes[f"cambio_L2_{field_name}_pct"] = 100 * np.linalg.norm(current - previous) / np.linalg.norm(current)
    np.savetxt(output / f"historial_{case.name}.csv", np.column_stack((times, flux)),
               delimiter=",", header=f"{advance},entrada_kg_s,motor_kg_s,exterior_kg_s", comments="")
    return {
        "serie": series, "nivel": level, "caso": case.name,
        **quality, "avance_tipo": advance, "avance_final": final_time, "ventana_ini": start,
        "entrada_media": means[0], "motor_media": means[1], "exterior_media": means[2],
        "motor_final": flux[-1, 1], "motor_min": tail[:, 1].min(), "motor_max": tail[:, 1].max(),
        "motor_deriva_mitades": half_means[1] - half_means[0],
        "desbalance_pct": abs(means.sum() / means[0]) * 100,
        "co_max_log_global": max(co) if len(co) and advance == "t_s" else None,
        "paso_local_min_s_final": local_min, "paso_local_max_s_final": local_max,
        **changes,
    }


def motor_boundary(case):
    _, _, _, area = mesh_geometry(case)
    final = last_time(case)
    gamma, r_air = gas_properties(case)
    patch = "salidaMotor"
    p = field(final / "p", len(area), patch=patch)[:, 0]
    t = field(final / "T", len(area), patch=patch)[:, 0]
    u = field(final / "U", len(area), 3, patch=patch)
    mach = np.linalg.norm(u, axis=1) / np.sqrt(gamma * r_air * t)
    pt = p * (1 + (gamma - 1) / 2 * mach**2)**(gamma / (gamma - 1))
    result = {
        "caso": case.name, "avance_final": float(final.name),
        "area_72_m2": ANNULUS * area.sum(),
        "motor_integral_rhoUx_kg_s": ANNULUS * np.dot(p / (r_air * t) * u[:, 0], area),
        "motor_area_reflujo_pct": 100 * area[u[:, 0] < 0].sum() / area.sum(),
        "motor_mach_media_area": np.average(mach, weights=area),
        "motor_p0_media_area_Pa": np.average(pt, weights=area),
        "motor_p0_min_Pa": pt.min(), "motor_p0_max_Pa": pt.max(),
        "motor_T_media_area_K": np.average(t, weights=area),
    }
    return result


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=list(dict.fromkeys(key for row in rows for key in row)))
        writer.writeheader()
        writer.writerows(rows)


def setting(argument):
    label, path = argument.split("=", 1)
    return float(label), Path(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--referencia", required=True, type=Path)
    parser.add_argument("--salida", required=True, type=Path)
    for name in ("malla", "courant", "mach", "presion"):
        parser.add_argument(f"--{name}", type=setting, action="append", default=[],
                            metavar="VALOR=DIRECTORIO")
    args = parser.parse_args()
    args.salida.mkdir(parents=True, exist_ok=True)
    plot_reference(args.referencia, args.salida)
    plot_history(args.referencia, args.salida)
    tables = {}
    cache = {}
    for name in ("malla", "courant", "mach", "presion"):
        cases = getattr(args, name)
        if cases:
            tables[name] = []
            for level, case in sorted(cases):
                if case not in cache:
                    cache[case] = summarize(name, level, case, args.salida)
                tables[name].append({**cache[case], "serie": name, "nivel": level})
    if not tables:
        tables["referencia"] = [summarize("referencia", 1.5, args.referencia, args.salida)]
    write_csv(args.salida / "resumen_casos.csv", [row for rows in tables.values() for row in rows])
    if "malla" in tables and "courant" in tables:
        plot_sensitivity(tables["malla"], tables["courant"], args.referencia, args.salida)
    if args.presion:
        pressure_checks = []
        for pressure, case in sorted(args.presion):
            _, polygons, _, p, mach = case_data(case)
            profile = axial_profile(polygons, p, mach, PROBE_RADIUS)
            outer, _ = shock_candidate(profile, (-110, 15))
            inner, _ = shock_candidate(profile, (45, 168))
            pressure_checks.append({"contrapresion_kPa": pressure, "r_mm": PROBE_RADIUS,
                                    "x_compresion_externa_mm": outer, "x_compresion_interna_mm": inner,
                                    **motor_boundary(case)})
        write_csv(args.salida / "contrapresion.csv", pressure_checks)
    if args.mach:
        plot_comparison(sorted(args.mach), args.salida)
        write_csv(args.salida / "frontera_motor.csv", [motor_boundary(case) for _, case in sorted(args.mach)])
    else:
        write_csv(args.salida / "frontera_motor.csv", [motor_boundary(args.referencia)])


if __name__ == "__main__":
    main()
