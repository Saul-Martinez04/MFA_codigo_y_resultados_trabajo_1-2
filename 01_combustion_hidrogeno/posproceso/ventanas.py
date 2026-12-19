#!/usr/bin/env python3
"""Repite las comprobaciones de ventana con los CSV de la entrega."""
import argparse
from pathlib import Path
import numpy as np
from control_pimple import window
from postprocesar import write_rows, window_stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--datos", type=Path, default=Path(__file__).resolve().parents[1] / "datos")
    parser.add_argument("--salida", type=Path, required=True)
    args = parser.parse_args()
    args.salida.mkdir(parents=True, exist_ok=True)

    def read(name):
        return np.loadtxt(args.datos / name, delimiter=",", skiprows=1)

    results = []
    for case, co in [(5, 0.2), (2, 0.4), (4, 0.8)]:
        suffix = "referencia" if case == 2 else f"caso_{case}"
        table = read(f"monitores_{suffix}.csv")
        t, q = table[:, 0], table[:, 4]
        bounds = (1.76, 2.2) if case == 5 else (4., 5.)
        for a, b in [(1.24, 2.2), bounds]:
            # Si el último muestreo precede ligeramente al fin, se prolonga ese valor.
            if t[0] > a or b > t[-1] + 2 * np.median(np.diff(t[-25:])):
                raise ValueError(f"El intervalo excede los datos de {suffix}")
            mean, low, high, _ = window_stats(np.column_stack((t, q)), a, b)
            # Igual que en process_global, integrar los dos momentos antes de restar.
            q2 = window_stats(np.column_stack((t, q**2)), a, b)[0]
            sigma = np.sqrt(max(0., q2-mean**2))
            data = q[(t >= a) & (t <= b)]
            results.append(dict(caso=case, Co=co, inicio_s=a, fin_s=b, Q_media_W=mean,
                                Q_desv_W=sigma, Q_min_W=low, Q_max_W=high,
                                correlacion_muestras=np.corrcoef(data[1:], data[:-1])[0, 1]))
    write_rows(args.salida / "potencia_ventanas.csv", results)
    t, y = read("punto_P_caso_3.csv")[:, :2].T
    comparison = []
    for start in (1.24, 1.6):
        avg, std, low, high = window(t, y, start, 2.2)
        comparison.append(dict(inicio_s=start, fin_s=2.2, H2_media=avg,
                               H2_desv=std, H2_min=low, H2_max=high))
    write_rows(args.salida / "ventanas_malla_fina.csv", comparison)


if __name__ == "__main__":
    main()
