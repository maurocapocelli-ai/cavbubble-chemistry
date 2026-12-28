"""Scansioni in R0 per (i) la distribuzione dei raggi dei nuclei alle condizioni di Henglein e di Kerboua et al. e (ii) le mappe frequenza-ampiezza delle Figg. 9-10
rappresentate con la mediana e l'intervallo interquartile su R0 invece che a R0 fisso. Scrive data/pop_henglein.csv, data/pop_kerboua.csv, data/pop_map.csv.
Eseguire con cantera-env. Uso: python population_sweeps.py [parti: h,k,m]"""
import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "MODELLO_CAVITAZIONE"))
from cavbubble import Bubble, post_collapse  # noqa: E402
from cavbubble.properties import C_L  # noqa: E402

KWH = 3.6e6


def one(job):
    tag, comp, R0, f, PA, T, P0 = job
    row = dict(tag=tag, R0_um=R0 * 1e6, f_kHz=f, PA_atm=PA, y_CO2=comp[3])
    try:
        b = Bubble(comp, R0, f_kHz=f, PA_atm=PA, P0=P0, T_liquid=T)
        r = b.solve(n_cycles=8)
        per = 1.0 / (f * 1e3)
        Ws = []
        for k in (5, 6, 7):
            m = (r.t >= k * per) & (r.t <= (k + 1) * per)
            V = 4 / 3 * np.pi * r.R[m] ** 3
            Pi = b.forcing(r.t[m])
            Ws.append(abs(np.sum(0.5 * (Pi[1:] + Pi[:-1]) * np.diff(V)) - P0 * (V[-1] - V[0])))
        row.update(Tmax_K=float(r.T.max()), max_Mach=float(np.abs(r.Rdot).max() / C_L), W_J=float(np.mean(Ws)), W_alt_J=float(np.max(Ws) / max(np.min(Ws), 1e-30)))
        prof = r.profile()[: int(np.searchsorted(r.t, 5 * per))]
        for tag2, mode in (("fz", "frozen"), ("rb", "replay")):
            try:
                x = post_collapse(prof, mode, f_Hz=f * 1e3)
                row[f"CO_{tag2}"], row[f"H2_{tag2}"], row[f"Tc_K"] = x["mol_CO"], x["mol_H2"], x["T_collapse_K"]
            except Exception as e:  # noqa: BLE001
                row[f"err_{tag2}"] = str(e)[:40]
    except Exception as e:  # noqa: BLE001
        row["error"] = str(e)[:60]
    return row


def jobs_h():
    out = []
    for y in (0.0, 0.02, 0.2):
        comp = [1 - y - 1e-4, 1e-4, 0, y]
        for R0 in np.arange(1.0, 12.01, 0.5):
            out.append((f"H_y{y}", comp, R0 * 1e-6, 300, 3.22e5 / 101325, 293.15, 101325.0))
    return out


def jobs_k():
    return [("K", [0.9999, 1e-4, 0, 0], R0 * 1e-6, 20, 1.177, 293.15, 101325.0) for R0 in (5, 7.5, 10, 15, 20, 25, 30, 40, 50, 60)]


def jobs_m():
    out = []
    fs = (20, 26.5, 30, 40, 50, 60, 80, 100, 150, 200, 250, 300)
    for f in fs:
        for PA in (1.2, 1.5, 2.0, 2.5, 3.2):
            for R0 in (3, 4, 5, 6, 8, 10):
                out.append((f"M_Ar_y0.2", [0.7999, 1e-4, 0, 0.2], R0 * 1e-6, f, PA, 300.0, 101325.0))
        for key, comp in (("M_N2_y0.2", [1e-4, 0.7999, 0, 0.2]), ("M_CO2rich", [0.05, 0.05, 0, 0.9])):
            for R0 in (3, 4, 5, 6, 8, 10):
                out.append((key, comp, R0 * 1e-6, f, 2.0, 300.0, 101325.0))
    return out


if __name__ == "__main__":
    parts = sys.argv[1] if len(sys.argv) > 1 else "h,k,m"
    for p, fn, name in (("h", jobs_h, "pop_henglein"), ("k", jobs_k, "pop_kerboua"), ("m", jobs_m, "pop_map")):
        if p not in parts:
            continue
        jobs = fn()
        with ProcessPoolExecutor(max_workers=5) as ex:
            rows = list(ex.map(one, jobs, chunksize=2))
        keys = list(dict.fromkeys(k for r in rows for k in r))
        with open(HERE / "data" / f"{name}.csv", "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=keys)
            w.writeheader()
            w.writerows(rows)
        print(name, len(rows), "casi", flush=True)
