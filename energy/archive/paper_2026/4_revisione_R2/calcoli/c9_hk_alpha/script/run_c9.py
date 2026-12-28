"""R2 commento 9: pavimento frozen e minimo di Fig. 10 con Hertz-Knudsen alle alpha della calibrazione (0.07, 0.13) e del ramo basso (0.01, 0.02).
Stessi casi e stesse definizioni di W30/.../wp22_evaporazione/script/run_floor.py (job 'cyc8' di wp22_lib.py, copiato qui senza modifiche);
codice del modello: cavbubble_evap.py del rilascio pubblico. Uso: python run_c9.py top12|h2|fig10 [workers]"""
import csv
import sys
from pathlib import Path

import numpy as np

from wp22_lib import BASE, run_pool

W12 = Path(__file__).resolve().parents[5] / "W30" / "paper_2026" / "2_revisione_R1" / "revisione_CEJ" / "wp12_mappa_vdw" / "data"
ALPHAS = (0.07, 0.13, 0.01, 0.02)


def ar_co2(y):
    return [round(1 - y - 1e-4, 6), 1e-4, 0.0, y]


def top12():
    rows = []
    for r in csv.DictReader(open(W12 / "map_vdw_vs_ideal.csv", encoding="utf-8")):
        try:
            e = float(r["E_cyc_fz_V"])
        except ValueError:
            continue
        if np.isfinite(e):
            rows.append((e, float(r["f_kHz"]), float(r["PA_atm"]), float(r["R0_um"])))
    rows.sort()
    return rows[:12]


def J(eos, comp, f, PA, R0, mdl, tag=""):
    return dict(kind="cyc8", eos=eos, comp=comp, f=f, PA=PA, R0=R0, T=300.0, tag=tag, **mdl)


def jobs_top12():
    out = []
    for e, f, pa, R0 in top12():
        for a in ALPHAS:
            out.append(J("vdw", ar_co2(0.2), f, pa, R0, dict(vap="hks", alpha=a), "y0.2"))
            out.append(J("ideal", ar_co2(0.2), f, pa, R0, dict(vap="hks", alpha=a), "y0.2"))
        for y in (0.1, 0.3):
            for a in (0.07, 0.13):
                out.append(J("vdw", ar_co2(y), f, pa, R0, dict(vap="hks", alpha=a), f"y{y}"))
    return out


H2PTS = [(200, 3.2, 16), (200, 1.5, 8), (150, 3.2, 20), (200, 3.2, 14), (300, 2.0, 6), (200, 3.2, 12)]


def jobs_h2():
    return [J("vdw", [0.9999, 1e-4, 0.0, 0.0], f, pa, R0, dict(vap="hks", alpha=a), "H2") for f, pa, R0 in H2PTS for a in ALPHAS]


RS = (3, 4, 5, 6, 8, 10)
NEAR = [(150, 1.5), (150, 2.0), (200, 1.5), (200, 2.0), (200, 2.5), (250, 2.0), (250, 2.5), (300, 2.0)]


def jobs_fig10():
    return [J("vdw", ar_co2(0.2), f, pa, R0, dict(vap="hks", alpha=a), "fig10") for f, pa in NEAR for R0 in RS for a in (0.07, 0.13)]


if __name__ == "__main__":
    what = sys.argv[1]
    w = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    jobs = dict(top12=jobs_top12, h2=jobs_h2, fig10=jobs_fig10)[what]()
    run_pool(jobs, BASE / "data" / f"floor_{what}.jsonl", workers=w, timeout=600)
