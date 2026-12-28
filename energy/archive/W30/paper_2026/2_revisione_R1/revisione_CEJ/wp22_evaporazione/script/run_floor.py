"""WP22 compito 4: pavimento frozen W/(nM) con il modello fisico del vapore.
  top12   : i 12 punti migliori della mappa vdW (E_cyc_fz_V a y = 0.2, wp12 map_vdw_vs_ideal.csv), vdW e ideale, y = 0.2 (tutti i modelli) e y = 0.1, 0.3 (alpha)
  h2      : 6 punti H2 (Ar-H2O), vdW
  fig10   : griglia della Fig. 10 (12 f x 5 PA x 6 R0, Ar-CO2 y = 0.2, vdW) per alpha = 0.04, 0.3, 1 (e controllo beta = 1 nelle celle vicine al minimo)
Uso: python run_floor.py top12|h2|fig10near|fig10 [workers]"""
import csv
import sys

import numpy as np

from wp22_lib import BASE, run_pool

HERE_REV = BASE.parent
W12 = HERE_REV / "wp12_mappa_vdw" / "data"
MODELS_MAIN = [dict(vap="beta", beta=1.0)] + [dict(vap="hks", alpha=a) for a in (0.04, 0.15, 0.3, 1.0)] + [dict(vap="hksd", alpha=a) for a in (0.04, 0.3, 1.0)]
MODELS_Y = [dict(vap="beta", beta=1.0)] + [dict(vap="hks", alpha=a) for a in (0.04, 0.15, 0.3, 1.0)] + [dict(vap="hksd", alpha=a) for a in (0.3,)]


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
        for mdl in MODELS_MAIN:
            out.append(J("vdw", ar_co2(0.2), f, pa, R0, mdl, "y0.2"))
        for y in (0.1, 0.3):
            for mdl in MODELS_Y:
                out.append(J("vdw", ar_co2(y), f, pa, R0, mdl, f"y{y}"))
        for mdl in MODELS_Y[:5]:
            out.append(J("ideal", ar_co2(0.2), f, pa, R0, mdl, "y0.2"))
    return out


def jobs_top12b():
    """Scansione fine di alpha (HKS) sui 12 punti, y = 0.2, vdW e ideale."""
    out = []
    for e, f, pa, R0 in top12():
        for a in (0.06, 0.08, 0.1, 0.12, 0.2, 0.5):
            out.append(J("vdw", ar_co2(0.2), f, pa, R0, dict(vap="hks", alpha=a), "y0.2"))
        for a in (0.06, 0.08, 0.1, 0.12, 0.2):
            out.append(J("ideal", ar_co2(0.2), f, pa, R0, dict(vap="hks", alpha=a), "y0.2"))
        for a in (0.1, 3.0):
            out.append(J("vdw", ar_co2(0.2), f, pa, R0, dict(vap="hksd", alpha=a), "y0.2"))
    return out


H2PTS = [(200, 3.2, 16), (200, 1.5, 8), (150, 3.2, 20), (200, 3.2, 14), (300, 2.0, 6), (200, 3.2, 12)]


def jobs_h2():
    out = []
    for f, pa, R0 in H2PTS:
        for mdl in MODELS_MAIN:
            out.append(J("vdw", [0.9999, 1e-4, 0.0, 0.0], f, pa, R0, mdl, "H2"))
        out.append(J("ideal", [0.9999, 1e-4, 0.0, 0.0], f, pa, R0, MODELS_MAIN[0], "H2"))
        out.append(J("ideal", [0.9999, 1e-4, 0.0, 0.0], f, pa, R0, MODELS_MAIN[3], "H2"))
    return out


def jobs_h2b():
    out = []
    for f, pa, R0 in H2PTS:
        for a in (0.06, 0.08, 0.1, 0.12):
            out.append(J("vdw", [0.9999, 1e-4, 0.0, 0.0], f, pa, R0, dict(vap="hks", alpha=a), "H2"))
        out.append(J("vdw", [0.9999, 1e-4, 0.0, 0.0], f, pa, R0, dict(vap="hksd", alpha=3.0), "H2"))
    return out


FS = (20, 26.5, 30, 40, 50, 60, 80, 100, 150, 200, 250, 300)
PAS = (1.2, 1.5, 2.0, 2.5, 3.2)
RS = (3, 4, 5, 6, 8, 10)
NEAR = [(150, 1.5), (150, 2.0), (200, 1.5), (200, 2.0), (200, 2.5), (250, 2.0), (250, 2.5), (300, 2.0)]


def jobs_fig10near():
    out = []
    for f, pa in NEAR:
        for R0 in RS:
            for mdl in [dict(vap="beta", beta=1.0)] + [dict(vap="hks", alpha=a) for a in (0.04, 0.15, 0.3, 1.0)] + [dict(vap="hksd", alpha=0.3)]:
                out.append(J("vdw", ar_co2(0.2), f, pa, R0, mdl, "fig10"))
    return out


def jobs_fig10extra():
    """Celle vicine al minimo con alpha nelle finestre di calibrazione (HKS 0.1, 0.12) e con la serie (alpha 1, 3)."""
    out = []
    for f, pa in NEAR:
        for R0 in RS:
            for mdl in [dict(vap="hks", alpha=0.1), dict(vap="hks", alpha=0.12), dict(vap="hksd", alpha=1.0), dict(vap="hksd", alpha=3.0)]:
                out.append(J("vdw", ar_co2(0.2), f, pa, R0, mdl, "fig10"))
    return out


def jobs_fig10():
    """Resto della griglia (le celle di fig10near sono gia' in floor_fig10near.jsonl)."""
    near = {(f, pa) for f, pa in NEAR}
    out = []
    for pa in (2.5, 1.5, 3.2, 2.0, 1.2):
        for f in (300, 250, 200, 150, 100, 80):
            if (f, pa) in near:
                continue
            for R0 in RS:
                for a in (0.04, 0.15, 0.3, 1.0):
                    out.append(J("vdw", ar_co2(0.2), f, pa, R0, dict(vap="hks", alpha=a), "fig10"))
    return out


if __name__ == "__main__":
    what = sys.argv[1]
    w = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    jobs = dict(top12=jobs_top12, top12b=jobs_top12b, h2b=jobs_h2b, h2=jobs_h2, fig10near=jobs_fig10near, fig10=jobs_fig10, fig10extra=jobs_fig10extra)[what]()
    run_pool(jobs, BASE / "data" / f"floor_{what}.jsonl", workers=w, timeout=600)
