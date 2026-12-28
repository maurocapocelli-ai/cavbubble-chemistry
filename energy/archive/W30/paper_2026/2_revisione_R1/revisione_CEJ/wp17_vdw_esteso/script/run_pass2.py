"""WP12 pass 2: raffinamento per ciclo sui candidati al minimo (come run_refine.py di WP3), con frozen e rebound, stato V e P (vdW) e variante ideale (stato P) dove manca.
Candidati (y = 0.2, dalla mappa di pass 1): migliori 15 per E_cyc frozen V, 10 per frozen P, 10 per rebound naive V (+6 periodici), 8 per frozen ideale (WP3); poi varianti y = 0.1 e 0.3
sui primi 8 (frozen V) e primi 4 (rebound naive V). Scrive data/cand_vdw.csv e data/cand_ideal.csv (ripartenza automatica). Uso: python run_pass2.py [max_vdw]"""
import sys

import numpy as np

from analyze_floor import build
from wp12_common import OUT, ar_co2, run_jobs


def J(eos, y, f, pa, R0):
    gas = f"ArCO2_y{y:g}"
    return dict(tag=f"{eos}|{gas}|{f:g}|{pa:g}|{R0:g}|300", label="cand", eos=eos, gas=gas, comp=ar_co2(y), R0_um=R0, f_kHz=f, PA_atm=pa, T=300.0, cyc=True)


def top(recs, key, n, cond=lambda r: True):
    s = sorted([r for r in recs if np.isfinite(r[key]) and cond(r)], key=lambda r: r[key])
    return s[:n]


def main():
    recs, V, I = build()
    base = []
    for lst in (top(recs, "E_cyc_fz_V", 15), top(recs, "E_cyc_fz_P", 10), top(recs, "E_naive_rb_V", 10), top(recs, "E_naive_rb_V", 6, lambda r: r["Wratio_v"] <= 1.5),
                top(recs, "E_cyc_fz_i", 8)):
        for r in lst:
            k = (r["f_kHz"], r["PA_atm"], r["R0_um"])
            if k not in base:
                base.append(k)
    yv = []
    for lst in (top(recs, "E_cyc_fz_V", 8), top(recs, "E_naive_rb_V", 4)):
        for r in lst:
            for y in (0.1, 0.3):
                k = (y, r["f_kHz"], r["PA_atm"], r["R0_um"])
                if k not in yv:
                    yv.append(k)
    vd, idl = [], []
    for f, pa, R in base:
        r = [x for x in recs if x["f_kHz"] == f and x["PA_atm"] == pa and x["R0_um"] == R][0]
        if not (np.isfinite(r["E_cyc_rb_V"]) and np.isfinite(r["E_cyc_rb_P"]) and np.isfinite(r["E_cyc_fz_P"])):
            vd.append(J("vdw", 0.2, f, pa, R))
        if not (np.isfinite(r["E_cyc_fz_i"]) and np.isfinite(r["E_cyc_rb_i"])):
            idl.append(J("ideal", 0.2, f, pa, R))
    for y, f, pa, R in yv:
        vd.append(J("vdw", y, f, pa, R))
        if (round(y, 3), float(f), float(pa), float(R)) not in {k for k, d in I.items() if "E_cyc_fz" in d}:
            idl.append(J("ideal", y, f, pa, R))
    print(f"candidati base {len(base)}; varianti y {len(yv)}; run vdW {len(vd)}; run ideali {len(idl)}", flush=True)
    run_jobs(vd, OUT / "cand_vdw.csv", workers=2)
    run_jobs(idl, OUT / "cand_ideal.csv", workers=2)


if __name__ == "__main__":
    main()
