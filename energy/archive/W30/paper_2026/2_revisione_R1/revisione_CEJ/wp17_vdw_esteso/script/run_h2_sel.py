"""WP17 blocco 1 (completamento): sui punti H2 migliori (frozen per ciclo vdW V o P entro un fattore 2.5 dal minimo, al massimo 60 punti, ordinati) calcola
 - ideale per ciclo (stato P), frozen e rebound, dove manca (data/h2_idsel.csv);
 - vdW rebound per ciclo a stato V e P (data/h2_rbsel.csv).
Da lanciare dopo run_h2_full.py vdw."""
import numpy as np

from analyze_b1 import fin, records
from wp17_common import AR, OUT, run_jobs

FACT = 2.5
NMAX = 60


def selection():
    recs = records()
    vmin = min(r["E_cyc_fz_V"] for r in recs if fin(r["E_cyc_fz_V"]))
    pmin = min(r["E_cyc_fz_P"] for r in recs if fin(r["E_cyc_fz_P"]))
    s = [r for r in recs if (fin(r["E_cyc_fz_V"]) and r["E_cyc_fz_V"] < FACT * vmin) or (fin(r["E_cyc_fz_P"]) and r["E_cyc_fz_P"] < FACT * pmin)]
    s.sort(key=lambda r: min(r["E_cyc_fz_V"] if fin(r["E_cyc_fz_V"]) else 1e300, r["E_cyc_fz_P"] if fin(r["E_cyc_fz_P"]) else 1e300))
    return s[:NMAX]


def J(eos, r, **kw):
    f, pa, R = r["f_kHz"], r["PA_atm"], r["R0_um"]
    return dict(tag=f"{eos}|ArH2O_y0|{f:g}|{pa:g}|{R:g}|300|sel", label="h2sel", eos=eos, gas="ArH2O_y0", comp=AR, R0_um=R, f_kHz=f, PA_atm=pa, T=300.0, naive=False, cyc=True, **kw)


if __name__ == "__main__":
    s = selection()
    print(f"selezione: {len(s)} punti", flush=True)
    idl = [J("ideal", r, modes=(("frozen", "fz"), ("replay", "rb"))) for r in s if not (fin(r["E_cyc_fz_i"]) and fin(r["E_cyc_rb_i"]))]
    print(f"ideale per ciclo da calcolare: {len(idl)}", flush=True)
    run_jobs(idl, OUT / "h2_idsel.csv", workers=2)
    run_jobs([J("vdw", r, modes=(("replay", "rb"),), dens=("V", "P")) for r in s], OUT / "h2_rbsel.csv", workers=2)
