"""WP17 blocco 3: rebound per ciclo (replay, stato V) su tutta la mappa di 400 condizioni (Ar-CO2 y = 0.2; f 20-1000 kHz x PA 1.2-3.2 atm x R0 1-10 um), vdW. WP12 l'aveva fatto sui 101 candidati.
Si calcolano solo i punti che mancano (299), ordinati per resa frozen naive V (migliori prima), solo replay a stato V sui cicli 5-7 (niente replay naive, niente frozen).
Opzioni: `vdw` (default), `ideal [cut]` = replay per ciclo ideale (stato P) sui punti senza ideale per ciclo con E_rb(vdW V) < cut (default 300) oppure E_naive rebound ideale < cut, `vdwP [cut]` = replay stato P."""
import sys

import numpy as np

from wp17_common import OUT, W12, ar_co2, read_csv, run_jobs


def pts():
    m = read_csv(W12 / "map_vdw_vs_ideal.csv")
    return m


def fin(x):
    return isinstance(x, float) and np.isfinite(x)


def J(eos, f, pa, R, dens):
    return dict(tag=f"{eos}|ArCO2_y0.2|{f:g}|{pa:g}|{R:g}|300|rb{dens}", label="b3", eos=eos, gas="ArCO2_y0.2", comp=ar_co2(0.2), R0_um=R, f_kHz=f, PA_atm=pa, T=300.0, modes=(("replay", "rb"),), dens=(dens,),
                naive=False, cyc=True)


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "vdw"
    cut = float(sys.argv[2]) if len(sys.argv) > 2 else 300.0
    m = pts()
    if what == "vdw":
        need = [r for r in m if not fin(r["E_cyc_rb_V"])]
        need.sort(key=lambda r: r["E_naive_fz_V"] if fin(r["E_naive_fz_V"]) else 1e300)
        run_jobs([J("vdw", r["f_kHz"], r["PA_atm"], r["R0_um"], "V") for r in need], OUT / "b3_rb_vdw.csv", workers=2)
    elif what == "vdwP":
        need = [r for r in m if not fin(r["E_cyc_rb_P"])]
        need.sort(key=lambda r: r["E_naive_fz_V"] if fin(r["E_naive_fz_V"]) else 1e300)
        need = [r for r in need if fin(r["E_naive_rb_V"]) and r["E_naive_rb_V"] < cut]
        run_jobs([J("vdw", r["f_kHz"], r["PA_atm"], r["R0_um"], "P") for r in need], OUT / "b3_rb_vdwP.csv", workers=2)
    else:
        b3 = {}
        p = OUT / "b3_rb_vdw.csv"
        sys.path.insert(0, ".")
        from floor_data import E_cyc_vdw
        for r in read_csv(p):
            b3[(r["f_kHz"], r["PA_atm"], r["R0_um"])] = E_cyc_vdw(r, "rb", "V")
        need = []
        for r in m:
            k = (r["f_kHz"], r["PA_atm"], r["R0_um"])
            ev = r["E_cyc_rb_V"] if fin(r["E_cyc_rb_V"]) else b3.get(k, float("nan"))
            if not fin(r["E_cyc_rb_i"]) and ((fin(ev) and ev < cut) or (fin(r["E_naive_rb_i"]) and r["E_naive_rb_i"] < cut)):
                need.append(r)
        need.sort(key=lambda r: r["E_naive_fz_i"] if fin(r["E_naive_fz_i"]) else 1e300)
        run_jobs([J("ideal", r["f_kHz"], r["PA_atm"], r["R0_um"], "P") for r in need], OUT / "b3_rb_ideal.csv", workers=2)
