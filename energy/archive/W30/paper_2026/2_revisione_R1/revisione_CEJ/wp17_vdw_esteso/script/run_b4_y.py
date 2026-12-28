"""WP17 blocco 4: varianti y = 0.05, 0.1, 0.3, 0.4 dei 12 punti migliori (frozen per ciclo vdW V, y = 0.2, tutta la mappa) del pavimento CO2->CO: ideale (stato P) e vdW (V e P), frozen e rebound per ciclo.
I run gia' presenti in WP12 (cand_vdw.csv, cand_ideal.csv) vengono copiati in data/b4_seed_*.csv e non ripetuti."""
import csv

import numpy as np

from wp17_common import KEYS, OUT, W12, ar_co2, read_csv, run_jobs

YS = (0.05, 0.1, 0.3, 0.4)


def top12():
    m = [r for r in read_csv(W12 / "map_vdw_vs_ideal.csv") if isinstance(r["E_cyc_fz_V"], float) and np.isfinite(r["E_cyc_fz_V"])]
    m.sort(key=lambda r: r["E_cyc_fz_V"])
    return m[:12]


def J(eos, y, f, pa, R):
    gas = f"ArCO2_y{y:g}"
    return dict(tag=f"{eos}|{gas}|{f:g}|{pa:g}|{R:g}|300", label="b4", eos=eos, gas=gas, comp=ar_co2(y), R0_um=R, f_kHz=f, PA_atm=pa, T=300.0, cyc=True)


if __name__ == "__main__":
    have = {}
    for nm in ("cand_vdw.csv", "cand_ideal.csv"):
        for r in csv.DictReader(open(W12 / nm, encoding="utf-8")):
            if not r["err"].startswith("ERR"):
                have[r["tag"]] = r
    for eos in ("vdw", "ideal"):
        with open(OUT / f"b4_seed_{eos}.csv", "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=KEYS, extrasaction="ignore")
            w.writeheader()
            w.writerows(r for r in have.values() if r["eos"] == eos)
    t = top12()
    for eos in ("vdw", "ideal"):
        js = [J(eos, y, r["f_kHz"], r["PA_atm"], r["R0_um"]) for y in (0.05, 0.4, 0.1, 0.3) for r in t]
        if eos == "ideal":    # ideale a y = 0.2 per ciclo dove manca (WP3 refine.csv / candidati)
            js += [J("ideal", 0.2, r["f_kHz"], r["PA_atm"], r["R0_um"]) for r in t if not (isinstance(r["E_cyc_fz_i"], float) and np.isfinite(r["E_cyc_fz_i"]) and isinstance(r["E_cyc_rb_i"], float) and np.isfinite(r["E_cyc_rb_i"]))]
        js = [j for j in js if j["tag"] not in have]
        print(eos, "da calcolare", len(js), flush=True)
        run_jobs(js, OUT / f"b4_new_{eos}.csv", workers=2)
