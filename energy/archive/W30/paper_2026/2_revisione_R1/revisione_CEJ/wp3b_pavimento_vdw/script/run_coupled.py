"""Cinetica accoppiata (mode='coupled', GRI-Mech 3.0, tcap 5000 K) con eos ideale e vdW: riferimento 26.5 kHz e Henglein (y = 0.2 per CO, y = 0 per H2).
Prodotto (mol/bolla) dopo 1, 2, 3, 5 cicli; il primo ciclo e' il confronto con frozen/rebound (gas fresco). Scrive data/coupled.csv. Max 2 processi.
In vdW le costanti a, b di 40 specie radicali sono stime da Lennard-Jones (WP1)."""
import csv
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from wp3b_common import AR, OUT, P_ATM, ar_co2, write_csv

PA_H = 3.22e5 / P_ATM


def one(job):
    from cavbubble import Bubble
    from cavbubble.properties import NA
    row = {k: job[k] for k in ("eos", "label", "f_kHz", "PA_atm", "R0_um", "T")}
    row["y_CO2"] = job["comp"][3]
    try:
        per = 1.0 / (job["f_kHz"] * 1e3)
        r = Bubble(job["comp"], job["R0_um"] * 1e-6, f_kHz=job["f_kHz"], PA_atm=job["PA_atm"], T_liquid=job["T"], mode="coupled", eos=job["eos"]).solve(n_cycles=5)
        nm = list(r.species)
        row["Tmax_K"], row["status"] = float(r.T.max()), int(r.status)
        for sp in ("CO", "H2"):
            j = nm.index(sp)
            for k in (1, 2, 3, 5):
                row[f"{sp}_c{k}"] = float(np.interp(k * per, r.t, r.N[j]) / NA)
    except Exception as ex:  # noqa: BLE001
        row["error"] = str(ex)[:80].replace("\n", " ")
    return row


def main():
    cases = [("reference 26.5 kHz y0.2", ar_co2(0.2), 4.5, 26.5, 1.2, 300.0), ("Henglein y0.2", ar_co2(0.2), 5, 300, PA_H, 293.15), ("Henglein y0", AR, 5, 300, PA_H, 293.15)]
    jobs = [dict(eos=e, label=lab, comp=c, R0_um=R0, f_kHz=f, PA_atm=PA, T=T) for lab, c, R0, f, PA, T in cases for e in ("ideal", "vdw")]
    with ProcessPoolExecutor(max_workers=2) as ex:
        rows = list(ex.map(one, jobs, chunksize=1))
    write_csv(OUT / "coupled.csv", rows)
    for r in rows:
        print(r, flush=True)


if __name__ == "__main__":
    main()
