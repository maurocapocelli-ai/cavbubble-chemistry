"""Raffinamento del pavimento con una contabilita' coerente per ciclo.
Problema: la griglia di run_grid.py usa, come nel manoscritto, la resa del collasso piu' forte nei primi 5 cicli e W mediato sui cicli 5-7. Se la risposta della bolla non e' periodica
(W_ratio = max/min di W tra cicli >> 1: sub-armoniche, raddoppio di periodo, caos) la resa del collasso piu' forte sovrastima la resa per ciclo e il pavimento risulta troppo basso.
Qui, per i casi candidati al minimo (migliori della griglia per E_floor e migliori tra quelli periodici) e per le varianti di y (0.05, 0.1, 0.3, 0.4) nelle stesse posizioni, si calcola
    E_floor,cyc = (W5 + W6 + W7) / ((n5 + n6 + n7) M)
dove n_k e' la resa (frozen o rebound) del collasso piu' profondo (minimo di raggio) del ciclo k = 5, 6, 7 della stessa traiettoria di 8 cicli.
Uso: python run_refine.py   (legge data/floor_all.csv; scrive data/refine.csv, ripartenza automatica; max 3 processi)."""
import csv
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from wp3_common import AR, KWH, M_CO2, M_H2, OUT, P_ATM, ar_co2, finite_pos, read_csv

N_TOP, N_TOP_PERIODIC, N_Y = 25, 15, 12      # candidati per prodotto; varianti di y solo per i primi N_Y
YS = (0.1, 0.3)
KEYS = ["tag", "gas", "R0_um", "f_kHz", "PA_atm", "y_CO2", "T_liquid", "max_Mach", "W5", "W6", "W7", "n_fz5", "n_fz6", "n_fz7", "n_rb5", "n_rb6", "n_rb7", "Tc5", "Tc6", "Tc7", "err", "error"]


def simulate_cycles(job):
    from cavbubble import Bubble, post_collapse
    from cavbubble.properties import C_L
    comp, R0, f, PA = job["comp"], job["R0_um"] * 1e-6, job["f_kHz"], job["PA_atm"]
    T, P0 = job.get("T", 300.0), P_ATM
    row = {k: job.get(k) for k in ("tag", "gas", "R0_um", "f_kHz", "PA_atm")}
    row.update(y_CO2=comp[3], T_liquid=T)
    err = []
    try:
        b = Bubble(comp, R0, f_kHz=f, PA_atm=PA, P0=P0, T_liquid=T)
        r = b.solve(n_cycles=8)
        per = 1.0 / (f * 1e3)
        prof = r.profile()
        row["max_Mach"] = float(np.abs(r.Rdot).max() / C_L)
        for k in (5, 6, 7):
            m = (r.t >= k * per) & (r.t <= (k + 1) * per)
            V = 4 / 3 * np.pi * r.R[m] ** 3
            Pi = b.forcing(r.t[m])
            row[f"W{k}"] = float(abs(np.sum(0.5 * (Pi[1:] + Pi[:-1]) * np.diff(V)) - P0 * (V[-1] - V[0])))
            idx = np.where(m)[0]
            i = int(idx[np.argmin(r.R[idx])])
            for tag2, mode in (("fz", "frozen"), ("rb", "replay")):
                try:
                    x = post_collapse(prof, mode, f_Hz=f * 1e3, index=i)
                    row[f"n_{tag2}{k}"] = x["mol_CO"] if comp[3] > 0 else x["mol_H2"]
                    if comp[3] > 0 and job["gas"].startswith("ArH2O"):
                        row[f"n_{tag2}{k}"] = x["mol_H2"]
                    row[f"Tc{k}"] = x["T_collapse_K"]
                    if job["gas"].startswith("ArH2O"):
                        row[f"n_{tag2}{k}"] = x["mol_H2"]
                except Exception as e:  # noqa: BLE001
                    err.append(f"{tag2}{k}:{str(e)[:25]}".replace("\n", " "))
    except Exception as e:  # noqa: BLE001
        row["error"] = str(e)[:60].replace("\n", " ")
    row["err"] = ";".join(err)
    return row


def pick_jobs():
    rows = [r for r in read_csv(OUT / "floor_all.csv") if r["mode"] == "frozen" and finite_pos(r["E_floor"])]
    jobs, seen = [], set()

    def add(r, y=None):
        h2 = r["product"] == "H2"
        yy = 0.0 if h2 else (r["y_CO2"] if y is None else y)
        key = (h2, r["f_kHz"], r["PA_atm"], r["R0_um"], yy)
        if key in seen:
            return
        seen.add(key)
        gas = "ArH2O_y0" if h2 else f"ArCO2_y{yy:g}"
        jobs.append(dict(tag=f"{gas}|{r['f_kHz']:g}|{r['PA_atm']:g}|{r['R0_um']:g}|300", gas=gas, comp=AR if h2 else ar_co2(yy), R0_um=r["R0_um"], f_kHz=r["f_kHz"], PA_atm=r["PA_atm"], T=300.0))

    for lab, sel in (("co2", lambda r: r["product"] != "H2" and abs(r["y_CO2"] - 0.2) < 1e-9), ("h2", lambda r: r["product"] == "H2")):
        s = sorted([r for r in rows if sel(r)], key=lambda r: r["E_floor"])
        sp = [r for r in s if r["W_ratio"] <= 1.5]
        for i, r in enumerate(s[:N_TOP] + sp[:N_TOP_PERIODIC]):
            add(r)
            if lab == "co2" and (i < N_Y or (i >= N_TOP and i - N_TOP < N_Y // 2)):
                for y in YS:
                    add(r, y)
    return jobs


def main():
    jobs = pick_jobs()
    out = OUT / "refine.csv"
    done = set()
    if out.exists():
        done = {r["tag"] for r in csv.DictReader(open(out, encoding="utf-8"))}
    todo = [j for j in jobs if j["tag"] not in done]
    print(f"refine: {len(jobs)} job, {len(todo)} da fare", flush=True)
    new = not out.exists()
    with open(out, "a", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=KEYS, extrasaction="ignore")
        if new:
            w.writeheader()
        with ProcessPoolExecutor(max_workers=3) as ex:
            for i, row in enumerate(ex.map(simulate_cycles, todo, chunksize=1)):
                w.writerow(row)
                if i % 10 == 0:
                    fh.flush()
                    print(f"  {i + 1}/{len(todo)}", flush=True)


if __name__ == "__main__":
    main()
