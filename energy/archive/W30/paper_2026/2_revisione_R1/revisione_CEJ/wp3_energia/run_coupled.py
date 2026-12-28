"""Cinetica accoppiata (mode='coupled') nei punti di minimo del pavimento e nei casi di riferimento: prodotto dopo 1, 2, 3, 5 cicli accoppiati confrontato con frozen e rebound
dello stesso run einstein (gas fresco). Il pavimento 'coupled' e' E_floor,frozen x (n_frozen / n_c1) (primo ciclo, gas fresco; vedi a4_coupled_scenario.py per la discussione).
Uso: python run_coupled.py   (dopo run_grid.py floor_*; legge data/floor_minima.csv e data/floor_all.csv). Max 3 processi. Scrive data/coupled_minima.csv.
Costo: ~30-60 s per caso."""
import csv
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from wp3_common import AR, OUT, P_ATM, ar_co2, read_csv, write_csv


def one(job):
    from cavbubble import Bubble, post_collapse
    from cavbubble.properties import NA
    lab, comp, R0, f, PA, T = job["label"], job["comp"], job["R0_um"] * 1e-6, job["f_kHz"], job["PA_atm"], job.get("T", 300.0)
    row = dict(label=lab, f_kHz=f, PA_atm=PA, R0_um=job["R0_um"], y_CO2=comp[3], T_liquid=T)
    try:
        per = 1.0 / (f * 1e3)
        e = Bubble(comp, R0, f_kHz=f, PA_atm=PA, T_liquid=T).solve(n_cycles=5).profile()
        for mode, key in (("frozen", "frozen"), ("replay", "rebound")):
            x = post_collapse(e, mode, f_Hz=f * 1e3)
            row["CO_" + key], row["H2_" + key] = x["mol_CO"], x["mol_H2"]
        r = Bubble(comp, R0, f_kHz=f, PA_atm=PA, T_liquid=T, mode="coupled").solve(n_cycles=5)
        nm = list(r.species)
        for sp in ("CO", "H2"):
            j = nm.index(sp)
            for k in (1, 2, 3, 5):
                row[f"{sp}_c{k}"] = float(np.interp(k * per, r.t, r.N[j]) / NA)
    except Exception as ex:  # noqa: BLE001
        row["error"] = str(ex)[:80].replace("\n", " ")
    return row


def main():
    jobs = [dict(label="reference Ar-CO2 y=0.2", comp=ar_co2(0.2), R0_um=4.5, f_kHz=26.5, PA_atm=1.2),
            dict(label="H2 MH optimum 140 kHz R0 14 (293 K)", comp=AR, R0_um=14, f_kHz=140, PA_atm=1.727, T=293.15)]
    rp = OUT / "floor_refined_minima.csv"
    if rp.exists():
        for m in read_csv(rp):
            if m["mode"] != "frozen" or m["criterion"] not in ("all", "periodic (W max/min<=1.5)") or m["group"].startswith("CO2->CO, y free"):
                continue
            h2 = m["group"].startswith("H2")
            if any(abs(j["R0_um"] - m["R0_um"]) < 1e-9 and j["f_kHz"] == m["f_kHz"] and j["PA_atm"] == m["PA_atm"] and j["comp"][3] == (0.0 if h2 else m["y_CO2"]) for j in jobs):
                continue
            jobs.append(dict(label=f"refined min {m['group']} [{m['criterion']}]", comp=AR if h2 else ar_co2(m["y_CO2"]), R0_um=m["R0_um"], f_kHz=m["f_kHz"], PA_atm=m["PA_atm"]))
    mp = OUT / "floor_minima.csv"
    if mp.exists():
        seen = set()
        for m in read_csv(mp):
            if m["mode"] != "frozen" or m["criterion"] not in ("all", "Mach<=1"):
                continue
            h2 = m["group"].startswith("H2")
            key = (h2, m["f_kHz"], m["PA_atm"], m["R0_um"], m["y_CO2"])
            if key in seen:
                continue
            seen.add(key)
            jobs.append(dict(label=f"floor min {m['group']} [{m['criterion']}]", comp=AR if h2 else ar_co2(m["y_CO2"]), R0_um=m["R0_um"], f_kHz=m["f_kHz"], PA_atm=m["PA_atm"]))
    # integrazione: i 3 migliori per frequenza vicina al minimo (da floor_all.csv) per CO2 y=0.2 e H2
    ap = OUT / "floor_all.csv"
    if ap.exists():
        rows = [r for r in read_csv(ap) if r["mode"] == "frozen" and np.isfinite(r["E_floor"]) and r["E_floor"] > 0]
        for lab, sel in (("co2 y0.2", lambda r: r["product"] != "H2" and abs(r["y_CO2"] - 0.2) < 1e-9), ("h2", lambda r: r["product"] == "H2")):
            for r in sorted([r for r in rows if sel(r)], key=lambda r: r["E_floor"])[:4]:
                if not any(abs(j["R0_um"] - r["R0_um"]) < 1e-9 and j["f_kHz"] == r["f_kHz"] and j["PA_atm"] == r["PA_atm"] and j["comp"][3] == r["y_CO2"] for j in jobs):
                    jobs.append(dict(label=f"floor near-min {lab}", comp=AR if lab == "h2" else ar_co2(r["y_CO2"]), R0_um=r["R0_um"], f_kHz=r["f_kHz"], PA_atm=r["PA_atm"]))
    print(len(jobs), "casi accoppiati", flush=True)
    with ProcessPoolExecutor(max_workers=3) as ex:
        rows = list(ex.map(one, jobs, chunksize=1))
    write_csv(OUT / "coupled_minima.csv", rows)
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
