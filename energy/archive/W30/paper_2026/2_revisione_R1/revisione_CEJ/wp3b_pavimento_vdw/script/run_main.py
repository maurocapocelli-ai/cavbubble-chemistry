"""Run principali WP3b: ideale e vdW (stato chimico V e P) sui punti chiave e sulla mini-griglia.
Uso: python run_main.py key grid   (scrive data/key.csv, data/grid.csv; ripartenza automatica; 2 processi)"""
import sys

from wp3b_common import AR, OUT, P_ATM, ar_co2, run_jobs

PA_H = 3.22e5 / P_ATM                     # Henglein: 3.22 bar = 3.178 atm


def J(eos, gas, comp, R0, f, PA, T=300.0, label=""):
    return dict(tag=f"{eos}|{gas}|{f:g}|{PA:g}|{R0:g}|{T:g}", label=label, eos=eos, gas=gas, comp=comp, R0_um=R0, f_kHz=f, PA_atm=PA, T=T)


def key_points():
    pts = []
    # (a) riferimento
    pts.append(("ArCO2_y0.2", ar_co2(0.2), 4.5, 26.5, 1.2, 300.0, "a: reference 26.5 kHz"))
    # (b) minimi del pavimento CO2->CO di WP3
    pts.append(("ArCO2_y0.2", ar_co2(0.2), 3, 500, 2.0, 300.0, "b: min frozen y0.2"))
    pts.append(("ArCO2_y0.1", ar_co2(0.1), 6, 300, 2.0, 300.0, "b: min frozen y0.1 (global)"))
    pts.append(("ArCO2_y0.2", ar_co2(0.2), 5, 300, 2.5, 300.0, "b: min rebound y0.2"))
    pts.append(("ArCO2_y0.2", ar_co2(0.2), 5, 200, 1.5, 300.0, "b: naive min 200/1.5/5"))
    pts.append(("ArCO2_y0.2", ar_co2(0.2), 6, 150, 1.5, 300.0, "b: 150/1.5/6"))
    # (c) H2, Ar-H2O
    pts.append(("ArH2O_y0", AR, 16, 200, 3.2, 300.0, "c: H2 min frozen/rebound"))
    pts.append(("ArH2O_y0", AR, 8, 200, 1.5, 300.0, "c: H2 min periodic"))
    pts.append(("ArH2O_y0", AR, 6, 300, 2.0, 300.0, "c: H2 300/2/6"))
    pts.append(("ArH2O_y0", AR, 5, 300, PA_H, 293.15, "c: H2 Henglein"))
    pts.append(("ArH2O_y0", AR, 14, 140, 1.727, 293.15, "c: H2 Merouani-Hamdaoui 140 kHz"))
    # (d) Henglein CO (y = 0.2)
    pts.append(("ArCO2_y0.2", ar_co2(0.2), 5, 300, PA_H, 293.15, "d: Henglein CO y0.2"))
    jobs = []
    for gas, comp, R0, f, PA, T, lab in pts:
        for eos in ("ideal", "vdw"):
            jobs.append(J(eos, gas, comp, R0, f, PA, T, lab))
    return jobs


def grid_points():
    jobs, have = [], {j["tag"] for j in key_points()}      # i punti gia' in key.csv non si ripetono (l'analisi unisce key e grid)
    for f in (150, 200, 300, 500):
        for PA in (1.5, 2.0, 2.5, 3.2):
            for R0 in (3, 4, 5, 6, 8):
                for eos in ("ideal", "vdw"):
                    j = J(eos, "ArCO2_y0.2", ar_co2(0.2), R0, f, PA, 300.0, "grid CO2 y0.2")
                    if j["tag"] not in have:
                        jobs.append(j)
    return jobs


def extra_points():
    """Estensione: punti quasi-minimo del pavimento di WP3 fuori dalla mini-griglia (R0 2, 7, 9, 10 um; 100 kHz; 1000 kHz) e mini-griglia H2 attorno ai minimi (150-200 kHz, 3.2 atm, R0 14-22.5 um)."""
    co2 = [(500, 2, 2), (150, 1.5, 2), (100, 1.5, 7), (150, 1.5, 7), (200, 2, 9), (100, 1.2, 10), (300, 3.2, 10), (100, 1.5, 10), (300, 3.2, 9), (1000, 2.5, 2),
           (200, 1.5, 7), (200, 2, 7), (300, 2, 7), (300, 2.5, 7), (500, 2, 3.5), (400, 2, 3), (400, 2.5, 4)]
    h2 = [(150, 3.2, 20), (150, 3.2, 18), (200, 3.2, 14), (200, 3.2, 18), (150, 3.2, 22.5), (200, 2, 9), (150, 1.5, 8), (100, 1.5, 10), (200, 3.2, 20), (300, 3.2, 9), (200, 2.5, 12)]
    jobs, have = [], {j["tag"] for j in key_points()} | {j["tag"] for j in grid_points()}
    for lab, comp, gas, pts in (("extra CO2 y0.2", ar_co2(0.2), "ArCO2_y0.2", co2), ("extra H2", AR, "ArH2O_y0", h2)):
        for f, PA, R0 in pts:
            for eos in ("ideal", "vdw"):
                j = J(eos, gas, comp, R0, f, PA, 300.0, lab)
                if j["tag"] not in have:
                    jobs.append(j)
                    have.add(j["tag"])
    return jobs


SETS = dict(key=key_points, grid=grid_points, extra=extra_points)

if __name__ == "__main__":
    for name in sys.argv[1:] or list(SETS):
        run_jobs(SETS[name](), OUT / f"{name}.csv", workers=2)
