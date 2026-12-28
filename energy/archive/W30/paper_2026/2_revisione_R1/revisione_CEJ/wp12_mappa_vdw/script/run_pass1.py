"""WP12 pass 1: mappa del pavimento CO2->CO con vdW (Ar-CO2 y = 0.2), griglia WP3 f x PA x R0 = 1-10 um; poi punti extra della mappa di Fig. 10 (f = 26.5,30,40,60,80,250 kHz; N2 e CO2-rich a 2 atm).
Pass 1 = frozen (V e P: resa naive + per ciclo) + rebound naive solo V (cyc rebound solo sui candidati nel pass 2). 2 processi, ripartenza automatica; i punti gia' calcolati in
wp3b (stesso codice, y 0.2, vdW) sono copiati da wp3b data (key/grid/extra) in data/seed_wp3b.csv e saltati.
Uso: python run_pass1.py floor | fig10"""
import csv
import sys

from wp12_common import AR, OUT, REV, P_ATM, ar_co2, run_jobs

F_GRID = (1000, 500, 300, 200, 150, 100, 50, 20)
PA_GRID = (1.2, 1.5, 2.0, 2.5, 3.2)
R_CO2 = tuple(range(1, 11))
FIG_F = (300, 250, 200, 150, 100, 80, 60, 50, 40, 30, 26.5, 20)
FIG_R = (3, 4, 5, 6, 8, 10)


def J(gas, comp, R0, f, PA, eos="vdw", **kw):
    return dict(tag=f"{eos}|{gas}|{f:g}|{PA:g}|{R0:g}|300", label="p1", eos=eos, gas=gas, comp=comp, R0_um=R0, f_kHz=f, PA_atm=PA, T=300.0,
                modes=(("frozen", "fz"),), rb_naive_V=True, cyc=True, **kw)


def floor_jobs():
    return [J("ArCO2_y0.2", ar_co2(0.2), R, f, pa) for f in F_GRID for pa in PA_GRID for R in R_CO2]


def fig10_jobs():
    """Mappa di Fig. 10 (population_sweeps parte m): niente replay ne' per ciclo (solo resa naive frozen V e P, W)."""
    kw = dict(rb_naive_V=False, cyc=False)
    j = []
    for f in FIG_F:
        for pa in PA_GRID:
            for R in FIG_R:
                j.append(dict(J("ArCO2_y0.2", ar_co2(0.2), R, f, pa), **kw))
    for f in FIG_F:
        for gas, comp in (("N2CO2_y0.2", [1e-4, 0.7999, 0.0, 0.2]), ("CO2rich", [0.05, 0.05, 0.0, 0.9])):
            for R in FIG_R:
                j.append(dict(J(gas, comp, R, f, 2.0), **kw))
    return j


def seed():
    """copia da wp3b i run vdW identici (stesso tag) per non ripeterli"""
    out = OUT / "seed_wp3b.csv"
    tags = {j["tag"] for j in floor_jobs()}
    rows = []
    for nm in ("key", "grid", "extra"):
        for r in csv.DictReader(open(REV / "wp3b_pavimento_vdw" / "data" / f"{nm}.csv", encoding="utf-8")):
            if r["tag"] in tags and r["eos"] == "vdw" and not r.get("err", "").startswith("ERR"):
                rows.append(r)
    keys = list(rows[0].keys())
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    print("seed rows", len(rows), flush=True)
    return {r["tag"] for r in rows}


if __name__ == "__main__":
    what = sys.argv[1:] or ["floor", "fig10"]
    have = seed()
    if "floor" in what:
        run_jobs([j for j in floor_jobs() if j["tag"] not in have], OUT / "p1_floor.csv", workers=2)
    if "fig10" in what:
        run_jobs([j for j in fig10_jobs() if j["tag"] not in have and j["tag"] not in {k["tag"] for k in floor_jobs()}], OUT / "p1_fig10.csv", workers=2)
