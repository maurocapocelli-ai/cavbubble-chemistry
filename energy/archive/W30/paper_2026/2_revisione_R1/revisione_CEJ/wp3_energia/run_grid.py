"""Lancia le griglie di simulazioni del WP3 (max 3 processi). Uso: python run_grid.py scenario s10 floor_co2 floor_h2 floor_yscan
Ogni insieme scrive data/<nome>.csv (ripartenza automatica). Vedi wp3_common.py per CAVBUBBLE_ROOT / WP3_OUT."""
import sys

from wp3_common import AR, OUT, P_ATM, ar_co2, n2_co2, run_jobs

F_GRID = (20, 50, 100, 150, 200, 300, 500, 1000)
PA_GRID = (1.2, 1.5, 2.0, 2.5, 3.2)
R_CO2 = tuple(range(1, 11))                                   # um
R_H2 = tuple(range(1, 11)) + (12, 14, 16, 18, 20, 22.5, 25)


def job(gas, comp, R0, f, PA, T=300.0, P0=P_ATM):
    return dict(tag=f"{gas}|{f:g}|{PA:g}|{R0:g}|{T:g}", gas=gas, comp=comp, R0_um=R0, f_kHz=f, PA_atm=PA, T=T, P0=P0)


def set_scenario():
    """Casi di riferimento con le condizioni originali dei calcoli del manoscritto (T e P_A da energy_cap_cases.py)."""
    j = [job("ArCO2_y0.2", ar_co2(0.2), 4.5, 26.5, 1.2, 300.0)]
    PAh = 3.22e5 / P_ATM
    j += [job("ArCO2_y0.2", ar_co2(0.2), 5, 300, PAh, 293.15), job("ArH2O_y0", AR, 5, 300, PAh, 293.15)]
    j += [job("ArH2O_y0", AR, 14, 140, 1.727, 293.15), job("ArH2O_y0", AR, 5, 355, 1.727, 293.15)]
    j += [job("ArH2O_y0", AR, 14, 140, 1.727, 300.0), job("ArH2O_y0", AR, 5, 355, 1.727, 300.0)]
    j += [job("ArH2O_y0", AR, 20, 20, 5.618036748645769, 293.15), job("ArH2O_y0", AR, 20, 20, 1.177, 293.15)]
    # scansione del raggio a 140 kHz, 1.727 atm (raggio ottimo di Merouani-Hamdaoui) a 293.15 K
    j += [job("ArH2O_y0", AR, R, 140, 1.727, 293.15) for R in (5, 8, 10, 12, 13, 14, 15, 16, 18, 20)]
    return j


REGIMES = {"Ar_y0p2": ar_co2(0.2), "N2_y0p2": n2_co2(0.2), "Ar_y0p9": ar_co2(0.9), "N2_y0p9": n2_co2(0.9), "CO2rich_y0p9": [0.05, 0.05, 0.0, 0.9]}


def set_s10(only_ar=False):
    """Griglia della Tab. S10 (R0 = 4.5 um, 12 frequenze x 5 ampiezze x 5 gas), con W e rese rigenerati."""
    fs = (20, 26.5, 30, 40, 50, 60, 80, 100, 150, 200, 250, 300)
    return [job(g, c, 4.5, f, pa) for g, c in REGIMES.items() if (g == "Ar_y0p2" or not only_ar) for f in fs for pa in PA_GRID]


def set_floor_co2():
    return [job("ArCO2_y0.2", ar_co2(0.2), R, f, pa) for f in F_GRID for pa in PA_GRID for R in R_CO2]


def set_floor_h2():
    """Griglia H2. Per limitare il tempo di calcolo si omettono (20 kHz, PA >= 2 atm) e (50 kHz, PA >= 2.5 atm): per CO2 a queste condizioni E_floor >= 3.3e3 e 1.6e3 kWh/kg (floor_co2.csv),
    cioe' oltre 100 volte il minimo; la scelta e' dichiarata nel report. Ordine: frequenze decrescenti (i casi a bassa f sono i piu' lenti)."""
    skip = lambda f, pa: (f == 20 and pa >= 2.0) or (f == 50 and pa >= 2.5)  # noqa: E731
    return [job("ArH2O_y0", AR, R, f, pa) for f in sorted(F_GRID, reverse=True) for pa in PA_GRID for R in R_H2 if not skip(f, pa)]


def set_floor_yscan():
    return [job(f"ArCO2_y{y:g}", ar_co2(y), R, f, pa) for y in (0.3, 0.1, 0.05, 0.4) for f in F_GRID for pa in PA_GRID for R in R_CO2]


def set_popmap():
    """Rigenera la mappa di Fig. 10 (equivalente a population_sweeps.py parte m): Ar-CO2 y=0.2 su 12 f x 5 PA x R0 = 3,4,5,6,8,10 um; N2 y=0.2 e CO2-rich (y=0.9) a 2 atm. Scrive data/popmap.csv (usare WP3_POPMAP=data/popmap.csv in a1 e a3)."""
    fs = (20, 26.5, 30, 40, 50, 60, 80, 100, 150, 200, 250, 300)
    Rs = (3, 4, 5, 6, 8, 10)
    j = [job("M_Ar_y0.2", ar_co2(0.2), R, f, pa) for f in fs for pa in PA_GRID for R in Rs]
    j += [job(g, c, R, f, 2.0) for f in fs for g, c in (("M_N2_y0.2", n2_co2(0.2)), ("M_CO2rich", [0.05, 0.05, 0.0, 0.9])) for R in Rs]
    return j


SETS = dict(popmap=set_popmap, scenario=set_scenario, s10=set_s10, s10_ar=lambda: set_s10(True), floor_co2=set_floor_co2, floor_h2=set_floor_h2, floor_yscan=set_floor_yscan)

if __name__ == "__main__":
    for name in sys.argv[1:] or list(SETS):
        run_jobs(SETS[name](), OUT / f"{name}.csv", workers=3)
