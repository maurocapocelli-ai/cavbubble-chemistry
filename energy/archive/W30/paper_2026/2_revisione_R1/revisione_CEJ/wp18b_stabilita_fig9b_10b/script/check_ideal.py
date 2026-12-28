"""WP18b: verifica che l'ideale ricalcolato con `simulate` riproduca pop_map.csv (WP3) su 4 punti a raggi vecchi. Uscita: data/check_ideal.csv e stampa degli scarti relativi."""
import csv

from run_new import J
from wp18b_common import OUT, REV, run_jobs

POP = REV.parent.parent / "3_dati_e_script_analisi" / "data" / "pop_map.csv"
CASES = [("Ar", 30, 1.2, 4), ("Ar", 200, 2.0, 5), ("N2", 40, 2.0, 6), ("Ar", 60, 1.2, 8)]
if __name__ == "__main__":
    run_jobs([J("ideal", g, R, f, pa) for g, f, pa, R in CASES], OUT / "check_ideal.csv", workers=2)
    new = {r["tag"]: r for r in csv.DictReader(open(OUT / "check_ideal.csv", encoding="utf-8"))}
    pop = list(csv.DictReader(open(POP, encoding="utf-8")))
    for g, f, pa, R in CASES:
        t = {"Ar": "M_Ar_y0.2", "N2": "M_N2_y0.2"}[g]
        o = [r for r in pop if r["tag"] == t and float(r["f_kHz"]) == f and float(r["PA_atm"]) == pa and float(r["R0_um"]) == R][0]
        n = new[J("ideal", g, R, f, pa)["tag"]]
        print(g, f, pa, R, "W", float(n["W_J"]) / float(o["W_J"]) - 1, "CO", (float(n["CO_fz_P"]) / float(o["CO_fz"]) - 1) if n["CO_fz_P"] else "NA", "Tmax", float(n["Tmax_K"]) / float(o["Tmax_K"]) - 1)
