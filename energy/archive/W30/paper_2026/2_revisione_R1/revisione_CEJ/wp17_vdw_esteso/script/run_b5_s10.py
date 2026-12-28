"""WP17 blocco 5: righe rimanenti di Tab. S10 con vdW (R0 = 4.5 um, 12 f x 5 PA): Ar y = 0.9, N2 y = 0.9, CO2-rich (5% Ar, 5% N2, 90% CO2). Frozen V e P, niente replay ne' per ciclo (come WP12).
Per verifica (E1) anche l'ideale con lo stesso codice (le righe ideali di WP3 s10.csv sono il confronto ufficiale)."""
import sys

from wp17_common import OUT, ar_co2, run_jobs

FS = (20, 26.5, 30, 40, 50, 60, 80, 100, 150, 200, 250, 300)
PAS = (1.2, 1.5, 2.0, 2.5, 3.2)
GASES = (("ArCO2_y0.9", ar_co2(0.9)), ("N2CO2_y0.9", [1e-4, 1 - 0.9 - 1e-4, 0.0, 0.9]), ("CO2rich_y0.9", [0.05, 0.05, 0.0, 0.9]))


def jobs(eos):
    return [dict(tag=f"{eos}|{gas}|{f:g}|{pa:g}|4.5|300", label="s10b", eos=eos, gas=gas, comp=comp, R0_um=4.5, f_kHz=f, PA_atm=pa, T=300.0, modes=(("frozen", "fz"),), cyc=False)
            for gas, comp in GASES for f in FS for pa in PAS]


if __name__ == "__main__":
    for eos in (sys.argv[1:] or ["vdw"]):
        run_jobs(jobs(eos), OUT / f"b5_s10_{eos}.csv", workers=2)
