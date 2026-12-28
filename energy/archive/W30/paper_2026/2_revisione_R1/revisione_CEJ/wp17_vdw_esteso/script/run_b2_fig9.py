"""WP17 blocco 2: Fig. 9a (resa per collasso e conversione contro R0) con ideale, vdW V e vdW P. Serie come wp7_fig9a.py: H2 (Ar-H2O, y = 0) a 15 e 26.5 kHz, CO (Ar-CO2 y = 0.2) a 26.5 kHz,
1.2 atm, R0 = 0.75-25 um, T liquido 300 K; resa 'naive' (collasso piu' forte nei primi 5 cicli), frozen e rebound (replay), W medio cicli 5-7 (8 cicli). Per ciclo: no.
Il pannello (b) (E_AC contro frequenza a 1.2 atm, mediana su R0 3-10 um) si ricava dai run WP12 (p1_fig10, p1_floor, seed) e dall'ideale pop_map.csv: nessun nuovo run."""
from wp17_common import AR, OUT, ar_co2, run_jobs

RS = [0.75, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 18, 20, 25]
SERIES = [("H2_15kHz", AR, 15.0), ("H2_26.5kHz", AR, 26.5), ("CO_y0.2_26.5kHz", ar_co2(0.2), 26.5)]


def jobs(eos):
    return [dict(tag=f"{eos}|fig9a|{n}|{R:g}", label=n, eos=eos, gas=("ArCO2_y0.2" if n.startswith("CO") else "ArH2O_y0"), comp=c, R0_um=R, f_kHz=f, PA_atm=1.2, T=300.0,
                 modes=(("frozen", "fz"), ("replay", "rb")), cyc=False) for n, c, f in SERIES for R in RS]


if __name__ == "__main__":
    for eos in ("vdw", "ideal"):
        run_jobs(jobs(eos), OUT / f"b2_fig9a_{eos}.csv", workers=2)
