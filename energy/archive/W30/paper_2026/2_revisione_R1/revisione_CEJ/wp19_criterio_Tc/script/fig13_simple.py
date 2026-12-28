"""Fig. 13 per il manoscritto (versione semplice): temperatura al collasso piu' forte contro l'ampiezza rho u_th u_Fl, nuclei di 5, 10 e 20 um (Ar-CO2 y = 0.2, P_in = 427.5 kPa, u_th = 29.12 m/s).
Linea continua = pavimento Pv (riferimento 4.55 kHz); tratteggio con quadrati = pavimento -50 kPa, MEDIANA di 7 varianti della fluttuazione (frequenza 4.1-5.0 kHz, segno, ritardo T/4-3T/4).
Bande min-max e curve singole: Fig. S7 (wp18a_fluttuazione/figs/fig13_v3.png e fig13_v3_members.png). Dati: wp18a_fluttuazione/data/ensemble_summary.csv. Uscita: figs/fig13_simple.png"""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mt
from matplotlib.lines import Line2D

HD = Path(__file__).resolve().parent
SRC = HD.parents[1] / "wp18a_fluttuazione" / "data" / "ensemble_summary.csv"
FIGS = HD.parent / "figs"
FIGS.mkdir(exist_ok=True)
C_AR, C_N2, C_CO2, C_GRAY, C_BLK = "#0072B2", "#D55E00", "#009E73", "#7F7F7F", "#222222"
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"], "font.size": 9, "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5, "ytick.labelsize": 8.5, "legend.fontsize": 8, "axes.linewidth": 0.7,
    "xtick.direction": "in", "ytick.direction": "in", "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "xtick.minor.width": 0.5, "ytick.minor.width": 0.5, "xtick.top": True, "ytick.right": True,
    "axes.grid": False, "legend.frameon": False, "lines.linewidth": 1.5, "mathtext.default": "regular", "savefig.dpi": 600})
S = list(csv.DictReader(open(SRC, newline="", encoding="utf-8")))
rho = 1000.0
fig, a = plt.subplots(1, 1, figsize=(4.5, 3.4))
for R0, c in ((5, C_AR), (10, C_CO2), (20, C_N2)):
    pv = sorted((float(r["amp_kPa"]), float(r["Tref_K"])) for r in S if r["floor"] == "Pv" and int(float(r["R0_um"])) == R0 and float(r["amp_kPa"]) > 0)
    t5 = sorted((float(r["amp_kPa"]), float(r["Tmed_K"])) for r in S if r["floor"] == "-50 kPa" and int(float(r["R0_um"])) == R0 and float(r["amp_kPa"]) > 0)
    z = 3 + 5.0 / R0
    a.plot([p[0] for p in t5], [p[1] / 1e3 for p in t5], ls="--", marker="s", color=c, ms=2.8, lw=1.0, zorder=z)
    a.plot([p[0] for p in pv], [p[1] / 1e3 for p in pv], ls="-", marker="o", color=c, ms=3, lw=1.5, zorder=z)
a.axvline(rho * 2.55 ** 2 / 1e3, color=C_BLK, ls=":", lw=0.9)
a.text(rho * 2.55 ** 2 / 1e3, 1.015, "ρu'² = 6.5 kPa", fontsize=6.5, ha="center", va="bottom", transform=a.get_xaxis_transform())
a.axvline(rho * 29.12 * 2.55 / 1e3, color=C_BLK, ls="--", lw=0.9)
a.text(rho * 29.12 * 2.55 / 1e3, 1.015, "code: 74 kPa", fontsize=6.5, ha="center", va="bottom", transform=a.get_xaxis_transform())
a.set_xscale("log"); a.set_xlim(0.35, 250)
a.set_xlabel("Fluctuation amplitude ρu$_{th}$u$_{Fl}$ (kPa)")
a.set_ylabel("Temperature at strongest collapse (10$^3$ K)", fontsize=8.5)
a.set_xticks([1, 3, 10, 30, 100]); a.set_xticklabels(["1", "3", "10", "30", "100"]); a.xaxis.set_minor_formatter(mt.NullFormatter())
a.set_ylim(0, 5.2)
h1 = [Line2D([], [], color=c, lw=1.6, marker="o", ms=3, label=f"R$_0$ = {R0:g} μm") for R0, c in ((5, C_AR), (10, C_CO2), (20, C_N2))]
h2 = [Line2D([], [], color=C_GRAY, lw=1.5, ls="-", label="floor P$_v$"), Line2D([], [], color=C_GRAY, lw=1.0, ls="--", marker="s", ms=2.8, label="floor −50 kPa (median)")]
l1 = a.legend(handles=h1, loc="upper left", handlelength=1.6, fontsize=6.5, bbox_to_anchor=(0.0, 1.0))
a.add_artist(l1)
a.legend(handles=h2, loc="upper left", handlelength=1.8, fontsize=6.5, bbox_to_anchor=(0.0, 0.84))
fig.savefig(FIGS / "fig13_simple.png", bbox_inches="tight", pad_inches=0.04)
print("saved", FIGS / "fig13_simple.png")
