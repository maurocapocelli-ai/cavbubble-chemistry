"""WP22: minimo (sulle celle valutate) della mediana su R0 = 3-10 um di E_AC (Fig. 10, Ar-CO2 y = 0.2, vdW, Iac ~ PA^2, tetto di potenza) contro alpha. figs/fig10_min_alpha.png"""
import csv
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
BLUE, VERM, GREY = "#0072B2", "#D55E00", "#555555"
plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.7, "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 150, "savefig.dpi": 300})
rows = list(csv.DictReader(open(BASE / "data" / "fig10_cells.csv", encoding="utf-8")))
mins = {}
for r in rows:
    try:
        e = float(r["E_coh_median"])
    except ValueError:
        continue
    if not np.isfinite(e):
        continue
    if r["model"] not in mins or e < mins[r["model"]][0]:
        mins[r["model"]] = (e, float(r["f"]), float(r["PA"]))
fig, a = plt.subplots(1, 1, figsize=(3.6, 2.8))
for pref, col, mk, lab in (("HKS a=", BLUE, "o", "HKS"), ("HKS+diff a=", VERM, "s", "HKS + diffusion")):
    pts = sorted((float(re.search(r"a=([0-9.]+)$", m).group(1)), v[0]) for m, v in mins.items() if m.startswith(pref))
    if pts:
        a.plot([p[0] for p in pts], [p[1] for p in pts], "-" + mk, color=col, ms=3.5, lw=1.2, label=lab)
b1 = mins.get("beta=1")
if b1:
    a.axhline(b1[0], color=GREY, ls="--", lw=0.9, label=r"$\beta$ = 1 (%.0f)" % b1[0])
a.axhspan(70, 80, color="#CCCCCC", alpha=0.5, lw=0)
a.axvspan(0.04, 1.0, color="#EEEEEE", zorder=0)
a.set_xscale("log"); a.set_yscale("log")
a.set_xlabel(r"accommodation coefficient $\alpha_m$")
a.set_ylabel("Min. over cells of the median $E_{AC}$\n(kWh kg$^{-1}$ of CO$_2$)")
a.legend(fontsize=6.5, frameon=False)
fig.savefig(BASE / "figs" / "fig10_min_alpha.png", bbox_inches="tight")
print({k: (round(v[0], 1), v[1], v[2]) for k, v in sorted(mins.items())})
