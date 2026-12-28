"""WP22: bolle di riferimento contro alpha (HKS e HKS + diffusione), gas vdW: Tmax, x(H2O) al minimo, CO frozen relativo a beta = 1. figs/fig_ref_vdw.png"""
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
rows = list(csv.DictReader(open(BASE / "data" / "ref_table.csv", encoding="utf-8")))
for r in rows:
    for k in r:
        try:
            r[k] = float(r[k])
        except ValueError:
            pass
for eos in ("vdw", "ideal"):
    fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.5), gridspec_kw={"wspace": 0.4})
    for case, ls in (("Ar_y0.2", "-"), ("N2_y0.2", "--"), ("CO2rich_y0.9", ":")):
        sel = [r for r in rows if r["eos"] == eos and r["case"] == case]
        b1 = next(r for r in sel if r["model"] == "beta=1.0")
        for fam, col, mk in (("HKS a=", BLUE, "o"), ("HKS+diff a=", VERM, "s")):
            fm = sorted([(float(re.search(r"a=([0-9.]+)$", r["model"]).group(1)), r) for r in sel if r["model"].startswith(fam) and "[" not in r["model"]], key=lambda t: t[0])
            al = [t[0] for t in fm]
            for a, key, norm in ((ax[0], "Tmax", 1.0), (ax[1], "x_H2O", 1.0), (ax[2], "CO_frozen", b1["CO_frozen"])):
                a.plot(al, [t[1][key] / norm for t in fm], ls, color=col, marker=mk, ms=2.8, lw=1.0, label=(f"{fam[:-3]}, {case.split('_')[0]}" if a is ax[0] else None))
        for a, key, norm in ((ax[0], "Tmax", 1.0), (ax[1], "x_H2O", 1.0), (ax[2], "CO_frozen", b1["CO_frozen"])):
            a.axhline(b1[key] / norm, color=GREY, lw=0.6, ls=ls)
    for a, yl in zip(ax, ("T$_{max}$ (K)", "x(H$_2$O) at the minimum", "CO frozen / value at $\\beta$ = 1")):
        a.set_xscale("log")
        a.set_xlabel(r"accommodation coefficient $\alpha_m$")
        a.set_ylabel(yl)
        a.axvspan(0.04, 1.0, color="#EEEEEE", zorder=0)
    ax[2].set_yscale("log")
    ax[0].legend(fontsize=5.2, frameon=False, ncol=1, loc="upper left")
    ax[0].set_title("grey lines: $\\beta$ = 1", fontsize=7, loc="left")
    fig.savefig(BASE / "figs" / f"fig_ref_{eos}.png", bbox_inches="tight")
    plt.close(fig)
print("ok")
