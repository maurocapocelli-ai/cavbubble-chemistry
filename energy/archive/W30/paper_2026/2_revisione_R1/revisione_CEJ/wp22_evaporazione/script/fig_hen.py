"""WP22: figure del compito 1 (Henglein). figs/fig_hen_state.png (stato al collasso e rapporto CO/H2 contro alpha), figs/fig_hen_curves.png (CO e H2 contro y per alcuni alpha)."""
import csv
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0, str(HERE))
from wp22_lib import load  # noqa: E402

BLUE, VERM, GREY, LGREY = "#0072B2", "#D55E00", "#555555", "#BBBBBB"
plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.7, "axes.spines.top": False, "axes.spines.right": False, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
                     "figure.dpi": 150, "savefig.dpi": 300})


def read(p):
    rows = list(csv.DictReader(open(p, encoding="utf-8")))
    for r in rows:
        for k, v in r.items():
            try:
                r[k] = float(v)
            except ValueError:
                pass
    return rows


S = read(BASE / "data" / "hen_summary.csv")


def fam(eos, vap, opts="{}"):
    return sorted([r for r in S if r["eos"] == eos and r["vap"] == vap and r["opts"] == opts], key=lambda r: r["param"])


for eos in ("ideal", "vdw"):
    if not fam(eos, "beta"):
        continue
    fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.6), gridspec_kw={"wspace": 0.38})
    b, h, d = fam(eos, "beta"), fam(eos, "hks"), fam(eos, "hksd")
    # (a) piano T - x(H2O) a y = 0.2
    a = ax[0]
    a.plot([r["x_H2O_y02"] for r in b], [r["T_coll_y02"] for r in b], "-", color=GREY, lw=1.4, label=r"$\beta$ (0.3-1.2)")
    for r in b:
        if r["param"] in (0.4, 1.0, 1.2):
            a.plot(r["x_H2O_y02"], r["T_coll_y02"], "o", color=GREY, ms=4)
            a.annotate(f"{r['param']:g}", (r["x_H2O_y02"], r["T_coll_y02"]), textcoords="offset points", xytext=(4, 3), fontsize=6.5, color=GREY)
    a.plot([r["x_H2O_y02"] for r in h], [r["T_coll_y02"] for r in h], "-s", color=BLUE, lw=1.2, ms=3, label=r"HKS, $\alpha_m$ 0.005-1")
    a.plot([r["x_H2O_y02"] for r in d], [r["T_coll_y02"] for r in d], "-^", color=VERM, lw=1.2, ms=3, label=r"HKS + diffusion, $\alpha_m$ 0.02-3")
    for r in h:
        if r["param"] in (0.04, 0.1, 0.3, 1.0):
            a.annotate(f"{r['param']:g}", (r["x_H2O_y02"], r["T_coll_y02"]), textcoords="offset points", xytext=(3, -8), fontsize=6, color=BLUE)
    for r in d:
        if r["param"] in (0.04, 0.3, 1.0):
            a.annotate(f"{r['param']:g}", (r["x_H2O_y02"], r["T_coll_y02"]), textcoords="offset points", xytext=(3, 3), fontsize=6, color=VERM)
    a.set_xlabel("x(H$_2$O) at the radius minimum")
    a.set_ylabel("Temperature at the radius minimum (K)")
    a.set_title("(a) y = 0.2", fontsize=8, loc="left")
    a.legend(fontsize=6, frameon=False, loc="upper right")
    # (b) T contro alpha
    a = ax[1]
    a.semilogx([r["param"] for r in h], [r["T_coll_y02"] for r in h], "-s", color=BLUE, ms=3, lw=1.2, label="HKS")
    a.semilogx([r["param"] for r in d], [r["T_coll_y02"] for r in d], "-^", color=VERM, ms=3, lw=1.2, label="HKS + diffusion")
    for r in b:
        pass
    Tb = [r["T_coll_y02"] for r in b if r["param"] in (0.4, 1.0, 1.2)]
    a.axhspan(min(Tb), max(Tb), color=LGREY, alpha=0.5, lw=0)
    a.axhline(next(r["T_coll_y02"] for r in b if r["param"] == 1.0), color=GREY, lw=0.8, ls="--")
    a.axvspan(0.04, 1.0, color="#EEEEEE", zorder=0)
    a.set_xlabel(r"accommodation coefficient $\alpha_m$")
    a.set_ylabel("Temperature at the radius minimum (K)")
    a.set_title(r"(b) grey: $\beta$ = 0.4-1.2", fontsize=8, loc="left")
    a.legend(fontsize=6, frameon=False, loc="upper left")
    # (c) rapporto CO/H2
    a = ax[2]
    a.axhspan(1.72 * 0.85, 1.72 * 1.15, color=LGREY, alpha=0.6, lw=0)
    a.axvspan(0.04, 1.0, color="#EEEEEE", zorder=0)
    for fm, col, lab in ((h, BLUE, "HKS"), (d, VERM, "HKS + diffusion")):
        a.loglog([r["param"] for r in fm], [r["ratio_frozen"] for r in fm], "-", marker="o", ms=3, color=col, lw=1.2, label=f"{lab}, frozen")
        a.loglog([r["param"] for r in fm], [r["ratio_rebound"] for r in fm], "--", marker="s", ms=3, mfc="white", color=col, lw=1.2, label=f"{lab}, rebound")
    a.set_ylim(0.4, 12)
    a.set_yticks([0.5, 1, 2, 5, 10])
    a.set_yticklabels(["0.5", "1", "2", "5", "10"])
    a.minorticks_off()
    a.set_xlabel(r"accommodation coefficient $\alpha_m$")
    a.set_ylabel("CO$_{max}$ / H$_2$(y = 0)")
    a.set_title("(c) Henglein 1.72 ± 15% (grey)", fontsize=8, loc="left")
    a.legend(fontsize=5.5, frameon=False, loc="upper left")
    fig.savefig(BASE / "figs" / f"fig_hen_state_{eos}.png", bbox_inches="tight")
    plt.close(fig)
print("figure scritte")
