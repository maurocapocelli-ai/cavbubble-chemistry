"""WP22: pavimento frozen CO2->CO dei 12 punti migliori contro alpha (HKS e HKS + diffusione), vdW; linea orizzontale: valore con beta = 1. figs/fig_floor_alpha.png"""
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

KWH, M_CO2 = 3.6e6, 44.0095e-3


def E_cyc(r):
    if r.get("error"):
        return float("nan")
    Ws = [r.get(f"W{k}") for k in (5, 6, 7)]
    ns = [r.get(f"CO_c{k}") for k in (5, 6, 7)]
    Tc = [r.get(f"Tc_c{k}") for k in (5, 6, 7)]
    if any(x is None or not np.isfinite(x) for x in Ws + ns):
        return float("nan")
    n = sum(max(x, 0.0) for x in ns)
    if n <= 0 or max([t for t in Tc if t is not None] or [0.0]) <= 400:
        return float("nan")
    return sum(Ws) / (n * M_CO2 * KWH)


BLUE, VERM, GREY = "#0072B2", "#D55E00", "#555555"
plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.7, "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 150, "savefig.dpi": 300})
rows = [r for r in load(BASE / "data" / "floor_top12.jsonl") + load(BASE / "data" / "floor_top12b.jsonl")
        if r["job"]["eos"] == "vdw" and abs(r["job"]["comp"][3] - 0.2) < 1e-6]
pts = sorted({(r["job"]["f"], r["job"]["PA"], r["job"]["R0"]) for r in rows})
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw={"wspace": 0.3})
for vap, col, a, ttl in (("hks", BLUE, ax[0], "(a) HKS (interface kinetics only)"), ("hksd", VERM, ax[1], "(b) HKS + diffusion layer in series")):
    curves = []
    for t in pts:
        xs, ys = [], []
        for r in rows:
            j = r["job"]
            if (j["f"], j["PA"], j["R0"]) == t and j["vap"] == vap:
                e = E_cyc(r)
                if np.isfinite(e):
                    xs.append(j["alpha"]); ys.append(e)
        o = np.argsort(xs)
        xs, ys = np.array(xs)[o], np.array(ys)[o]
        if len(xs) >= 3:
            a.plot(xs, ys, "-", color=col, lw=0.7, alpha=0.55)
            curves.append((xs, ys))
    # mediana sui 12 punti per alpha
    al = sorted({x for c in curves for x in c[0]})
    med = []
    for x in al:
        v = [c[1][list(c[0]).index(x)] for c in curves if x in c[0]]
        med.append(np.median(v) if len(v) >= 8 else np.nan)
    a.plot(al, med, "-o", color=col, lw=1.8, ms=3, label="median of the 12 best")
    mn = [min(c[1][list(c[0]).index(x)] for c in curves if x in c[0]) if sum(x in c[0] for c in curves) >= 8 else np.nan for x in al]
    a.plot(al, mn, "-s", color="black", lw=1.0, ms=2.5, label="minimum of the 12")
    b1 = [E_cyc(r) for r in rows if r["job"]["vap"] == "beta"]
    a.axhspan(min(b1), max(b1), color="#CCCCCC", alpha=0.6, lw=0)
    a.axhline(np.median(b1), color=GREY, lw=0.9, ls="--", label=r"$\beta$ = 1 (12 best: 20-23)")
    a.axvspan(0.04, 1.0, color="#EEEEEE", zorder=0)
    a.set_xscale("log"); a.set_yscale("log")
    a.set_xlabel(r"accommodation coefficient $\alpha_m$")
    a.set_ylabel("Frozen floor (kWh kg$^{-1}$ of CO$_2$)")
    a.set_title(ttl, fontsize=8, loc="left")
    a.set_ylim(5, 1e3)
    a.legend(fontsize=6.5, frameon=False, loc="upper right")
fig.savefig(BASE / "figs" / "fig_floor_alpha.png", bbox_inches="tight")
print("ok")
