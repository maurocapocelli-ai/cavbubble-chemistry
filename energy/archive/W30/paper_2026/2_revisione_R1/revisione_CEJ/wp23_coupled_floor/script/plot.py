"""Control figure: coupled floor against the frozen floor (same definitions, naive: W mean cycles 6-8 / yield of the strongest collapse of the first five cycles)."""
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import analyze as A

rows = A.build(A.load("results_main.jsonl") + A.load("results_grid.jsonl") + A.load("results_yvar2.jsonl"))


def fl(x):
    return float("nan") if x is None else float(x)


fig, axs = plt.subplots(1, 2, figsize=(11, 4.6))
cols = {"a_top12": "tab:blue", "a_yvar": "tab:cyan", "g_grid": "0.6", "b_henglein": "tab:orange", "c_h2": "tab:red", "d_reference": "tab:green"}
for ax, prod, title in ((axs[0], "CO", "CO$_2$ to CO (kWh/kg of CO$_2$)"), (axs[1], "H2", "H$_2$ (kWh/kg)")):
    for t in rows:
        if t.get("product") != prod or t.get("error"):
            continue
        x, y = fl(t.get("E_naive_frozen")), fl(t.get("E_cpl_fresh"))
        if not (x == x and y == y and x > 0 and y > 0) or x > 1e4:
            continue
        mk = "o" if t["eos"] == "vdw" else "s"
        ax.scatter(x, y, c=cols.get(t["group"], "k"), marker=mk, s=28, edgecolors="k", linewidths=0.4)
    xs = np.logspace(1, 3.3, 10)
    for k, ls in ((1, "-"), (2, "--"), (7, ":")):
        ax.plot(xs, k * xs, "k" + ls, lw=0.8)
        ax.text(xs[-1], k * xs[-1], f"x{k}", fontsize=8)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("frozen floor"); ax.set_ylabel("coupled floor (fresh gas)")
    ax.set_title(title, fontsize=10)
axs[0].set_xlim(12, 60); axs[0].set_ylim(30, 400)
axs[1].set_xlim(120, 1000); axs[1].set_ylim(300, 4000)
from matplotlib.lines import Line2D
h = [Line2D([], [], marker="o", ls="", color=c, label=k) for k, c in cols.items()] + [Line2D([], [], marker="o", ls="", mfc="w", color="k", label="circle vdW, square ideal")]
axs[0].legend(handles=h, fontsize=7, loc="upper left")
fig.tight_layout()
fig.savefig(A.DATA.parent / "coupled_vs_frozen_floor.png", dpi=130)
print("saved")
