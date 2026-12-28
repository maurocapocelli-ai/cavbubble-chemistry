"""Stile figure R1 (copia di figure_R1/script/figR1_common.py con percorsi di WP12): Arial 9 pt, larghezza 7.0 in, 600 dpi, stessi colori. Solo numpy + matplotlib + csv."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker as mt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
BASE = HERE.parent                                 # wp12_mappa_vdw
FIGS, DATA = BASE / "figs", BASE / "data"
FIGS.mkdir(exist_ok=True)
C_AR, C_N2, C_CO2 = "#0072B2", "#D55E00", "#009E73"
C_GRAY, C_PUR, C_BLK = "#7F7F7F", "#CC79A7", "#222222"
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"], "font.size": 9, "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5, "ytick.labelsize": 8.5, "legend.fontsize": 8, "axes.linewidth": 0.7,
    "xtick.direction": "in", "ytick.direction": "in", "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "xtick.minor.width": 0.5, "ytick.minor.width": 0.5, "xtick.top": True, "ytick.right": True,
    "axes.spines.top": True, "axes.spines.right": True, "axes.grid": False, "legend.frameon": False,
    "lines.linewidth": 1.5, "lines.markersize": 5, "mathtext.default": "regular", "savefig.dpi": 600,
})
W = 7.0


def panel(ax, tag, x=-0.17, y=1.03):
    ax.text(x, y, tag, transform=ax.transAxes, fontsize=9.5, fontweight="bold", va="bottom", ha="left")


def save(fig, name):
    fig.savefig(FIGS / name, bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)
    print("saved", FIGS / name, flush=True)


def logfmt(ax, axis="y"):
    a = ax.yaxis if axis == "y" else ax.xaxis
    lo, hi = (ax.get_ylim() if axis == "y" else ax.get_xlim())
    span = np.log10(hi / lo)
    step = max(1, int(np.ceil(span / 5)))
    a.set_major_locator(mt.LogLocator(base=10, numticks=12))
    if step > 1:
        a.set_major_locator(mt.FixedLocator([10.0 ** k for k in range(int(np.ceil(np.log10(lo))), int(np.floor(np.log10(hi))) + 1, step)]))
        a.set_minor_locator(mt.NullLocator())
    else:
        a.set_minor_locator(mt.LogLocator(base=10, subs=np.arange(2, 10), numticks=100))
    a.set_minor_formatter(mt.NullFormatter())


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def read_csv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def write_csv(rows, name):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(DATA / name, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader(); w.writerows(rows)
    print("scritto", DATA / name, flush=True)
