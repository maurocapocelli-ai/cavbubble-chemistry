"""Stile e utilita' comuni per le figure finali (R1, 'final'). Solo grafica: i dati vengono letti dalle stesse sorgenti degli script originali.
Larghezze: W1 = 90 mm (una colonna), W2 = 190 mm (due colonne). Font Arial 7 pt (>= 7 pt alla larghezza finale), 600 dpi, sfondo bianco.
Palette Okabe-Ito coerente: Ar blu, N2 arancio, CO2-rich verde; gas ideale tratteggiato, van der Waals continuo."""
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker as mt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
FINAL = HERE.parent                      # figure_R1/final
R1 = FINAL.parent                        # figure_R1
REV = R1.parent                          # revisione_CEJ
PAPER = REV.parent.parent                # paper_2026   (REV = .../2_revisione_R1/revisione_CEJ)
ROOT = PAPER.parent                      # radice progetto
DATA_OLD = PAPER / "3_dati_e_script_analisi" / "data"
SIM = ROOT / "ARCHIVIO_versioni_vecchie" / "06_modelli_e_lavori_precedenti" / "work_oct2_extract" / "work_cavbubble" / "simulations"
WP3, WP4 = REV / "wp3_energia" / "data", REV / "wp4_idrodinamica" / "data"
sys.path.insert(0, str(PAPER / "3_dati_e_script_analisi" / "script"))
sys.path.insert(0, str(PAPER / "3_dati_e_script_analisi"))

C_AR, C_N2, C_CO2 = "#0072B2", "#D55E00", "#009E73"
C_GRAY, C_PUR, C_BLK, C_SKY, C_AMB = "#7F7F7F", "#CC79A7", "#222222", "#56B4E9", "#E69F00"
BLUES = ["#9CC9E8", "#3A8CC8", "#0A3F6E"]          # tre livelli di blu (Ar-CO2) per parametri numerici (Pin, R0, ...)
KWH = 3.6e6
W1, W2 = 90 / 25.4, 190 / 25.4

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"], "font.size": 7, "axes.labelsize": 7.5,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7, "axes.linewidth": 0.6,
    "xtick.direction": "in", "ytick.direction": "in", "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.minor.width": 0.4, "ytick.minor.width": 0.4, "xtick.major.size": 2.8, "ytick.major.size": 2.8,
    "xtick.minor.size": 1.5, "ytick.minor.size": 1.5, "xtick.top": False, "ytick.right": False,
    "axes.grid": False, "legend.frameon": False, "lines.linewidth": 1.2, "lines.markersize": 3.2,
    "mathtext.default": "regular", "savefig.dpi": 600, "figure.facecolor": "white", "savefig.facecolor": "white",
    "legend.handlelength": 1.6, "legend.handletextpad": 0.5, "legend.labelspacing": 0.35, "legend.borderaxespad": 0.3,
    "axes.labelpad": 2.0, "xtick.major.pad": 2.0, "ytick.major.pad": 2.0,
})


def panel(ax, tag, dx=0.0, dy=2.0):
    """Etichetta (a), (b)... sopra l'angolo in alto a sinistra dell'asse (mai sui tick)."""
    ax.annotate(tag, xy=(0, 1), xycoords="axes fraction", xytext=(dx, dy), textcoords="offset points",
                fontsize=8.5, fontweight="bold", ha="left", va="bottom")


def save(fig, name):
    out = FINAL / name
    fig.savefig(out, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    print("saved", out, flush=True)


def logticks(ax, axis="y", step=1, lo=None, hi=None, minor=True):
    a = ax.yaxis if axis == "y" else ax.xaxis
    l, h = (ax.get_ylim() if axis == "y" else ax.get_xlim())
    k0, k1 = int(np.ceil(np.log10(l) - 1e-9)), int(np.floor(np.log10(h) + 1e-9))
    a.set_major_locator(mt.FixedLocator([10.0 ** k for k in range(k0, k1 + 1, step)]))
    a.set_major_formatter(mt.LogFormatterSciNotation(base=10))
    if minor and step == 1:
        a.set_minor_locator(mt.LogLocator(base=10, subs=np.arange(2, 10), numticks=100))
    else:
        a.set_minor_locator(mt.NullLocator())
    a.set_minor_formatter(mt.NullFormatter())


def read_csv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def origin_fix(ax):
    """Evita la collisione fra i tick all'origine: l'etichetta x posta sul bordo sinistro viene allineata a sinistra."""
    ax.figure.canvas.draw()
    lo = ax.get_xlim()[0]
    for tk, lab in zip(ax.get_xticks(), ax.get_xticklabels()):
        if abs(tk - lo) < 1e-9 * max(1.0, abs(lo)):
            lab.set_ha("left")
