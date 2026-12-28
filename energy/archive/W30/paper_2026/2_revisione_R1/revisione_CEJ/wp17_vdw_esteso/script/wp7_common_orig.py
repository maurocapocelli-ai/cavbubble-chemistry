"""WP7 (revisione CEJ): funzioni comuni degli script di questa cartella.

Modello: di default il pacchetto originale in MODELLO_CAVITAZIONE (sola lettura). Per usare un altro modello (p. es. la copia con van der Waals)
impostare la variabile d'ambiente CAVBUBBLE_ROOT = cartella che contiene il pacchetto `cavbubble`:
    set CAVBUBBLE_ROOT=C:\\percorso\\MODELLO_vdW      (Windows)  ;  export CAVBUBBLE_ROOT=...  (bash)
Gli output vanno in OUT (default: questa cartella) e si puo' cambiare con WP7_OUT, cosi' i risultati del nuovo modello non
sovrascrivono quelli del modello originale.  Python: cantera-env (cantera 3.2, numpy, scipy, matplotlib)."""
import csv
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[1]                                   # paper_2026
PROJ = PAPER.parent
CAVROOT = Path(os.environ.get("CAVBUBBLE_ROOT", PROJ / "MODELLO_CAVITAZIONE"))
sys.path.insert(0, str(CAVROOT))
OUT = Path(os.environ.get("WP7_OUT", HERE))
OUT.mkdir(parents=True, exist_ok=True)
DATA = Path(os.environ.get("WP7_DATA", PAPER / "data"))  # dati esistenti (sola lettura); per un altro modello: WP7_DATA = cartella con i suoi val_V*_chem.csv, kerboua_50us.csv, ...

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker as mt  # noqa: E402
import numpy as np  # noqa: E402

from cavbubble import Bubble, post_collapse  # noqa: E402

# ---- stile identico a figs_v3.py / figs_rev8.py (copiato, non importato per non toccare le cartelle delle figure esistenti)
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
NA = 6.02214076e23
M_CO2, M_H2 = 44.0095e-3, 2.016e-3
KWH = 3.6e6
ONE_MOLECULE = 1.0 / NA                                    # 1.66e-24 mol


def panel(ax, tag, x=-0.17, y=1.03):
    ax.text(x, y, tag, transform=ax.transAxes, fontsize=9.5, fontweight="bold", va="bottom", ha="left")


def save(fig, name, dpi=None):
    fig.savefig(OUT / name, bbox_inches="tight", pad_inches=0.04, **({"dpi": dpi} if dpi else {}))
    plt.close(fig)
    print("saved", OUT / name, flush=True)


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


def read_csv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def write_csv(rows, name):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(OUT / name, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    print("scritto", OUT / name, flush=True)


# ---- calcolo di un caso acustico: dinamica + chimica + energia assorbita
def absorbed_energy(res, bubble, f_kHz, P0=101325.0):
    """W = -oint P_inf dV sull'ultimo ciclo della simulazione (come energy_cap.py: il termine P0 dV e' sottratto, la bolla non e' esattamente periodica)."""
    m = res.t >= res.t[-1] - 1.0 / (f_kHz * 1e3)
    V = 4 / 3 * np.pi * res.R[m] ** 3
    Pinf = bubble.forcing(res.t[m])
    return float(abs(np.sum(0.5 * (Pinf[1:] + Pinf[:-1]) * np.diff(V)) - P0 * (V[-1] - V[0])))


def run_ac(comp, R0, f_kHz, PA, T_liquid=300.0, Pv=None, beta=1.0, n_cycles=5, modes=("frozen",), n_cycles_W=None, P0=101325.0):
    """Dinamica acustica (n_cycles) + post_collapse per ogni modo di `modes`. Se n_cycles_W e' dato, W si calcola sull'ultimo ciclo di una
    simulazione di n_cycles_W cicli (nuova integrazione, la chimica usa sempre la finestra di n_cycles come nel manoscritto)."""
    b = Bubble(comp, R0, f_kHz=f_kHz, PA_atm=PA, P0=P0, T_liquid=T_liquid, Pv=Pv, beta=beta)
    res = b.solve(n_cycles=n_cycles)
    out = dict(R0_um=R0 * 1e6, f_kHz=f_kHz, PA_atm=PA, status=res.status, Rmax_over_R0=float(res.R.max() / res.R[0]), Tmax_K=float(res.T.max()),
               Pmax_Pa=float(res.P.max()), Rmin_m=float(res.R.min()), Mach_max=float(np.abs(res.Rdot).max() / 1481.0))
    if n_cycles_W:
        b8 = Bubble(comp, R0, f_kHz=f_kHz, PA_atm=PA, P0=P0, T_liquid=T_liquid, Pv=Pv, beta=beta)
        r8 = b8.solve(n_cycles=n_cycles_W)
        out["W_J"] = absorbed_energy(r8, b8, f_kHz, P0)
    prof = res.profile()
    for mode in modes:
        try:
            r = post_collapse(prof, mode, f_Hz=f_kHz * 1e3)
            for k in ("T_collapse_K", "P_collapse_Pa", "R_min_m", "N_molecules", "Nmol_initial", "mol_H2", "mol_CO", "mol_OH", "mol_H", "mol_CO2", "mol_H2O",
                      "init_CO2", "init_H2O", "mol_CO2_consumed", "CO2_conversion_fraction", "element_relative_error"):
                out[f"{k}_{mode}"] = r[k]
            out[f"T_collapse_K"] = r["T_collapse_K"]
            out["N_molecules"] = r["N_molecules"]
            out["init_CO2"] = r["init_CO2"]
            out["init_H2O"] = r["init_H2O"]
            out["init_Ar"] = r.get("init_AR", float("nan"))
        except Exception as e:  # noqa: BLE001
            out[f"err_{mode}"] = str(e)[:80]
    return out
