"""Helpers shared by the example scripts (paths, parallel runs, literature data, first-collapse analysis)."""
import csv
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from cavbubble import (C_L, P_ATM, RHO_L, Bubble, bubble_composition_from_gas, collapse_flags, mix,  # noqa: E402,F401
                       post_collapse)

RESULTS = ROOT / "data" / "results"
LITERATURE = ROOT / "data" / "literature"
RESULTS.mkdir(parents=True, exist_ok=True)


def pa_from_intensity(I_W_cm2):
    """Pressure amplitude (atm) of a plane wave of intensity I (W/cm2): sqrt(2 rho c I)."""
    return float(np.sqrt(2 * RHO_L * C_L * I_W_cm2 * 1e4) / P_ATM)


def pmap(fn, jobs):
    """fn over jobs in parallel (CAVBUBBLE_WORKERS processes, default: all cores but two)."""
    n = int(os.environ.get("CAVBUBBLE_WORKERS", max(1, (os.cpu_count() or 2) - 2)))
    if n <= 1 or len(jobs) <= 1:
        return [fn(j) for j in jobs]
    with ProcessPoolExecutor(max_workers=min(n, len(jobs))) as ex:
        return list(ex.map(fn, jobs))


def write_csv(path, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def read_csv(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def literature(source, quantity_start):
    """(abscissa, value) arrays of the digitized literature table (data/literature/literature_digitized.csv)."""
    rows = [r for r in read_csv(LITERATURE / "literature_digitized.csv")
            if r["source"].startswith(source) and r["quantity"].startswith(quantity_start)]
    return np.array([float(r["abscissa"]) for r in rows]), np.array([float(r["value"]) for r in rows])


def first_collapse(a):
    """First collapse of a trajectory (array [t, R, T, P, N_Ar, N_N2, N_H2O, N_CO2], as in Merouani et al.): T_max and P_max up to the following
    rebound, R_max/R_0 and the water mole fraction at the first radius minimum."""
    t, R, T, P, N = a[:, 0], a[:, 1], a[:, 2], a[:, 3], a[:, 4:]
    im = next(i for i in range(1, len(R) - 1) if R[i] >= R[i - 1] and R[i] > R[i + 1] and R[i] > R[0] * 1.001)
    ic = next(i for i in range(im + 1, len(R) - 1) if R[i] <= R[i - 1] and R[i] < R[i + 1])
    ir = next((i for i in range(ic + 1, len(R) - 1) if R[i] >= R[i - 1] and R[i] > R[i + 1]), len(R) - 1)
    n = N[ic]
    return dict(Rmax_R0=R[im] / R[0], Tmax_K=T[:ir + 1].max(), Pmax_atm=P[:ir + 1].max() / P_ATM, yH2O=n[2] / n.sum(), Rmin_um=R[ic] * 1e6)


def pyplot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 9, "axes.linewidth": 0.8, "figure.dpi": 120})
    return plt
