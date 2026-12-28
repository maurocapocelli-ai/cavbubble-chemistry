"""Cinetica accoppiata (GRI-Mech 3.0) per i gruppi A-G del manoscritto, con cavbubble. Scrive <out>/coupled_<g>.csv (stesso formato dei risultati originali).
Modalita': 'einstein' (4 specie, nessuna chimica), 'nasa' (53 specie, chimica spenta, termodinamica NASA cappata a 5000 K), 'coupled' (cinetica accoppiata);
nei file le modalita' sono etichettate 'einstein', 'gri_frozen', 'gri' come nei risultati originali.
Uso: python -m campaigns.coupled --out <cartella simulazioni> [--groups A,B,...] [--workers N]"""
import argparse
import csv
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cavbubble import Bubble  # noqa: E402
from cavbubble.properties import NA  # noqa: E402

MODE_LABEL = {"einstein": "einstein", "nasa": "gri_frozen", "coupled": "gri"}


def mix(y):
    return [max(1 - y - 1e-4, 0), 1e-4, 0, min(y, 0.9999)]


def cases(group):
    out = []
    if group == "A":
        for name, comp in (("Ar_y0p2", [0.7999, 0.0001, 0, 0.2]), ("N2_y0p2", [0.0001, 0.7999, 0, 0.2]), ("CO2rich_y0p9", [0.05, 0.05, 0, 0.9]), ("Ar_y0p05", mix(0.05)), ("Ar_y0p9", mix(0.9))):
            out.append(dict(id=f"A_{name}", comp=comp, R0=4.5e-6, f=26.5, PA=1.2, Tl=300.0, ncyc=5))
    elif group == "B":
        out = [dict(id=f"B_y{y}", comp=mix(y), R0=5e-6, f=300, PA=3.22e5 / 101325, Tl=293.15, ncyc=5) for y in (0.005, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.6, 0.8)]
    elif group == "C":
        out = [dict(id="C_Authier_1b", comp=[0.9579, 0.0001, 0.022, 0.020], R0=29.7e-6, f=20, PA=1.03, Tl=300.0, ncyc=7),
               dict(id="C_Authier_2b", comp=[0.9619, 0.0001, 0.018, 0.020], R0=5.0e-6, f=300, PA=3.198, Tl=300.0, ncyc=6),
               dict(id="C_Authier_2a", comp=[0.9819, 0.0001, 0.018, 0.0], R0=5.0e-6, f=300, PA=3.198, Tl=300.0, ncyc=6)]
    elif group == "D":
        out = [dict(id=f"D_I{I}", comp=[0.9999, 0.0001, 0, 0], R0=20e-6, f=20, PA=PA, Tl=293.15, ncyc=3) for I, PA in ((0.333, 0.980), (0.403, 1.078), (0.48, 1.177))]
    elif group == "E":
        out = [dict(id=f"E_R{R0}", comp=[0.9999, 0.0001, 0, 0], R0=R0 * 1e-6, f=140, PA=1.727, Tl=293.15, ncyc=5) for R0 in (6, 8, 10, 12, 14, 16, 18)]
    elif group == "F":
        out = [dict(id=f"F_R1_y{y}", comp=mix(y), R0=1e-6, f=300, PA=3.22e5 / 101325, Tl=293.15, ncyc=5) for y in (0.0, 0.2)]
    elif group == "G":
        out = [dict(id=f"G_y{y}", comp=mix(y), R0=5e-6, f=300, PA=3.22e5 / 101325, Tl=293.15, ncyc=5) for y in (0.0, 0.25)]
    return out


def run(args):
    cs, mode = args
    t0 = time.time()
    row = dict(case=cs["id"], mode=MODE_LABEL[mode], f_kHz=cs["f"], PA_atm=cs["PA"], R0_um=cs["R0"] * 1e6, tcap_K=5000.0)
    try:
        res = Bubble(cs["comp"], cs["R0"], f_kHz=cs["f"], PA_atm=cs["PA"], T_liquid=cs["Tl"], mode=mode).solve(n_cycles=cs["ncyc"], rtol=1e-8)
        ic = int(np.argmin(res.R))
        row.update(status=res.status, Rmin_um=res.R.min() * 1e6, Tmax_K=res.T.max(), Rmax_over_R0=res.R.max() / res.R[0], t_Rmin=res.t[ic])
        if mode != "einstein":
            names = list(res.species)
            for sp in ("CO", "H2", "OH", "H", "O", "O2", "CO2", "H2O", "NO", "H2O2"):
                j = names.index(sp.upper()); n = res.N[j] / NA
                row[f"{sp}_end"], row[f"{sp}_max"] = n[-1], n.max()
            row["Ntot_end"] = res.N[:, -1].sum() / NA
    except Exception as e:  # noqa: BLE001
        row.update(status=-1, error=str(e)[:100])
    row["cpu_s"] = round(time.time() - t0, 1)
    return row


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--groups", default="A,B,C,D,E,F,G")
    ap.add_argument("--workers", type=int, default=14)
    a = ap.parse_args()
    for g in a.groups.split(","):
        jobs = [(c, m) for c in cases(g) for m in ("coupled", "nasa", "einstein")]
        with ProcessPoolExecutor(max_workers=a.workers) as ex:
            rows = list(ex.map(run, jobs, chunksize=1))
        keys = sorted({k for r in rows for k in r})
        with open(Path(a.out) / f"coupled_{g}.csv", "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=keys)
            w.writeheader(); w.writerows(rows)
        print(g, len(rows), "righe", flush=True)
