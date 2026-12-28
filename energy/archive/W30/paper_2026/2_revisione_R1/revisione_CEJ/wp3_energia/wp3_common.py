"""Funzioni comuni WP3 (energia): lancio di una bolla, W per ciclo, rese frozen/rebound, lettura CSV.
Il modello e' preso da CAVBUBBLE_ROOT (cartella che contiene il pacchetto `cavbubble`); di default il modello originale
MODELLO_CAVITAZIONE. Per rilanciare tutto con un altro modello (es. van der Waals):
    set CAVBUBBLE_ROOT=C:\percorso\della\copia   (poi lanciare gli script run_*.py e analyze_*.py)
I dati di output vanno in wp3_energia/data/ (o in $WP3_OUT se definita, per non sovrascrivere i risultati di un altro modello).
Eseguire con: C:/Users/mauro/miniconda3/envs/cantera-env/python.exe (numpy, scipy, cantera; niente pandas)."""
import csv
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[1]                                   # paper_2026
PROJECT = PAPER.parent
MODEL_ROOT = Path(os.environ.get("CAVBUBBLE_ROOT", str(PROJECT / "MODELLO_CAVITAZIONE")))
OUT = Path(os.environ.get("WP3_OUT", str(HERE / "data")))
OLD = PAPER / "data"                                      # dati storici (sola lettura)
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(MODEL_ROOT))

KWH = 3.6e6
M_CO2, M_H2 = 44.0095e-3, 2.016e-3
P_ATM = 101325.0
AR = [0.9999, 1e-4, 0.0, 0.0]                              # Ar-H2O (y = 0)


def ar_co2(y):
    return [1 - y - 1e-4, 1e-4, 0.0, y]


def n2_co2(y):
    return [1e-4, 1 - y - 1e-4, 0.0, y]


def simulate(job):
    """job = dict(tag, comp, R0_um, f_kHz, PA_atm, T, P0, [n_cycles]); restituisce una riga (dict) con W, Mach, rese frozen/rebound.
    Stessa procedura di population_sweeps.py: 8 cicli, W = media su cicli 5-7 di -oint P_inf dV (corretta con P0 dV), rese per il collasso piu' forte nei primi 5 cicli."""
    from cavbubble import Bubble, post_collapse
    from cavbubble.properties import C_L
    comp, R0, f, PA = job["comp"], job["R0_um"] * 1e-6, job["f_kHz"], job["PA_atm"]
    T, P0 = job.get("T", 300.0), job.get("P0", P_ATM)
    row = {k: job[k] for k in ("tag", "gas", "R0_um", "f_kHz", "PA_atm") if k in job}
    row.update(y_CO2=comp[3], T_liquid=T)
    try:
        b = Bubble(comp, R0, f_kHz=f, PA_atm=PA, P0=P0, T_liquid=T)
        r = b.solve(n_cycles=8)
        per = 1.0 / (f * 1e3)
        Ws = []
        for k in (5, 6, 7):
            m = (r.t >= k * per) & (r.t <= (k + 1) * per)
            V = 4 / 3 * np.pi * r.R[m] ** 3
            Pi = b.forcing(r.t[m])
            Ws.append(abs(np.sum(0.5 * (Pi[1:] + Pi[:-1]) * np.diff(V)) - P0 * (V[-1] - V[0])))
        row.update(Tmax_K=float(r.T.max()), Rmax_um=float(r.R.max() * 1e6), max_Mach=float(np.abs(r.Rdot).max() / C_L),
                   W_J=float(np.mean(Ws)), W_ratio=float(max(Ws) / max(min(Ws), 1e-30)))
        prof = r.profile()[: int(np.searchsorted(r.t, 5 * per))]
        for tag2, mode in (("fz", "frozen"), ("rb", "replay")):
            try:
                x = post_collapse(prof, mode, f_Hz=f * 1e3)
                row[f"CO_{tag2}"], row[f"H2_{tag2}"], row["Tc_K"] = x["mol_CO"], x["mol_H2"], x["T_collapse_K"]
            except Exception as e:  # noqa: BLE001
                row[f"err_{tag2}"] = str(e)[:40].replace("\n", " ")
    except Exception as e:  # noqa: BLE001
        row["error"] = str(e)[:60].replace("\n", " ")
    return row


def run_jobs(jobs, outfile, workers=3):
    """Esegue i job con al massimo `workers` processi, scrive incrementalmente (ripartenza: salta i tag gia' presenti)."""
    from concurrent.futures import ProcessPoolExecutor
    outfile = Path(outfile)
    done = set()
    if outfile.exists():
        done = {r["tag"] for r in csv.DictReader(open(outfile, encoding="utf-8"))}
    todo = [j for j in jobs if j["tag"] not in done]
    print(f"{outfile.name}: {len(jobs)} job, {len(done)} gia' fatti, {len(todo)} da fare", flush=True)
    keys = ["tag", "gas", "R0_um", "f_kHz", "PA_atm", "y_CO2", "T_liquid", "Tmax_K", "Rmax_um", "max_Mach", "W_J", "W_ratio", "CO_fz", "H2_fz", "Tc_K",
            "CO_rb", "H2_rb", "err_fz", "err_rb", "error"]
    new = not outfile.exists()
    with open(outfile, "a", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        if new:
            w.writeheader()
        with ProcessPoolExecutor(max_workers=workers) as ex:
            for i, row in enumerate(ex.map(simulate, todo, chunksize=1)):
                w.writerow(row)
                if i % 25 == 0:
                    fh.flush()
                    print(f"  {i + 1}/{len(todo)}", flush=True)


def read_csv(path):
    """Legge un CSV in una lista di dizionari, convertendo in float dove possibile."""
    out = []
    for r in csv.DictReader(open(path, encoding="utf-8")):
        d = {}
        for k, v in r.items():
            try:
                d[k] = float(v)
            except (TypeError, ValueError):
                d[k] = v
        out.append(d)
    return out


def write_csv(path, rows, keys=None):
    keys = keys or list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def eps_merouani(f_kHz):
    """Energia per collasso di Merouani et al. 2015 (J), interpolazione log-log (come cavbubble.energy)."""
    F, E = np.array([20.0, 200.0, 500.0, 800.0]), np.array([13.755e-3, 19.157e-6, 2.681e-6, 1.565e-6])
    return float(np.exp(np.interp(np.log(f_kHz), np.log(F), np.log(E))))


def finite_pos(x):
    return isinstance(x, float) and np.isfinite(x) and x > 0


def load_popmap():
    """Mappa di Fig. 10 (Ar-CO2 y=0.2 su f x PA x R0 = 3-10 um; N2 e CO2-rich a 2 atm). Default: dati storici OLD/pop_map.csv;
    con WP3_POPMAP=<percorso di data/popmap.csv prodotto da `run_grid.py popmap`> usa un altro modello. Restituisce righe con 'tag' = M_Ar_y0.2 | M_N2_y0.2 | M_CO2rich."""
    rows = read_csv(os.environ.get("WP3_POPMAP", str(OLD / "pop_map.csv")))
    for r in rows:
        if "gas" in r and isinstance(r["gas"], str) and r["gas"].startswith("M_"):
            r["tag"] = r["gas"]
    return rows
