"""WP17 (copia adattata di wp12_common.py; originale non modificato). Funzioni comuni WP3b (pavimento di costo con gas van der Waals).
Modello: copia WP1 di cavbubble (wp1_fisica/codice) con eos='ideal'|'vdw'; stato chimico post-collasso density_from='V'|'P'.
Per ogni run (8 cicli, T liquido 300 K salvo indicato) si salvano:
  - W5, W6, W7 (J/ciclo): -oint P_inf dV + P0 dV sui cicli 5-7 (come WP3), W_J = media, W_ratio
  - resa 'naive' (collasso piu' forte nei primi 5 cicli, come WP3 run_grid) e resa per ciclo (collasso piu' profondo dei cicli 5,6,7, come WP3 run_refine)
    per frozen/rebound e per density_from V/P (con eos ideale V e P coincidono: si calcola solo P)
  - diagnostici: Mach di parete max, n*b max (packing), rho gas max, Tmax, Rmax, Rmin.
Eseguire con C:/Users/mauro/miniconda3/envs/cantera-env/python.exe (numpy, scipy, cantera; niente pandas)."""
import csv
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent                                        # wp17_vdw_esteso
REV = BASE.parent                                         # revisione_CEJ
MODEL_ROOT = Path(os.environ.get("CAVBUBBLE_ROOT", str(REV / "wp1_fisica" / "codice")))
WP3_DATA = REV / "wp3_energia" / "data"                   # sola lettura
W12 = REV / "wp12_mappa_vdw" / "data"                      # sola lettura
W3B = REV / "wp3b_pavimento_vdw" / "data"                  # sola lettura
OUT = Path(os.environ.get("WP17_OUT", str(BASE / "data")))
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(MODEL_ROOT))

KWH = 3.6e6
M_CO2, M_H2 = 44.0095e-3, 2.016e-3
P_ATM = 101325.0
AR = [0.9999, 1e-4, 0.0, 0.0]


def ar_co2(y):
    return [1 - y - 1e-4, 1e-4, 0.0, y]


KEYS = ["tag", "label", "eos", "gas", "R0_um", "f_kHz", "PA_atm", "y_CO2", "T_liquid", "status", "Tmax_K", "Rmax_um", "Rmin_um", "max_Mach", "packing_max", "rho_max", "W5", "W6", "W7", "W_J", "W_ratio",
        "Tc_naive_K", "err"]
for _d in ("P", "V"):
    for _m in ("fz", "rb"):
        for _s in ("CO", "H2"):
            KEYS.append(f"{_s}_{_m}_{_d}")                   # resa naive (collasso piu' forte dei primi 5 cicli)
        for _k in (5, 6, 7):
            for _s in ("CO", "H2"):
                KEYS.append(f"{_s}_{_m}_{_d}_c{_k}")           # resa del collasso piu' profondo del ciclo k
    for _k in (5, 6, 7):
        KEYS.append(f"Tc_{_d}_c{_k}")


def simulate(job):
    """job: dict(tag, label, eos, comp, R0_um, f_kHz, PA_atm, [T, P0, dens=('V','P'), modes, cyc=True])."""
    from cavbubble import Bubble, post_collapse
    from cavbubble.properties import C_L
    eos = job["eos"]
    comp, R0, f, PA = job["comp"], job["R0_um"] * 1e-6, job["f_kHz"], job["PA_atm"]
    T, P0 = job.get("T", 300.0), job.get("P0", P_ATM)
    dens_list = job.get("dens", ("V", "P")) if eos != "ideal" else ("P",)
    modes = job.get("modes", (("frozen", "fz"), ("replay", "rb")))
    row = {k: job.get(k) for k in ("tag", "label", "eos", "gas", "R0_um", "f_kHz", "PA_atm")}
    row.update(y_CO2=comp[3], T_liquid=T)
    err = []
    try:
        b = Bubble(comp, R0, f_kHz=f, PA_atm=PA, P0=P0, T_liquid=T, eos=eos)
        r = b.solve(n_cycles=8)
        per = 1.0 / (f * 1e3)
        row.update(status=int(r.status), Tmax_K=float(r.T.max()), Rmax_um=float(r.R.max() * 1e6), Rmin_um=float(r.R.min() * 1e6), max_Mach=float(np.abs(r.Rdot).max() / C_L),
                   packing_max=float(r.packing().max()), rho_max=float(r.rho_gas().max()))
        Ws = []
        for k in (5, 6, 7):
            m = (r.t >= k * per) & (r.t <= (k + 1) * per)
            V = 4 / 3 * np.pi * r.R[m] ** 3
            Pi = b.forcing(r.t[m])
            Ws.append(float(abs(np.sum(0.5 * (Pi[1:] + Pi[:-1]) * np.diff(V)) - P0 * (V[-1] - V[0]))))
            row[f"W{k}"] = Ws[-1]
        row["W_J"] = float(np.mean(Ws))
        row["W_ratio"] = float(max(Ws) / max(min(Ws), 1e-30))
        prof_all = r.profile()
        prof5 = prof_all[: int(np.searchsorted(r.t, 5 * per))]
        for d in (dens_list if job.get("naive", True) else ()):
            for mode, tg in modes:
                try:
                    x = post_collapse(prof5, mode, f_Hz=f * 1e3, density_from=d)
                    row[f"CO_{tg}_{d}"], row[f"H2_{tg}_{d}"] = x["mol_CO"], x["mol_H2"]
                    if tg == "fz" and d == dens_list[0]:
                        row["Tc_naive_K"] = x["T_collapse_K"]
                except Exception as e:  # noqa: BLE001
                    err.append(f"naive-{tg}{d}:{str(e)[:25]}".replace("\n", " "))
        if job.get("rb_naive_V"):                            # pass 1: solo la resa naive rebound a stato V (il replay costa ~5 s a chiamata)
            try:
                x = post_collapse(prof5, "replay", f_Hz=f * 1e3, density_from="V")
                row["CO_rb_V"], row["H2_rb_V"] = x["mol_CO"], x["mol_H2"]
            except Exception as e:  # noqa: BLE001
                err.append(f"naive-rbV:{str(e)[:25]}".replace(chr(10), " "))
        if job.get("cyc", True):
            for k in (5, 6, 7):
                m = (r.t >= k * per) & (r.t <= (k + 1) * per)
                idx = np.where(m)[0]
                i = int(idx[np.argmin(r.R[idx])])
                for d in dens_list:
                    for mode, tg in modes:
                        try:
                            x = post_collapse(prof_all, mode, f_Hz=f * 1e3, index=i, density_from=d)
                            row[f"CO_{tg}_{d}_c{k}"], row[f"H2_{tg}_{d}_c{k}"] = x["mol_CO"], x["mol_H2"]
                            row[f"Tc_{d}_c{k}"] = x["T_collapse_K"]
                        except Exception as e:  # noqa: BLE001
                            err.append(f"c{k}-{tg}{d}:{str(e)[:25]}".replace("\n", " "))
    except Exception as e:  # noqa: BLE001
        err.append("ERR:" + str(e)[:60].replace("\n", " "))
    row["err"] = ";".join(err)
    return row


def run_jobs(jobs, outfile, workers=2):
    """Max `workers` processi (<= 2 su richiesta), scrittura incrementale, ripartenza automatica (salta i tag presenti)."""
    from concurrent.futures import ProcessPoolExecutor
    outfile = Path(outfile)
    done = set()
    if outfile.exists():
        done = {r["tag"] for r in csv.DictReader(open(outfile, encoding="utf-8"))}
    todo = [j for j in jobs if j["tag"] not in done]
    print(f"{outfile.name}: {len(jobs)} job, {len(done)} gia' fatti, {len(todo)} da fare", flush=True)
    new = not outfile.exists()
    with open(outfile, "a", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=KEYS, extrasaction="ignore")
        if new:
            w.writeheader()
        with ProcessPoolExecutor(max_workers=workers) as ex:
            for i, row in enumerate(ex.map(simulate, todo, chunksize=1)):
                w.writerow(row)
                fh.flush()
                print(f"  {i + 1}/{len(todo)} {row.get('tag')} {str(row.get('err', ''))[:60]}", flush=True)


def read_csv(path):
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
    F, E = np.array([20.0, 200.0, 500.0, 800.0]), np.array([13.755e-3, 19.157e-6, 2.681e-6, 1.565e-6])
    return float(np.exp(np.interp(np.log(f_kHz), np.log(F), np.log(E))))


def finite_pos(x):
    return isinstance(x, float) and np.isfinite(x) and x > 0
