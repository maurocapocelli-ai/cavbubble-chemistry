"""WP14 (B1): sensibilita' del pavimento di costo E_floor = W/(n M) al meccanismo cinetico.
La dinamica Keller-Miksis (eos ideal|vdw, copia di WP1 in ../code/cavbubble con due soli ritocchi in chemistry.py: percorso .yaml e specie assenti)
e' risolta UNA volta per punto; la chimica post-collasso (frozen e replay/rebound) e' ricalcolata sullo STESSO profilo con ogni meccanismo.
E_cyc = (W5+W6+W7)/((n5+n6+n7) M), n_k = resa del collasso piu' profondo (min R) del ciclo k (stessa definizione di WP12 / WP3).
Eseguire con C:/Users/mauro/miniconda3/envs/cantera-env/python.exe"""
import csv
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import warnings
warnings.filterwarnings("ignore")

HERE = Path(__file__).resolve().parent
BASE = HERE.parent                                   # wp14_B1_meccanismi
REV = BASE.parent                                    # revisione_CEJ
MODEL_ROOT = Path(os.environ.get("CAVBUBBLE_ROOT", str(BASE / "code")))
sys.path.insert(0, str(MODEL_ROOT))
OUT = BASE / "data"
OUT.mkdir(exist_ok=True)
KWH = 3.6e6
M_CO2, M_H2 = 44.0095e-3, 2.016e-3
P_ATM = 101325.0
MECH_DIR = REV / "wp5_meccanismi" / "mech"
MECHS = {"gri30": "gri30", "gri30_highT": "gri30_highT",
         "aramco3_C0C1": str(MECH_DIR / "aramco3_C0C1.yaml"), "usc2": str(MECH_DIR / "uscmech2.yaml"),
         "aramco3_full": str(MECH_DIR / "aramco3.yaml")}
AR = [0.9999, 1e-4, 0.0, 0.0]


def ar_co2(y):
    return [1 - y - 1e-4, 1e-4, 0.0, y]


COLS = ["tag", "gas", "y_CO2", "eos", "f_kHz", "PA_atm", "R0_um", "dens", "mech", "mode", "cycle", "n_CO", "n_H2", "T_collapse_K", "T_final_K", "thermo_extrap_init", "thermo_extrap_final",
        "mech_Tmax_K", "element_err", "cpu_s", "error", "W_cycle_J", "Tmax_K", "max_Mach", "packing_max", "W_ratio"]


def run_point(job):
    """job: tag, gas ('CO2'|'H2'), y, eos, f, PA, R0, dens (tuple), mechs (tuple), modes (tuple). Restituisce lista di righe (dict COLS)."""
    from cavbubble import Bubble, post_collapse
    from cavbubble.properties import C_L
    comp = ar_co2(job["y"]) if job["gas"] == "CO2" else AR
    f, PA, R0 = job["f"], job["PA"], job["R0"] * 1e-6
    rows = []
    base = dict(tag=job["tag"], gas=job["gas"], y_CO2=job["y"], eos=job["eos"], f_kHz=f, PA_atm=PA, R0_um=job["R0"])
    t0 = time.time()
    try:
        b = Bubble(comp, R0, f_kHz=f, PA_atm=PA, P0=P_ATM, T_liquid=300.0, eos=job["eos"])
        r = b.solve(n_cycles=8)
        per = 1.0 / (f * 1e3)
        Ws = []
        for k in (5, 6, 7):
            m = (r.t >= k * per) & (r.t <= (k + 1) * per)
            V = 4 / 3 * np.pi * r.R[m] ** 3
            Pi = b.forcing(r.t[m])
            Ws.append(float(abs(np.sum(0.5 * (Pi[1:] + Pi[:-1]) * np.diff(V)) - P_ATM * (V[-1] - V[0]))))
        diag = dict(Tmax_K=float(r.T.max()), max_Mach=float(np.abs(r.Rdot).max() / C_L), packing_max=float(r.packing().max()), W_ratio=max(Ws) / max(min(Ws), 1e-30))
        prof = r.profile()
        idx = []
        for k in (5, 6, 7):
            mm = (r.t >= k * per) & (r.t <= (k + 1) * per)
            ii = np.where(mm)[0]
            idx.append(int(ii[np.argmin(r.R[ii])]))
    except Exception as e:  # noqa: BLE001
        rows.append(dict(base, error="DYN:" + str(e)[:80].replace("\n", " ")))
        return rows
    print(f"[{job['tag']}] dinamica {time.time() - t0:.1f} s; W5-7 = {Ws}", flush=True)
    for dens in job["dens"]:
        for mech in job["mechs"]:
            for mode in job["modes"]:
                for k, i in zip((5, 6, 7), idx):
                    row = dict(base, dens=dens, mech=mech, mode=mode, cycle=k, W_cycle_J=Ws[k - 5], **diag)
                    t1 = time.time()
                    try:
                        x = post_collapse(prof, mode, f_Hz=f * 1e3, index=i, density_from=dens, mech=MECHS[mech])
                        row.update(n_CO=x["mol_CO"], n_H2=x["mol_H2"], T_collapse_K=x["T_collapse_K"], T_final_K=x["T_final_K"],
                                   thermo_extrap_init=int(x["thermo_temperature_extrapolated"]), thermo_extrap_final=int(x["final_temperature_extrapolated"]), element_err=x["element_relative_error"])
                    except Exception as e:  # noqa: BLE001
                        row["error"] = str(e)[:90].replace("\n", " ")
                    row["cpu_s"] = round(time.time() - t1, 1)
                    rows.append(row)
    print(f"[{job['tag']}] fatto in {time.time() - t0:.0f} s", flush=True)
    return rows


def run_jobs(jobs, outfile, workers=2):
    from concurrent.futures import ProcessPoolExecutor
    outfile = Path(outfile)
    done = set()
    if outfile.exists():
        done = {r["tag"] for r in csv.DictReader(open(outfile, encoding="utf-8"))}
    todo = [j for j in jobs if j["tag"] not in done]
    print(f"{outfile.name}: {len(jobs)} job, {len(done)} gia' fatti, {len(todo)} da fare", flush=True)
    new = not outfile.exists()
    with open(outfile, "a", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, extrasaction="ignore")
        if new:
            w.writeheader()
        with ProcessPoolExecutor(max_workers=workers) as ex:
            for i, rows in enumerate(ex.map(run_point, todo, chunksize=1)):
                w.writerows(rows)
                fh.flush()
                print(f"  {i + 1}/{len(todo)} {todo[i]['tag']}: {len(rows)} righe, errori {sum(1 for r in rows if r.get('error'))}", flush=True)
