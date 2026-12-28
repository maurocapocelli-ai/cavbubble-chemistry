"""R2, commento 1 (Colussi, Weavers & Hoffmann 1998): casi e pool di sottoprocessi.
Codice del modello: cavbubble_evap.py copiato dal rilascio pubblico (03_MODELLO/D_GitHub_minimo_v1), NON modificato;
qui si estende solo la lista dei prodotti letti dopo il collasso (O, H2O2, HO2) per il criterio chimico di Colussi.
Job: dict con kind in {hen, col, cpl}; vap 'beta'|'hks'|'hksd'; beta; alpha; eos; y (frazione di CO2 nel gas secco).
  hen : condizioni di Henglein (300 kHz, 3.18 atm, R0 = 5 um, 20 C), 5 cicli, collasso = minimo globale di R (come R1)
  col : caso di Colussi et al. (Ar, R0 = 2 um, 300 kHz, PA = 1.8 o 2 atm, 25 C), 5 cicli, primo collasso e minimo globale
  cpl : cinetica accoppiata alle condizioni di Henglein (prodotti dopo il primo ciclo e dopo 5 cicli)
Uso worker: python c1_lib.py --worker (job JSON su stdin, risultato JSON sull'ultima riga di stdout)."""
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
PY = "C:/Users/mauro/miniconda3/envs/cantera-env/python.exe"
sys.path.insert(0, str(HERE))
P_ATM = 101325.0
EXTRA = ("O", "H2O2", "HO2")


def key_of(job):
    return hashlib.md5(json.dumps(job, sort_keys=True).encode()).hexdigest()[:16]


def spec_kwargs(job):
    kw = dict(eos=job.get("eos", "ideal"))
    v = job.get("vap", "beta")
    kw["beta"] = float(job.get("beta", 1.0))
    if v != "beta":
        kw.update(vapour=v, alpha_m=float(job["alpha"]))
    return kw


def cycle_work(b, res, f_kHz):
    """Lavoro acustico per ciclo (J), media dei cicli completi 2..n: |integrale di P_inf dV| - P0 dV netto (come la mappa dei costi)."""
    per = 1.0 / (f_kHz * 1e3)
    n = int(round(res.t[-1] / per))
    Ws = []
    for k in range(1, n):
        m = (res.t >= k * per) & (res.t <= (k + 1) * per)
        if m.sum() < 3:
            continue
        V = 4 / 3 * np.pi * res.R[m] ** 3
        Pi = b.forcing(res.t[m])
        Ws.append(float(abs(np.sum(0.5 * (Pi[1:] + Pi[:-1]) * np.diff(V)) - P_ATM * (V[-1] - V[0]))))
    return float(np.mean(Ws)) if Ws else float("nan")


def collapse_info(res, i, PA_atm):
    """Stato al collasso i e al massimo di R che lo precede: perdita d'acqua durante il collasso (come Colussi), lavoro esterno di Colussi (Eq. 1)."""
    R, N, t = res.R, res.N, res.t
    j0 = i
    while j0 > 1 and not (R[j0] >= R[j0 - 1] and R[j0] >= R[j0 + 1]):
        j0 -= 1
    Rmax = float(R[j0])
    Nw_max, Nw_c = float(N[2, j0]), float(N[2, i])
    Wext = 4 / 3 * np.pi * (P_ATM + PA_atm * P_ATM) * (Rmax ** 3 - R[i] ** 3)
    # Mach massimo nella fase di collasso
    mach = float(np.max(np.abs(res.Rdot[j0:i + 1])) / 1500.0) if i > j0 else float("nan")
    return dict(Rmax_um=Rmax * 1e6, Rmin_um=float(R[i] * 1e6), T_coll=float(res.T[i]), P_coll_GPa=float(res.P[i] / 1e9), x_H2O=float(N[2, i] / N[:, i].sum()),
                x_H2O_Rmax=float(N[2, j0] / N[:, j0].sum()), loss_H2O=float(1 - Nw_c / Nw_max) if Nw_max > 0 else float("nan"), Wext_colussi_J=float(Wext),
                t_coll_us=float(t[i] * 1e6), mach_coll=mach, Tmax_window=float(res.T[j0:min(i + 50, len(R))].max()))


def first_min(res):
    R = res.R
    im = next(k for k in range(1, len(R) - 1) if R[k] >= R[k - 1] and R[k] > R[k + 1] and R[k] > R[0] * 1.001)
    return next(k for k in range(im + 1, len(R) - 1) if R[k] <= R[k - 1] and R[k] < R[k + 1])


def chem(cb, res, eos, modes, index=None, tag=""):
    dens = "V" if eos != "ideal" else "P"
    out = {}
    prof = res.profile()
    for m in modes:
        try:
            x = cb.post_collapse(prof, m, density_from=dens, index=index)
            for sp in ("CO", "H2", "OH", "H", "O2") + EXTRA:
                out[f"{sp}_{m}{tag}"] = x.get("mol_" + sp, float("nan"))
        except Exception as e:  # noqa: BLE001
            out[f"err_{m}{tag}"] = str(e)[:80].replace("\n", " ")
    return out


def run_job(job):
    import cavbubble_evap as cb
    cb.PRODUCTS = tuple(cb.PRODUCTS) + EXTRA          # solo lettura di specie in piu' (GRI-Mech le contiene)
    t0 = time.time()
    kind = job["kind"]
    kw = spec_kwargs(job)
    eos = kw["eos"]
    out = dict(job=job, kind=kind)
    try:
        if kind == "hen":
            f, PA = 300.0, 3.22e5 / P_ATM
            b = cb.Bubble(cb.mix(job["y"]), 5e-6, f_kHz=f, PA_atm=PA, T_liquid=293.15, **kw)
            res = b.solve(n_cycles=5)
            a = np.column_stack([res.t, res.R, res.T, res.P, res.N.T])
            i = cb.select_collapse(a, 1e-7, "min_radius")
            out.update(status=int(res.status), Tmax=float(res.T.max()), W_cycle_J=cycle_work(b, res, f), **collapse_info(res, i, PA))
            cf = cb.collapse_flags(res)
            out.update(phi=cf["packing_max"], nonphysical=bool(cf["nonphysical"]))
            out.update(chem(cb, res, eos, job.get("modes", ("frozen", "rebound"))))
        elif kind == "col":
            f, PA = 300.0, float(job["PA"])
            b = cb.Bubble(cb.mix(0.0), job.get("R0", 2.0) * 1e-6, f_kHz=f, PA_atm=PA, T_liquid=job.get("T", 298.15), **kw)
            res = b.solve(n_cycles=5)
            a = np.column_stack([res.t, res.R, res.T, res.P, res.N.T])
            out.update(status=int(res.status), Tmax=float(res.T.max()), W_cycle_J=cycle_work(b, res, f))
            i1 = first_min(res)
            out.update({k + "_1": v for k, v in collapse_info(res, i1, PA).items()})
            out.update(chem(cb, res, eos, ("frozen", "rebound"), index=i1, tag="_1"))
            ig = cb.select_collapse(a, 1e-7, "min_radius")
            out.update({k + "_g": v for k, v in collapse_info(res, ig, PA).items()})
            out.update(chem(cb, res, eos, ("frozen", "rebound"), index=ig, tag="_g"))
        elif kind == "hen8":
            # robustezza della scelta del collasso: 8 cicli, resa frozen del collasso piu' profondo di ogni ciclo
            f, PA = 300.0, 3.22e5 / P_ATM
            b = cb.Bubble(cb.mix(job["y"]), 5e-6, f_kHz=f, PA_atm=PA, T_liquid=293.15, **kw)
            res = b.solve(n_cycles=8)
            per = 1.0 / (f * 1e3)
            prof = res.profile()
            a = np.column_stack([res.t, res.R, res.T, res.P, res.N.T])
            out.update(status=int(res.status), Tmax=float(res.T.max()))
            for k in range(8):
                idx = np.where((res.t >= k * per) & (res.t < (k + 1) * per - 1e-7))[0]
                if len(idx) == 0:
                    continue
                i = int(idx[np.argmin(res.R[idx])])
                out[f"Tc_c{k}"], out[f"xw_c{k}"], out[f"Rmin_c{k}"] = float(res.T[i]), float(res.N[2, i] / res.N[:, i].sum()), float(res.R[i] * 1e6)
                try:
                    x = cb.post_collapse(prof, "frozen", index=i)
                    out[f"CO_c{k}"], out[f"H2_c{k}"] = x["mol_CO"], x["mol_H2"]
                except Exception as e:  # noqa: BLE001
                    out[f"err_c{k}"] = str(e)[:60]
            per5 = prof[: int(np.searchsorted(res.t, 5 * per))]
            i5 = cb.select_collapse(per5, 1e-7, "min_radius")
            out["k_sel5"] = int(res.t[i5] // per)
        elif kind == "cpl":
            f, PA = 300.0, 3.22e5 / P_ATM
            b = cb.Bubble(cb.mix(job["y"]), 5e-6, f_kHz=f, PA_atm=PA, T_liquid=293.15, mode="coupled", **kw)
            res = b.solve(n_cycles=5)
            names = list(res.species)
            i1 = min(int(np.searchsorted(res.t, 1.0 / (f * 1e3))), len(res.t) - 1)
            out.update(status=int(res.status), Tmax=float(res.T.max()))
            for sp in ("CO", "H2", "OH", "H", "O", "O2", "H2O2", "HO2"):
                if sp in names:
                    k = names.index(sp)
                    out[f"{sp}_c1"] = float(res.N[k, i1] / cb.NA)
                    out[f"{sp}_c5"] = float(res.N[k, -1] / cb.NA)
            k = names.index("H2O")
            out["H2O_Tmax_x"] = float(res.N[k, int(np.argmax(res.T))] / res.N[:, int(np.argmax(res.T))].sum())
        else:
            raise ValueError(kind)
    except Exception as e:  # noqa: BLE001
        out["error"] = f"{type(e).__name__}: {str(e)[:120]}".replace("\n", " ")
    out["wall_s"] = round(time.time() - t0, 1)
    return out


def run_pool(jobs, outfile, workers=5, timeout=900):
    outfile = Path(outfile)
    done = set()
    if outfile.exists():
        for ln in open(outfile, encoding="utf-8"):
            try:
                done.add(json.loads(ln)["key"])
            except Exception:  # noqa: BLE001
                pass
    seen, todo = set(done), []
    for j in jobs:
        k = key_of(j)
        if k not in seen:
            seen.add(k)
            todo.append(j)
    print(f"{outfile.name}: {len(jobs)} job, {len(done)} gia' fatti, {len(todo)} da fare", flush=True)
    running, nd, t_start = [], 0, time.time()
    with open(outfile, "a", encoding="utf-8") as fh:
        while todo or running:
            while todo and len(running) < workers:
                j = todo.pop(0)
                p = subprocess.Popen([PY, "-I", str(HERE / "c1_lib.py"), "--worker"], stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                                     text=True, encoding="utf-8", cwd=str(HERE), env={**os.environ, "PYTHONIOENCODING": "utf-8", "PYTHONDONTWRITEBYTECODE": "1"})
                p.stdin.write(json.dumps(j))
                p.stdin.close()
                running.append((p, j, time.time()))
            time.sleep(0.5)
            for rec in list(running):
                p, j, t0 = rec
                rc = p.poll()
                if rc is None and time.time() - t0 > timeout:
                    p.kill(); p.wait()
                    row = dict(job=j, kind=j["kind"], error=f"timeout {timeout} s", wall_s=timeout)
                elif rc is None:
                    continue
                else:
                    txt = p.stdout.read().strip().splitlines()
                    try:
                        row = json.loads(txt[-1])
                    except Exception:  # noqa: BLE001
                        row = dict(job=j, kind=j["kind"], error=f"worker rc={rc}", wall_s=round(time.time() - t0, 1))
                row["key"] = key_of(j)
                fh.write(json.dumps(row) + "\n"); fh.flush()
                running.remove(rec)
                nd += 1
                if nd % 10 == 0 or not (todo or running):
                    print(f"  {nd} fatti, {len(todo)} in coda, {time.time() - t_start:.0f} s", flush=True)


if __name__ == "__main__":
    if "--worker" in sys.argv:
        sys.path.insert(0, str(HERE))
        job = json.loads(sys.stdin.read())
        print(json.dumps(run_job(job)))
