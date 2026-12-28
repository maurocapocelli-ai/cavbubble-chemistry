"""WP22: libreria dei casi (worker) e pool di sottoprocessi (max 5, timeout per caso, cache JSONL).
Un caso ('job') e' un dict JSON: kind in {hen, ref, authier, mero, cyc8}; spec del vapore: vap ('beta'|'hks'|'hksd'), beta, alpha, opts, eos ('ideal'|'vdw').
Uso come libreria (pool): from wp22_lib import run_pool ; come worker: python wp22_lib.py --worker  (job JSON da stdin, risultato JSON su stdout, ultima riga)."""
import hashlib
import json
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
KWH, M_CO2, M_H2 = 3.6e6, 44.0095e-3, 2.016e-3


def key_of(job):
    return hashlib.md5(json.dumps(job, sort_keys=True).encode()).hexdigest()[:16]


def spec_kwargs(job):
    kw = dict(eos=job.get("eos", "ideal"))
    v = job.get("vap", "beta")
    if v == "beta":
        kw["beta"] = float(job.get("beta", 1.0))
    else:
        kw.update(vapour=v, alpha_m=float(job["alpha"]), beta=float(job.get("beta", 1.0)))
        if job.get("opts"):
            kw["evap_opts"] = job["opts"]
    return kw


def collapse_summary(cb, res, i):
    N = res.N[:, i]
    return dict(R_min_um=float(res.R[i] * 1e6), T_coll=float(res.T[i]), P_coll_GPa=float(res.P[i] / 1e9), x_H2O=float(N[2] / N.sum()), x_CO2=float(N[3] / N.sum()))


def chem(cb, res, eos, modes=("frozen", "rebound"), index=None, tag=""):
    dens = "V" if eos != "ideal" else "P"
    out = {}
    prof = res.profile()
    for m in modes:
        try:
            x = cb.post_collapse(prof, m, density_from=dens, index=index)
            out[f"CO_{m}{tag}"], out[f"H2_{m}{tag}"], out[f"OH_{m}{tag}"], out[f"Tc_{m}{tag}"] = x["mol_CO"], x["mol_H2"], x["mol_OH"], x["T_collapse_K"]
        except Exception as e:  # noqa: BLE001
            out[f"err_{m}{tag}"] = str(e)[:60].replace("\n", " ")
    return out


def first_collapse(res):
    """Primo collasso (come merouani_first_collapse.py): primo minimo locale di R dopo il primo massimo locale con R > 1.001 R0; Tmax e Pmax fino al rimbalzo successivo."""
    t, R, T, P, N = res.t, res.R, res.T, res.P, res.N
    im = next(i for i in range(1, len(R) - 1) if R[i] >= R[i - 1] and R[i] > R[i + 1] and R[i] > R[0] * 1.001)
    ic = next(i for i in range(im + 1, len(R) - 1) if R[i] <= R[i - 1] and R[i] < R[i + 1])
    ir = next((i for i in range(ic + 1, len(R) - 1) if R[i] >= R[i - 1] and R[i] > R[i + 1]), len(R) - 1)
    w = slice(0, ir + 1)
    return dict(Rmax_R0=float(R[im] / R[0]), Tmax=float(T[w].max()), Pmax_atm=float(P[w].max() / P_ATM), yH2O=float(N[2, ic] / N[:, ic].sum()), Rmin_um=float(R[ic] * 1e6),
                t_min_us=float(t[ic] * 1e6))


def run_job(job):
    import cavbubble_evap as cb
    t0 = time.time()
    kind = job["kind"]
    kw = spec_kwargs(job)
    eos = kw["eos"]
    out = dict(job=job, kind=kind)
    try:
        if kind in ("hen", "ref"):
            if kind == "hen":
                comp = cb.mix(job["y"])
                b = cb.Bubble(comp, 5e-6, f_kHz=300, PA_atm=3.22e5 / P_ATM, T_liquid=293.15, **kw)
            else:
                comp = job["comp"]
                b = cb.Bubble(comp, 4.5e-6, f_kHz=26.5, PA_atm=1.2, T_liquid=300.0, **kw)
            res = b.solve(n_cycles=5)
            a = np.column_stack([res.t, res.R, res.T, res.P, res.N.T])
            i = cb.select_collapse(a, 1e-7, "min_radius")
            out.update(status=int(res.status), Tmax=float(res.T.max()), Pmax_GPa=float(res.P.max() / 1e9), Rmin_um=float(res.R.min() * 1e6), Rmax_R0=float(res.R.max() / res.R[0]),
                       mach=float(res.mach().max()), n_vfloor=int(res.n_vfloor), **collapse_summary(cb, res, i))
            cf = cb.collapse_flags(res)
            out.update(rho_min=cf["rho_min_kgm3"], phi=cf["packing_max"], nonphysical=bool(cf["nonphysical"]))
            out.update(chem(cb, res, eos, job.get("modes", ("frozen", "rebound"))))
        elif kind == "authier":
            b = cb.Bubble(job["comp"], job["R0"] * 1e-6, f_kHz=job["f"], PA_atm=job["PA"], T_liquid=job.get("T", 300.0), **kw)
            res = b.solve(n_cycles=job.get("ncyc", 5))
            a = np.column_stack([res.t, res.R, res.T, res.P, res.N.T])
            i = cb.select_collapse(a, 1e-7, "min_radius") if job.get("chem") else int(np.argmin(res.R))
            out.update(status=int(res.status), Tmax=float(res.T.max()), Pmax_GPa=float(res.P.max() / 1e9), Rmax_R0=float(res.R.max() / res.R[0]), Pmax_over_Pb0=float(res.P.max() / res.P[0]),
                       **collapse_summary(cb, res, i))
            try:
                out.update(first_collapse(res))
            except StopIteration:
                pass
            if job.get("chem"):
                out.update(chem(cb, res, eos, ("frozen",)))
        elif kind == "mero":
            PA = float(np.sqrt(2 * cb.RHO_L * cb.C_L * job["I"] * 1e4) / P_ATM)
            b = cb.Bubble([0.9999, 1e-4, 0.0, 0.0], job["R0"] * 1e-6, f_kHz=job["f"], PA_atm=PA, T_liquid=293.15, **kw)
            res = b.solve(n_cycles=2)
            out.update(status=int(res.status), PA_atm=PA, Tmax2=float(res.T.max()), **first_collapse(res))
        elif kind == "cpl":
            comp = cb.mix(job["y"])
            b = cb.Bubble(comp, 5e-6, f_kHz=300, PA_atm=3.22e5 / P_ATM, T_liquid=293.15, mode="coupled", **kw)
            res = b.solve(n_cycles=5, rtol=job.get("rtol", 1e-8))
            names = list(res.species)
            iCO, iH2 = names.index("CO"), names.index("H2")
            i1 = int(np.searchsorted(res.t, 1.0 / (300e3)))
            i1 = min(i1, len(res.t) - 1)
            out.update(status=int(res.status), Tmax=float(res.T.max()), CO_c5=float(res.N[iCO, -1] / cb.NA), H2_c5=float(res.N[iH2, -1] / cb.NA), CO_c1=float(res.N[iCO, i1] / cb.NA),
                       H2_c1=float(res.N[iH2, i1] / cb.NA), t1=float(res.t[i1]))
        elif kind == "cyc8":
            comp = job["comp"]
            f, PA, R0 = job["f"], job["PA"], job["R0"]
            b = cb.Bubble(comp, R0 * 1e-6, f_kHz=f, PA_atm=PA, T_liquid=job.get("T", 300.0), **kw)
            res = b.solve(n_cycles=8)
            per = 1.0 / (f * 1e3)
            P0 = P_ATM
            Ws = []
            for k in (5, 6, 7):
                m = (res.t >= k * per) & (res.t <= (k + 1) * per)
                V = 4 / 3 * np.pi * res.R[m] ** 3
                Pi = b.forcing(res.t[m])
                Ws.append(float(abs(np.sum(0.5 * (Pi[1:] + Pi[:-1]) * np.diff(V)) - P0 * (V[-1] - V[0]))))
            out.update(status=int(res.status), Tmax=float(res.T.max()), Rmin_um=float(res.R.min() * 1e6), mach=float(res.mach().max()), phi=float(res.packing().max()), W5=Ws[0], W6=Ws[1], W7=Ws[2],
                       W_J=float(np.mean(Ws)), W_ratio=float(max(Ws) / max(min(Ws), 1e-30)), n_vfloor=int(res.n_vfloor))
            prof_all = res.profile()
            prof5 = prof_all[: int(np.searchsorted(res.t, 5 * per))]
            dens = "V" if eos != "ideal" else "P"
            try:
                x = cb.post_collapse(prof5, "frozen", density_from=dens)
                out.update(CO_naive=x["mol_CO"], H2_naive=x["mol_H2"], Tc_naive=x["T_collapse_K"])
            except Exception as e:  # noqa: BLE001
                out["err_naive"] = str(e)[:60]
            for k in (5, 6, 7):
                m = (res.t >= k * per) & (res.t <= (k + 1) * per)
                idx = np.where(m)[0]
                i = int(idx[np.argmin(res.R[idx])])
                try:
                    x = cb.post_collapse(prof_all, "frozen", index=i, density_from=dens)
                    out[f"CO_c{k}"], out[f"H2_c{k}"], out[f"Tc_c{k}"] = x["mol_CO"], x["mol_H2"], x["T_collapse_K"]
                    out[f"xw_c{k}"] = float(res.N[2, i] / res.N[:, i].sum())
                except Exception as e:  # noqa: BLE001
                    out[f"err_c{k}"] = str(e)[:60]
        else:
            raise ValueError(kind)
    except Exception as e:  # noqa: BLE001
        out["error"] = f"{type(e).__name__}: {str(e)[:100]}".replace("\n", " ")
    out["wall_s"] = round(time.time() - t0, 1)
    return out


# ------------------------------------------------------------------------------------------------ pool
def run_pool(jobs, outfile, workers=5, timeout=420, log=print):
    """Esegue i job non ancora presenti in outfile (JSONL, chiave = hash del job), max `workers` sottoprocessi, timeout per job."""
    timeout = 3 * timeout  # W30: PC carico
    outfile = Path(outfile)
    done = set()
    if outfile.exists():
        for ln in open(outfile, encoding="utf-8"):
            try:
                done.add(json.loads(ln)["key"])
            except Exception:  # noqa: BLE001
                pass
    todo = [j for j in jobs if key_of(j) not in done]
    # elimina duplicati
    seen, uniq = set(), []
    for j in todo:
        k = key_of(j)
        if k not in seen:
            seen.add(k)
            uniq.append(j)
    todo = uniq
    log(f"{outfile.name}: {len(jobs)} job, {len(done)} gia' fatti, {len(todo)} da fare", flush=True) if log is print else log(f"{outfile.name}: {len(jobs)} job, {len(todo)} da fare")
    running = []
    nd = 0
    t_start = time.time()
    with open(outfile, "a", encoding="utf-8") as fh:
        while todo or running:
            while todo and len(running) < workers:
                j = todo.pop(0)
                p = subprocess.Popen([PY, str(HERE / "wp22_lib.py"), "--worker"], stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, encoding="utf-8",
                                     env={**__import__("os").environ, "PYTHONIOENCODING": "utf-8"})
                p.stdin.write(json.dumps(j))
                p.stdin.close()
                running.append((p, j, time.time()))
            time.sleep(0.5)
            for rec in list(running):
                p, j, t0 = rec
                rc = p.poll()
                if rc is None and time.time() - t0 > timeout:
                    p.kill()
                    p.wait()
                    row = dict(job=j, kind=j["kind"], error=f"timeout {timeout} s", wall_s=timeout)
                    rc = "killed"
                elif rc is not None:
                    txt = p.stdout.read()
                    try:
                        row = json.loads(txt.strip().splitlines()[-1])
                    except Exception:  # noqa: BLE001
                        row = dict(job=j, kind=j["kind"], error=f"worker rc {rc}, no output")
                else:
                    continue
                running.remove(rec)
                row["key"] = key_of(j)
                fh.write(json.dumps(row) + "\n")
                fh.flush()
                nd += 1
                if nd % 10 == 0 or row.get("error"):
                    print(f"  [{time.strftime('%H:%M:%S')}] {nd} fatti, {len(todo)} in coda, {len(running)} in corso ({(time.time() - t_start) / 60:.1f} min) {row.get('error', '')}", flush=True)


def load(outfile):
    rows = []
    p = Path(outfile)
    if not p.exists():
        return rows
    for ln in open(p, encoding="utf-8"):
        try:
            rows.append(json.loads(ln))
        except Exception:  # noqa: BLE001
            pass
    return rows


if __name__ == "__main__":
    if "--worker" in sys.argv:
        job = json.loads(sys.stdin.read())
        res = run_job(job)

        def conv(o):
            if isinstance(o, (np.floating, np.integer)):
                return o.item()
            if isinstance(o, np.bool_):
                return bool(o)
            raise TypeError(type(o))
        print(json.dumps(res, default=conv))
