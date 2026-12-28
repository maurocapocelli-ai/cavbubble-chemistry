"""WP20: campioni di calcolo con quattro equazioni di stato (ideale, vdW, Carnahan-Starling, Peng-Robinson).
Uso: python run_wp20.py A B C D S [--workers 5]
  A  tre bolle di riferimento (26.5 kHz, 1.2 atm, R0 4.5 um, 5 cicli): dinamica, flag, rese frozen/rebound (stati V e P)
  B  scansione di Henglein (300 kHz, R0 5 um, PA 3.22e5 Pa = 3.18 atm, 293.15 K, y = 0-0.8, beta = 1)
  C  pavimento di costo W/(nM): 12 migliori condizioni vdW (wp12/wp17, frozen V per ciclo) + celle del minimo di Fig. 10 (200 e 250 kHz, 2 atm, R0 3-10 um)
  D  alta compressione (R0 2 um, 20 kHz, 1.2 atm, Ar) e casi di Authier (300 kHz, R0 5 um)
  S  sensibilita' della Peng-Robinson all'estensione di alpha e all'attrazione
Scrive data/<gruppo>.jsonl (una riga per run; ripartenza automatica) e data/<gruppo>.csv."""
import csv
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
DATA = BASE / "data"
DATA.mkdir(exist_ok=True)
sys.path.insert(0, str(HERE))

KWH, M_CO2, M_H2 = 3.6e6, 44.0095e-3, 2.016e-3
P_ATM = 101325.0
EOS_LIST = ("ideal", "vdw", "cs", "pr")


def ar_co2(y):
    return [1 - y - 1e-4, 1e-4, 0.0, y]


def _fl(x):
    try:
        return float(x)
    except Exception:  # noqa: BLE001
        return float("nan")


def simulate(job):
    """Una run: dinamica + flag + chimica post-collasso. job: dict(tag, group, label, eos, comp, R0_um, f_kHz, PA_atm, [T, P0, n_cycles, beta, eos_opts, noattr, chem, cyc])."""
    import cavbubble_eos as cb
    t0 = time.time()
    eos, comp, R0, f, PA = job["eos"], job["comp"], job["R0_um"] * 1e-6, job["f_kHz"], job["PA_atm"]
    T, P0, nc = job.get("T", 300.0), job.get("P0", P_ATM), job.get("n_cycles", 5)
    row = {k: job.get(k) for k in ("tag", "group", "label", "eos", "R0_um", "f_kHz", "PA_atm")}
    row.update(y_CO2=comp[3], T_liquid=T, n_cycles=nc, variant=job.get("variant", ""))
    err = []
    try:
        kw = {}
        if job.get("eos_opts"):
            kw["eos_opts"] = job["eos_opts"]
        if job.get("noattr"):
            a4, b4 = cb.base_species(("AR", "N2", "H2O", "CO2"))
            kw["eos_params"] = dict(a=a4 * 0.0, b=b4)
        b = cb.Bubble(comp, R0, f_kHz=f, PA_atm=PA, P0=P0, T_liquid=T, eos=eos, beta=job.get("beta", 1.0), **kw)
        r = b.solve(n_cycles=nc)
        cf = cb.collapse_flags(r)
        a4, b4 = cb.base_species(("AR", "N2", "H2O", "CO2"))
        pr_eos = cb.EOS("pr", a4, b4, names=("AR", "N2", "H2O", "CO2"))
        V = r.V()
        phi_pr = (pr_eos.b @ r.N) / V
        i = cf["index"]
        lo, hi = i, i
        while lo > 0 and r.R[lo - 1] <= 4.0 * r.R[i]:
            lo -= 1
        while hi < len(r.R) - 1 and r.R[hi + 1] <= 4.0 * r.R[i]:
            hi += 1
        w = slice(lo, hi + 1)
        rho = r.rho_gas()
        iw = list(r.species).index("H2O")
        row.update(status=int(r.status), n_vfloor=int(r.n_vfloor), Rmax_over_R0=float(r.R.max() / r.R[0]), Rmin_um=cf["Rmin_um"], t_Rmin_us=float(r.t[i] * 1e6),
                   Tmax_K=float(r.T.max()), Pmax_GPa=float(r.P.max() / 1e9), Tmax_win_K=cf["Tmax_K"], Pmax_win_GPa=cf["Pmax_Pa"] / 1e9, T_at_Rmin_K=cf["T_at_min_K"],
                   P_at_Rmin_GPa=float(r.P[i] / 1e9), rho_Rmin=cf["rho_min_kgm3"], rho_over_rhoL=cf["rho_min_kgm3"] / cb.RHO_L, rho_max_win=cf["rho_max_kgm3"],
                   phi_vdw_min=cf["packing_at_min"], phi_vdw_max=cf["packing_max"], eta_min=cf["packing_at_min"] / 4.0, eta_max=cf["packing_max"] / 4.0,
                   phi_pr_min=float(phi_pr[i]), phi_pr_max=float(phi_pr[w].max()), eosfrac_max=cf.get("eosfrac_max"), mach_win=cf["mach_max"], mach_run=float(r.mach().max()),
                   flag_mach=cf["flag_mach"], flag_rho=cf["flag_rho"], flag_excl=cf["flag_excl"], nonphysical=cf["nonphysical"], dense=cf["dense_warning"],
                   beyond=cf.get("beyond_validity"), yH2O_Rmin=float(r.N[iw, i] / r.N[:, i].sum()), Pmax_over_ideal_note="")
        # chimica del collasso piu' profondo del profilo (come cavbubble _henglein / Tab. S16)
        if job.get("chem", True):
            prof = r.profile()
            for d in (("P",) if eos == "ideal" else ("V", "P")):
                for mode, tg in (("frozen", "fz"), ("rebound", "rb")):
                    try:
                        x = cb.post_collapse(prof, mode, density_from=d)
                        row[f"CO_{tg}_{d}"], row[f"H2_{tg}_{d}"], row[f"OH_{tg}_{d}"] = x["mol_CO"], x["mol_H2"], x["mol_OH"]
                        if tg == "fz" and d == ("P" if eos == "ideal" else "V"):
                            row["Tc_K"], row["Pc_Pa"], row["Pinit_Pa"] = x["T_collapse_K"], x["P_collapse_Pa"], x["P_initial_Pa"]
                    except Exception as e:  # noqa: BLE001
                        err.append(f"chem-{tg}{d}:{str(e)[:30]}".replace("\n", " "))
        # pavimento di costo: W sui cicli 5-7, collasso piu' profondo di ciascuno (frozen e rebound), resa naive frozen (primi 5 cicli)
        if job.get("cyc"):
            per = 1.0 / (f * 1e3)
            Ws = []
            for k in (5, 6, 7):
                m = (r.t >= k * per) & (r.t <= (k + 1) * per)
                Vk = 4 / 3 * np.pi * r.R[m] ** 3
                Pi = b.forcing(r.t[m])
                Ws.append(float(abs(np.sum(0.5 * (Pi[1:] + Pi[:-1]) * np.diff(Vk)) - P0 * (Vk[-1] - Vk[0]))))
                row[f"W{k}"] = Ws[-1]
            row["W_J"] = float(np.mean(Ws))
            row["W_ratio"] = float(max(Ws) / max(min(Ws), 1e-30))
            prof_all = r.profile()
            prof5 = prof_all[: int(np.searchsorted(r.t, 5 * per))]
            for d in (("P",) if eos == "ideal" else ("V", "P")):
                try:
                    x = cb.post_collapse(prof5, "frozen", density_from=d)
                    row[f"CO_nv_{d}"], row[f"H2_nv_{d}"] = x["mol_CO"], x["mol_H2"]
                    row[f"Tc_nv_{d}"] = x["T_collapse_K"]
                except Exception as e:  # noqa: BLE001
                    err.append(f"naive-{d}:{str(e)[:30]}".replace("\n", " "))
            for k in (5, 6, 7):
                m = (r.t >= k * per) & (r.t <= (k + 1) * per)
                idx = np.where(m)[0]
                ik = int(idx[np.argmin(r.R[idx])])
                row[f"Rmin_c{k}_um"] = float(r.R[ik] * 1e6)
                row[f"Tmax_c{k}_K"] = float(r.T[max(ik - 50, 0):ik + 50].max())
                for d in (("P",) if eos == "ideal" else ("V", "P")):
                    for mode, tg in (("frozen", "fz"), ("rebound", "rb")):
                        try:
                            x = cb.post_collapse(prof_all, mode, density_from=d, index=ik)
                            row[f"CO_{tg}_{d}_c{k}"], row[f"H2_{tg}_{d}_c{k}"] = x["mol_CO"], x["mol_H2"]
                            row[f"Tc_{d}_c{k}"] = x["T_collapse_K"]
                        except Exception as e:  # noqa: BLE001
                            err.append(f"c{k}-{tg}{d}:{str(e)[:30]}".replace("\n", " "))
    except Exception as e:  # noqa: BLE001
        err.append("ERR:" + str(e)[:80].replace("\n", " "))
    row["err"] = ";".join(err)
    row["seconds"] = round(time.time() - t0, 1)
    return row


# ---------------------------------------------------------------------------------------------------------- definizione dei job
def jobs_A():
    import cavbubble_eos as cb
    out = []
    for name, comp in cb.REF_CASES.items():
        for eos in EOS_LIST:
            out.append(dict(tag=f"A|{name}|{eos}", group="A", label=name, eos=eos, comp=comp, R0_um=4.5, f_kHz=26.5, PA_atm=1.2, n_cycles=5))
    return out


def jobs_B():
    import cavbubble_eos as cb
    out = []
    ys = [round(0.025 * k, 3) for k in range(0, 33)]            # 0 ... 0.8
    for y in ys:
        for eos in EOS_LIST:
            out.append(dict(tag=f"B|{y:g}|{eos}", group="B", label=f"y={y:g}", eos=eos, comp=cb.mix(y, "Ar"), R0_um=5.0, f_kHz=300.0, PA_atm=3.22e5 / P_ATM, T=293.15, n_cycles=5))
    return out


def best_conditions():
    """12 migliori condizioni frozen vdW (stato V, per ciclo) della mappa (wp17 map_vdw_vs_ideal.csv) e celle di Fig. 10 (200/250 kHz, 2 atm, R0 3-10)."""
    REV = HERE.parents[1]
    rows = list(csv.DictReader(open(REV / "wp17_vdw_esteso" / "data" / "map_vdw_vs_ideal.csv", encoding="utf-8")))
    s = sorted([r for r in rows if np.isfinite(_fl(r["E_cyc_fz_V"]))], key=lambda r: _fl(r["E_cyc_fz_V"]))[:12]
    conds = [(float(r["f_kHz"]), float(r["PA_atm"]), float(r["R0_um"]), "top12") for r in s]
    for f in (200.0, 250.0):
        for R in (3.0, 4.0, 5.0, 6.0, 8.0, 10.0):
            conds.append((f, 2.0, R, "fig10"))
    seen, out = set(), []
    for c in conds:
        key = c[:3]
        if key in seen:
            for o in out:
                if o[:3] == key and c[3] not in o[3]:
                    o[3] = o[3] + "+" + c[3]
            continue
        seen.add(key)
        out.append(list(c))
    return [tuple(o) for o in out]


def jobs_C():
    out = []
    for f, PA, R, grp in best_conditions():
        for eos in EOS_LIST:
            out.append(dict(tag=f"C|{f:g}|{PA:g}|{R:g}|{eos}", group="C", label=grp, eos=eos, comp=ar_co2(0.2), R0_um=R, f_kHz=f, PA_atm=PA, n_cycles=8, cyc=True, chem=False))
    return out


def jobs_D():
    import cavbubble_eos as cb
    out = []
    for eos in EOS_LIST:
        out.append(dict(tag=f"D1|Ar|{eos}", group="D", label="D1 Ar y=0", eos=eos, comp=cb.mix(0.0, "Ar"), R0_um=2.0, f_kHz=20.0, PA_atm=1.2, n_cycles=5))
        out.append(dict(tag=f"D1|ArCO2|{eos}", group="D", label="D1 Ar-CO2 y=0.2", eos=eos, comp=ar_co2(0.2), R0_um=2.0, f_kHz=20.0, PA_atm=1.2, n_cycles=5))
        for R in (1.0, 3.0, 5.0, 10.0):
            out.append(dict(tag=f"D3|R{R:g}|{eos}", group="D", label=f"D3 Ar y=0, R0 {R:g}", eos=eos, comp=cb.mix(0.0, "Ar"), R0_um=R, f_kHz=20.0, PA_atm=1.2, n_cycles=5))
        out.append(dict(tag=f"D2|2a|{eos}", group="D", label="D2 Authier 2a", eos=eos, comp=[0.9819, 1e-4, 0.018, 0.0], R0_um=5.0, f_kHz=300.0, PA_atm=3.198, n_cycles=6))
        out.append(dict(tag=f"D2|2b|{eos}", group="D", label="D2 Authier 2b", eos=eos, comp=[0.9619, 1e-4, 0.018, 0.020], R0_um=5.0, f_kHz=300.0, PA_atm=3.198, n_cycles=6))
    return out


def jobs_S():
    import cavbubble_eos as cb
    out = []
    variants = [("pr", "PR normale (Soave fino a Tr 2.5, poi Tr^-n)", {}, False), ("pr", "PR Soave puro (non fisico ad alta T)", dict(alpha="soave"), False),
                ("pr", "PR taglio Trc = 1.5", dict(Trc=1.5), False), ("pr", "PR taglio Trc = 4", dict(Trc=4.0), False),
                ("pr", "PR alpha = 1 (a indipendente da T)", dict(alpha="const"), False), ("pr", "PR senza attrazione (A = 0)", dict(a_scale=0.0), False),
                ("cs", "CS senza attrazione (a = 0)", {}, True), ("vdw", "vdW senza attrazione (a = 0)", {}, True), ("hardcore", "hardcore (1/(V - B), b vdW)", {}, False)]
    for name, comp in (("Ar y=0.2", cb.mix(0.2, "Ar")), ("N2 y=0.2", cb.mix(0.2, "N2"))):
        for eos, lab, opts, noat in variants:
            out.append(dict(tag=f"S|{name}|{lab}", group="S", label=name, variant=lab, eos=eos, comp=comp, R0_um=4.5, f_kHz=26.5, PA_atm=1.2, n_cycles=5,
                            eos_opts=opts or None, noattr=noat))
    return out


GROUPS = {"A": jobs_A, "B": jobs_B, "C": jobs_C, "D": jobs_D, "S": jobs_S}


def run_group(g, workers):
    jobs = GROUPS[g]()
    path = DATA / f"{g}.jsonl"
    done = set()
    if path.exists():
        for line in open(path, encoding="utf-8"):
            if line.strip():
                done.add(json.loads(line)["tag"])
    todo = [j for j in jobs if j["tag"] not in done]
    print(f"[{g}] {len(jobs)} job, {len(done)} gia' fatti, {len(todo)} da fare", flush=True)
    t0 = time.time()
    with open(path, "a", encoding="utf-8") as fh, ProcessPoolExecutor(max_workers=workers) as ex:
        for n, row in enumerate(ex.map(simulate, todo, chunksize=1)):
            fh.write(json.dumps(row) + "\n")
            fh.flush()
            print(f"  [{g}] {n + 1}/{len(todo)} {row['tag']} ({row['seconds']} s) {row['err'][:60]}  elapsed {time.time() - t0:.0f} s", flush=True)
    rows = [json.loads(line) for line in open(path, encoding="utf-8") if line.strip()]
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(DATA / f"{g}.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    wk = 5
    if "--workers" in sys.argv:
        wk = int(sys.argv[sys.argv.index("--workers") + 1])
        args = [a for a in args if a != str(wk)]
    for g in args or list(GROUPS):
        run_group(g, wk)
