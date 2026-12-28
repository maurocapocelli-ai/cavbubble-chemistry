"""WP10: campagne KM contro Gilmore (eos ideale e vdW, stesso codice). Uso (cantera-env):  python run_g.py --groups ref,henglein,... --workers 1
Scrive data/g_<gruppo>_dyn.csv / _chem.csv / _collapses.csv (una riga per run / per trattamento chimico / per collasso); 'floor' scrive data/g_floor.csv.
Chimica: solo meccanismo gri30; stato chimico density_from 'P' per eos ideale (identico a 'V') e 'V' per vdW (scelta piu' coerente di WP1)."""
import argparse
import csv
import time
import traceback
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from wp10_common import NA, OUT, REF_CASES, authier_spec, first_collapse, henglein_spec, merouani_spec, ref_spec, run_dynamics, post_collapse, MEROUANI, AUTHIER
from wp10_common import mix

LIQS = ("km", "gilmore")
EOSS = ("ideal", "vdw")
YGRID = tuple(round(0.05 * k, 2) for k in range(0, 11))          # 0 ... 0.5 passo 0.05
B_EFF_1481 = 1000.0 * 1481.0 ** 2 / 7.15 - 101325.0              # B tale che c0 = 1481 m/s con n = 7.15


def chem_rows_g(res, f_Hz, eos):
    rows = []
    prof = res.profile()
    dens = "P" if eos == "ideal" else "V"
    for mode in ("frozen", "replay"):
        row = dict(mech="gri30", density_from=dens, treat=mode)
        try:
            x = post_collapse(prof, mode, f_Hz=f_Hz, mech="gri30", density_from=dens)
            row.update(CO=x["mol_CO"], H2=x["mol_H2"], OH=x["mol_OH"], CO2_consumed=x["mol_CO2_consumed"], T_collapse_K=x["T_collapse_K"], P_initial_Pa=x["P_initial_Pa"],
                       P_profile_Pa=x["P_profile_Pa"], t_collapse_s=x["t_collapse_s"], R_min_m=x["R_min_m"])
        except Exception as e:  # noqa: BLE001
            row["error"] = str(e)[:80]
        rows.append(row)
    return rows


def task(t):
    t0 = time.time()
    out = dict(dyn=None, chem=[], coll=[], error=None)
    base = dict(group=t["group"], case=t["case"], **t.get("extra", {}))
    try:
        res, summ, cl = run_dynamics(t["spec"], t["eos"], "einstein", "gri30", 5000.0, 1.0, liq=t["liq"], tait=t.get("tait"))
        summ = dict(base, f_kHz=t["spec"]["f_kHz"], PA_atm=t["spec"]["PA_atm"], R0_um=t["spec"]["R0"] * 1e6, **summ)
        summ["Wcycle_tmp"] = 0.0
        if t.get("first"):
            summ.update({f"first_{k}": v for k, v in first_collapse(res).items()})
        summ["seconds"] = time.time() - t0
        out["dyn"] = summ
        for c in cl:
            out["coll"].append(dict(base, liq=t["liq"], eos=t["eos"], **c))
        if t.get("chem"):
            for r in chem_rows_g(res, t["spec"]["f_kHz"] * 1e3, t["eos"]):
                out["chem"].append(dict(base, liq=t["liq"], eos=t["eos"], **r))
    except Exception:  # noqa: BLE001
        out["error"] = traceback.format_exc()[-400:]
        out["dyn"] = dict(base, liq=t["liq"], eos=t["eos"], error=out["error"])
    return out


def build(group):
    ts = []
    if group == "ref":
        for c in REF_CASES:
            for liq in LIQS:
                for eos in EOSS:
                    ts.append(dict(group=group, case=c, spec=ref_spec(c), eos=eos, liq=liq, chem=True))
    elif group == "ref_full":                       # Gilmore completo (dH/dt con sigma, viscosita', dP_inf/dt) e B tale che c0 = 1481 m/s: sensibilita'
        for c in REF_CASES:
            for eos in EOSS:
                ts.append(dict(group=group, case=c, spec=ref_spec(c), eos=eos, liq="gilmore_full"))
                ts.append(dict(group=group, case=c + "|B1481", spec=ref_spec(c), eos=eos, liq="gilmore", tait=(7.15, B_EFF_1481)))
    elif group == "henglein":
        for y in YGRID:
            for liq in LIQS:
                for eos in EOSS:
                    ts.append(dict(group=group, case=f"y={y}", spec=henglein_spec(y), eos=eos, liq=liq, chem=True, extra=dict(y=y)))
    elif group == "merouani":
        for f in MEROUANI:
            for liq in LIQS:
                for eos in EOSS:
                    ts.append(dict(group=group, case=f"Merouani_{f}kHz", spec=merouani_spec(f), eos=eos, liq=liq, first=True))
    elif group == "authier":
        for k in AUTHIER:
            for liq in LIQS:
                for eos in EOSS:
                    ts.append(dict(group=group, case=f"Authier_{k}", spec=authier_spec(k), eos=eos, liq=liq))
    elif group == "sweep":                          # scansione di ampiezza del riferimento Ar y = 0.2 (26.5 kHz, R0 4.5 um) per la dipendenza dal Mach
        for PA in (0.5, 0.8, 1.0, 1.2, 1.5, 2.0, 2.5):
            for liq in LIQS:
                for eos in EOSS:
                    sp = ref_spec("Ar_y0.2"); sp["PA_atm"] = PA
                    ts.append(dict(group=group, case=f"PA={PA}", spec=sp, eos=eos, liq=liq, extra=dict(PA=PA)))
    else:
        raise ValueError(group)
    return ts


def write(rows, name):
    if not rows:
        return
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(OUT / name, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def floor_group(workers):
    import wp10_floor as F
    pts = [("ArCO2_y0.2", F.ar_co2(0.2), 4.5, 26.5, 1.2, 300.0, "ref 26.5 kHz y0.2"),
           ("ArCO2_y0.1", F.ar_co2(0.1), 6, 300, 2.0, 300.0, "floor 300 kHz 2 atm R0 6 y0.1"),
           ("ArCO2_y0.2", F.ar_co2(0.2), 3, 500, 2.0, 300.0, "floor 500 kHz 2 atm R0 3 y0.2")]
    jobs = []
    for gas, comp, R0, f, PA, T, lab in pts:
        for liq in LIQS:
            for eos in EOSS:
                jobs.append(dict(tag=f"{liq}|{eos}|{gas}|{f:g}|{PA:g}|{R0:g}", label=lab, liq=liq, eos=eos, gas=gas, comp=comp, R0_um=R0, f_kHz=f, PA_atm=PA, T=T))
    F.run_jobs(jobs, OUT / "g_floor.csv", workers=workers)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--groups", default="ref,ref_full,merouani,authier,sweep,henglein,floor")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--part", default="", help="k/n: esegue solo le run con indice = k-1 mod n e scrive file g_<gruppo>_p<k>_*.csv (da unire con merge_parts.py)")
    a = ap.parse_args()
    for g in a.groups.split(","):
        t0 = time.time()
        if g == "floor":
            floor_group(a.workers)
            print(f"[floor] fatto in {time.time() - t0:.0f} s", flush=True)
            continue
        ts = build(g)
        tag = ""
        if a.part:
            kk, nn = (int(x) for x in a.part.split("/"))
            ts = ts[kk - 1::nn]
            tag = f"p{kk}_"
        print(f"[{g}] {len(ts)} run", flush=True)
        with ProcessPoolExecutor(max_workers=min(a.workers, 2)) as ex:
            res = list(ex.map(task, ts))
        write([r["dyn"] for r in res if r["dyn"]], f"g_{g}_{tag}dyn.csv")
        write([c for r in res for c in r["chem"]], f"g_{g}_{tag}chem.csv")
        write([c for r in res for c in r["coll"]], f"g_{g}_{tag}collapses.csv")
        errs = [r["error"] for r in res if r["error"]]
        print(f"[{g}] fatto in {time.time() - t0:.0f} s, errori: {len(errs)}", flush=True)
        for e in errs[:3]:
            print(e, flush=True)
