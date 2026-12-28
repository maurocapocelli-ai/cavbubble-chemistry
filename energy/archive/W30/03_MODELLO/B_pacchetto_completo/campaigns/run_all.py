"""Rigenera da cavbubble tutte le simulazioni del manoscritto, con lo stesso formato dei file prodotti in origine dalla pipeline MATLAB + Cantera.
Uso (dalla cartella MODELLO_CAVITAZIONE):
    python -m campaigns.run_all --out <cartella> [--sets ac,rad,hc2,hc3,hc4,V1,...,V10,reference] [--workers N]
Per ogni insieme scrive <out>/<cartella>/<id>.csv (profilo t, R, T, P, N_Ar, N_N2, N_H2O, N_CO2), summary.csv e <cartella>_chem.csv (frozen e replay),
con i nomi di colonna usati dagli script di analisi del manoscritto. Le rese chimiche mancanti (errori di Cantera) sono registrate in *_chem_errors.csv."""
import argparse
import csv
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cavbubble import Bubble, hydrodynamic_code, hydrodynamic_profile, post_collapse  # noqa: E402
from cavbubble.properties import C_L, vapour_pressure  # noqa: E402
from campaigns import definitions as D  # noqa: E402

FOLDER = {"ac": "new_ac", "rad": "new_rad", "hc2": "new_hc2", "hc3": "new_hc3", "hc4": "new_hc4", "reference": "spectroscopic"}
HC = {"hc2", "hc3", "hc4"}


def folder_of(name):
    return FOLDER.get(name, f"val_{name}")


def build(spec):
    """Costruisce la bolla e il tempo finale da una specifica di caso."""
    if spec["kind"] == "ac":
        b = Bubble(spec["comp"], spec["R0"], f_kHz=spec["f"], PA_atm=spec["PA"], T_liquid=spec["Tl"], Pv=spec.get("Pv"), beta=spec.get("beta", 1.0))
        return b, dict(n_cycles=5, rtol=spec.get("rtol", 1e-8))
    Pv = vapour_pressure(300.0)
    if spec["kind"] == "hc2":
        forcing, t_end = hydrodynamic_code()
        return Bubble(spec["comp"], spec["R0"], forcing=forcing, P_init=Pv), dict(t_end=t_end, max_step=1e-6)
    forcing, t_end, table = hydrodynamic_profile(P_in=spec["P_in"], P_throat=Pv, u_th=spec["u_th"], tau_ms=spec["tau_ms"], uFl=spec["uFl"])
    b = Bubble(spec["comp"], spec["R0"], forcing=forcing, P_init=spec["P_in"])
    b.hc_table = table
    return b, dict(t_end=t_end, max_step=1e-6)


def trim_to_strongest_collapse(a):
    """Ritaglia il profilo (idrodinamica) attorno al collasso di massima temperatura: dal massimo di raggio precedente (al piu' 400 us prima) a 300 ns dopo il picco."""
    t, T = a[:, 0], a[:, 2]
    ip = int(np.argmax(T)); tpk = t[ip]
    lo = int(np.searchsorted(t, max(t[0], tpk - 4e-4)))
    start = lo + int(np.argmax(a[lo:ip + 1, 1]))
    end = int(np.searchsorted(t, tpk + 3e-7))
    sub = a[start:end]
    j = int(np.argmin(sub[:, 1]))
    return sub, a[0, 1] * 1e6, tpk, abs(j - (ip - start))


def legacy_names(row):
    for new, old in (("T_max_K", "Tmax_K"), ("P_max_Pa", "Pmax_Pa"), ("R_min_m", "Rmin_m")):
        row[old] = row.pop(new, row.get(old))
    return row


def run_case(args):
    spec, group, out = args
    name = spec["id"]
    fold = Path(out) / folder_of(group)
    t0 = time.time()
    summary = dict(id=name, status="pending", message="", Rmin_m=np.nan, Tcollapse_K=np.nan, Pcollapse_Pa=np.nan, Tmax_K=np.nan, Pmax_Pa=np.nan, Rmax_over_R0=np.nan, max_Mach=np.nan, steps=0)
    chem, errors = [], []
    try:
        bubble, kw = build(spec)
        res = bubble.solve(**kw)
        if res.status != 0 or not np.isfinite(res.P).all():
            raise RuntimeError(f"integrazione non riuscita (status {res.status})")
        prof = res.profile()
        i = int(np.argmin(res.R))
        summary.update(status="ok", Rmin_m=res.R[i], Tcollapse_K=res.T[i], Pcollapse_Pa=res.P[i], Tmax_K=res.T.max(), Pmax_Pa=res.P.max(),
                       Rmax_over_R0=res.R.max() / res.R[0], max_Mach=np.abs(res.Rdot).max() / C_L, steps=len(res.t))
        np.savetxt(fold / f"{name}.csv", prof, delimiter=",", fmt="%.15g")
        if spec["kind"] == "hc3":
            np.savetxt(fold / f"{name}_Pinf.csv", bubble.hc_table, delimiter=",", fmt="%.15g")
        is_hc = group in HC
        a, extra = prof, {}
        if is_hc:
            a, r0_um, tpk, off = trim_to_strongest_collapse(prof)
            (fold.parent / (fold.name + "_trim")).mkdir(exist_ok=True)
            np.savetxt(fold.parent / (fold.name + "_trim") / f"{name}.csv", a, delimiter=",", fmt="%.12e")
            extra = dict(R0_um_real=r0_um, t_peak_s=tpk, trim_offset_points=off)
        f_Hz = 26500.0 if is_hc else spec["f"] * 1e3
        for mode in ("frozen", "replay"):
            try:
                row = post_collapse(a, mode, f_Hz=f_Hz)
                row = legacy_names(row)
                row["case"] = name
                row["profile"] = f"simulations\\{fold.name}\\{name}.csv"
                if is_hc:
                    row["R0_um"] = extra["R0_um_real"]; row["t_peak_s"] = extra["t_peak_s"]; row["trim_offset_points"] = extra["trim_offset_points"]
                chem.append(row)
            except Exception as e:  # noqa: BLE001
                errors.append(dict(case=name, mode=mode, error=str(e)[:200].replace("\n", " ")))
    except Exception as e:  # noqa: BLE001
        summary.update(status="failed", message=str(e)[:200].replace("\n", " "))
    summary["cpu_s"] = round(time.time() - t0, 2)
    return summary, chem, errors


def write_rows(path, rows):
    if not rows:
        return
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def cases_of(name):
    if name in ("ac", "rad", "hc2", "hc3", "hc4", "reference"):
        return getattr(D, name)()
    return D.val(name)


def run_set(name, out, workers):
    out = Path(out)
    fold = out / folder_of(name)
    fold.mkdir(parents=True, exist_ok=True)
    cases = cases_of(name)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as ex:
        results = list(ex.map(run_case, [(c, name, str(out)) for c in cases], chunksize=1))
    summ = sorted((r[0] for r in results), key=lambda r: r["id"])
    chem = [row for r in results for row in r[1]]
    err = [e for r in results for e in r[2]]
    write_rows(fold / "summary.csv", summ)
    write_rows(out / f"{fold.name}_chem.csv", chem)
    write_rows(out / f"{fold.name}_chem_errors.csv", err)
    nfail = sum(s["status"] != "ok" for s in summ)
    print(f"{name:10s} {len(cases):4d} casi, {nfail} dinamiche fallite, {len(chem)} righe chimiche, {len(err)} errori chimici, {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--sets", default="reference,ac,rad,hc2,hc3,hc4,V1,V2,V3,V4,V5,V6,V7,V8,V9,V10")
    ap.add_argument("--workers", type=int, default=12)
    a = ap.parse_args()
    for s in a.sets.split(","):
        run_set(s.strip(), a.out, a.workers)
