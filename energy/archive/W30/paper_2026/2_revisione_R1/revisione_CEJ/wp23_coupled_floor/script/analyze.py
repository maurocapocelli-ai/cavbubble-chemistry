"""Analysis of the WP23 results: reads data/results_*.jsonl, writes data/coupled_floor_table.csv and data/analysis_out.md.
Missing values (failed integrations, no collapse) are NaN/blank, never zero."""
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"


def load(fn):
    p = DATA / fn
    if not p.exists():
        return []
    return [json.loads(l) for l in open(p, encoding="utf-8") if l.strip()]


def f(x):
    if x is None or x == "inf" or x == "-inf":
        return float("nan")
    return float(x)


def pick(r):
    """Frozen/rebound reference for the same equation of state: ideal -> state P (= V); vdW -> chemistry started from the real density N/V ('V', main) and 'P'."""
    d = "P" if r["eos"] == "ideal" else "V"
    return d


def build(rows):
    out = []
    for r in rows:
        d = pick(r)
        o = dict(group=r.get("group"), label=r.get("label"), eos=r.get("eos"), product=r.get("product"), f_kHz=r.get("R0_um") and r.get("f_kHz"), PA_atm=r.get("PA_atm"),
                 R0_um=r.get("R0_um"), y_CO2=r.get("y_CO2"), T_liquid=r.get("T_liquid"), rtol=r.get("rtol"), mech=r.get("cpl_mech"), tag=r.get("tag"))
        o["f_kHz"] = r.get("f_kHz")
        if r.get("error"):
            o["error"] = r["error"]
            out.append(o)
            continue
        o.update(Tc_K=r.get("Tc_K"), active_Tc3000=(r.get("Tc_K") or 0) >= 3000, Mach_max=r.get("Mach_max"), Mach_cpl=r.get("cpl_Mach_max"), phi_max=r.get("phi_max"),
                 W_J=r.get("W_J"), W_ratio=r.get("W_ratio"), periodic=(r.get("W_ratio") or 99) <= 1.5, strongest_cycle=(r.get("i_star_cycle") or 0) + 1,
                 Tmax_ein_K=r.get("Tmax_K"), Tmax_cpl_K=r.get("cpl_Tmax_K"), cap_active=r.get("cpl_cap_active"), cpl_status=r.get("cpl_status"), cpl_ok=r.get("cpl_ok"),
                 cpl_msg=r.get("cpl_msg"), fresh_ok=r.get("fr_ok"))
        o["E_naive_frozen"] = r.get(f"E_naive_fz_{d}")
        o["E_cyc_frozen"] = r.get(f"E_cyc_fz_{d}")
        o["E_naive_rebound"] = r.get(f"E_naive_rb_{d}")
        o["E_cyc_rebound"] = r.get(f"E_cyc_rb_{d}")
        if r["eos"] != "ideal":
            o["E_naive_frozen_P"], o["E_cyc_frozen_P"] = r.get("E_naive_fz_P"), r.get("E_cyc_fz_P")
            o["E_naive_rebound_P"], o["E_cyc_rebound_P"] = r.get("E_naive_rb_P"), r.get("E_cyc_rb_P")
        for k in ("E_cpl_full", "E_cpl_fresh", "E_cpl_fresh_cyc", "E_cpl_full_Wk", "E_cpl_full_window", "E_cpl_best_cycle", "E_cpl_steady"):
            o[k] = r.get(k)
        o["n_frozen_mol"], o["n_rebound_mol"] = r.get(f"n_fz_{d}"), r.get(f"n_rb_{d}")
        o["n_cpl_full_mol"], o["n_cpl_fresh_mol"] = r.get("cpl_n_star"), r.get("fr_n")
        o["cpl_strongest_cycle"] = r.get("cpl_i_star_cycle")
        o["cpl_inv_5cycles_mol"], o["cpl_dn_ss_mol"] = r.get("cpl_inv_5cycles_mol"), r.get("cpl_dn_ss_sum")
        o["wall_s"] = r.get("wall_s")
        # ratios (same definitions on both sides)
        def ratio(a, b):
            a, b = f(a), f(b)
            return a / b if (a == a and b == b and b > 0) else float("nan")
        o["ratio_full_over_frozen"] = ratio(o["E_cpl_full"], o["E_naive_frozen"])
        o["ratio_fresh_over_frozen"] = ratio(o["E_cpl_fresh"], o["E_naive_frozen"])
        o["ratio_freshcyc_over_frozen"] = ratio(o["E_cpl_fresh_cyc"], o["E_cyc_frozen"])
        o["ratio_full_over_rebound"] = ratio(o["E_cpl_full"], o["E_naive_rebound"])
        o["ratio_fresh_over_rebound"] = ratio(o["E_cpl_fresh"], o["E_naive_rebound"])
        o["ratio_freshcyc_over_rebound"] = ratio(o["E_cpl_fresh_cyc"], o["E_cyc_rebound"])
        out.append(o)
    return out


def write_csv(path, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if (isinstance(v, float) and math.isnan(v)) else v) for k, v in r.items()})


def fmt(x, p=3):
    x = f(x)
    return "-" if x != x else (f"{x:.{p}g}")


def main():
    rows = load("results_main.jsonl")
    tab = build(rows)
    write_csv(DATA / "coupled_floor_table.csv", tab)
    md = []
    for extra, name in (("results_tol1e-10.jsonl", "tol"), ("results_highT.jsonl", "highT")):
        r2 = load(extra)
        if r2:
            write_csv(DATA / f"coupled_floor_table_{name}.csv", build(r2))
    md.append(f"{len(tab)} jobs; failures: {sum(1 for t in tab if t.get('error') or t.get('cpl_ok') is False)}\n")
    for grp in ("a_top12", "a_yvar", "b_henglein", "c_h2", "d_reference"):
        md.append(f"\n### {grp}\n")
        md.append("| label | eos | f | PA | R0 | y | Tc | W r | Mach | phi | cap | frozen(n) | frozen(cyc) | rebound(n) | rebound(cyc) | cpl full | cpl fresh | cpl fresh cyc | full/fz | fresh/fz | freshcyc/fz | full/rb | fresh/rb | freshcyc/rb |")
        md.append("|" + "---|" * 24)
        for t in tab:
            if t.get("group") != grp:
                continue
            md.append("| " + " | ".join([str(t.get("label")), t["eos"], str(t["f_kHz"]), fmt(t["PA_atm"]), str(t["R0_um"]), fmt(t["y_CO2"]), fmt(t.get("Tc_K"), 4), fmt(t.get("W_ratio"), 3),
                                          fmt(t.get("Mach_max"), 3), fmt(t.get("phi_max"), 3), str(t.get("cap_active")), fmt(t.get("E_naive_frozen")), fmt(t.get("E_cyc_frozen")),
                                          fmt(t.get("E_naive_rebound")), fmt(t.get("E_cyc_rebound")), fmt(t.get("E_cpl_full")), fmt(t.get("E_cpl_fresh")), fmt(t.get("E_cpl_fresh_cyc")),
                                          fmt(t.get("ratio_full_over_frozen")), fmt(t.get("ratio_fresh_over_frozen")), fmt(t.get("ratio_freshcyc_over_frozen")),
                                          fmt(t.get("ratio_full_over_rebound")), fmt(t.get("ratio_fresh_over_rebound")), fmt(t.get("ratio_freshcyc_over_rebound"))]) + " |")
    (DATA / "analysis_out.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()
