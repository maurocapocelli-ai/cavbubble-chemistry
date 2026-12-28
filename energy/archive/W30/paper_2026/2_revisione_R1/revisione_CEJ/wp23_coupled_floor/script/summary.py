"""Summary statistics of WP23 (reads data/results_*.jsonl via analyze.build). Writes data/summary.md, data/coupled_floor_all_conditions.csv and data/failures.csv.
Valid = coupled run reached 8 cycles (status 0), Tmax <= 12000 K, finite positive yield. Missing values are NaN (blank in the csv), never zero."""
import json
import math
from pathlib import Path

import numpy as np

import analyze as A

DATA = A.DATA


def nan(x):
    return x is None or (isinstance(x, float) and math.isnan(x)) or x == ""


def fl(x):
    return float("nan") if x is None else float(x)


def stats(v):
    v = np.array([x for x in v if x == x and np.isfinite(x)], float)
    if not len(v):
        return "n=0"
    return f"n={len(v)}: min {v.min():.3g}, median {np.median(v):.3g}, max {v.max():.3g}"


def main():
    main_rows = A.load("results_main.jsonl") + A.load("results_grid.jsonl") + A.load("results_yvar2.jsonl")
    tab = A.build(main_rows)
    A.write_csv(DATA / "coupled_floor_all_conditions.csv", tab)
    md = []
    # ---------------------------------------------------------------- failures
    fails = []
    for t, r in zip(tab, main_rows):
        why = []
        if r.get("error"):
            why.append(r["error"])
        if r.get("cpl_ok") is False or r.get("cpl_status") not in (0, None):
            why.append("full coupled run: " + str(r.get("cpl_msg") or r.get("cpl_status")))
        if r.get("fr_ok") is False:
            why.append("fresh restart: status %s" % r.get("fr_status"))
        for k in (5, 6, 7):
            if r.get(f"frc{k}_ok") is False:
                why.append(f"fresh restart cycle {k + 1}: status {r.get(f'frc{k}_status')}")
        if (r.get("cpl_Tmax_K") or 0) > A.__dict__.get("T_FAIL", 12000.0):
            why.append("T above 12000 K")
        if why:
            fails.append(dict(tag=r["tag"], why="; ".join(why)))
    A.write_csv(DATA / "failures.csv", fails)
    md.append(f"## Failures of the coupled integrations\n\n{len(fails)} of {len(tab)} runs with a problem: " + (json.dumps(fails) if fails else "none") + "\n")
    caps = [t["tag"] for t in tab if t.get("cap_active")]
    md.append(f"NASA cap active (coupled Tmax > 5000 K): {len(caps)} runs: {caps}\n")
    nonact = [t["tag"] for t in tab if t.get("Tc_K") is not None and t["Tc_K"] < 3000]
    md.append(f"Strongest collapse Tc < 3000 K (not activated): {nonact}\n")
    # ---------------------------------------------------------------- top12
    md.append("\n## Twelve best conditions of the vdW map (Ar-CO2, y = 0.2): coupled / frozen and coupled / rebound\n")
    for eos in ("vdw", "ideal"):
        sel = [t for t in tab if t.get("group") == "a_top12" and t["eos"] == eos]
        per = [t for t in sel if t.get("periodic")]
        md.append(f"\n**{eos}**, {len(sel)} conditions ({len(per)} periodic, W max/min <= 1.5)\n")
        for k, nm in (("ratio_full_over_frozen", "coupled (full run) / frozen (naive)"), ("ratio_fresh_over_frozen", "coupled (fresh gas, naive) / frozen (naive)"),
                      ("ratio_freshcyc_over_frozen", "coupled (fresh gas, per cycle) / frozen (per cycle)"), ("ratio_full_over_rebound", "coupled full / rebound (naive)"),
                      ("ratio_fresh_over_rebound", "coupled fresh / rebound (naive)")):
            md.append(f"- {nm}: all {stats([fl(t.get(k)) for t in sel])}; periodic {stats([fl(t.get(k)) for t in per])}")
        md.append(f"- E coupled full: {stats([fl(t.get('E_cpl_full')) for t in sel])}; fresh: {stats([fl(t.get('E_cpl_fresh')) for t in sel])}; fresh per cycle: {stats([fl(t.get('E_cpl_fresh_cyc')) for t in sel])}")
    # ---------------------------------------------------------------- overall CO2 minima
    md.append("\n## Minimum coupled floors over all CO2 conditions computed (top12, y variants, grid, Henglein, reference excluded)\n")
    for eos in ("vdw", "ideal"):
        co2 = [t for t in tab if t["eos"] == eos and t.get("product") == "CO" and t.get("group") in ("a_top12", "a_yvar", "g_grid")]
        for key in ("E_cpl_fresh", "E_cpl_full", "E_cpl_fresh_cyc"):
            c = sorted([t for t in co2 if not nan(t.get(key)) and fl(t.get(key)) > 0], key=lambda t: fl(t[key]))[:6]
            md.append(f"\n{eos}, {key}: {len(co2)} conditions; six lowest")
            md.append("| f kHz | PA atm | R0 um | y | E coupled | E frozen (naive) | E frozen (cyc) | E rebound (naive) | ratio c/fz | Mach | phi | W max/min | Tc K | group |")
            md.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
            for t in c:
                md.append(f"| {t['f_kHz']} | {t['PA_atm']} | {t['R0_um']} | {t['y_CO2']:.2f} | {fl(t[key]):.3g} | {fl(t.get('E_naive_frozen')):.3g} | {fl(t.get('E_cyc_frozen')):.3g} | "
                          f"{fl(t.get('E_naive_rebound')):.3g} | {fl(t.get('ratio_fresh_over_frozen')):.3g} | {fl(t.get('Mach_max')):.2f} | {fl(t.get('phi_max')):.2f} | {fl(t.get('W_ratio')):.2f} | {fl(t.get('Tc_K')):.0f} | {t.get('group')} |")
        # minimum over admissible (Mach < 1, periodic, Tc >= 3000) for vdW
        ok = [t for t in co2 if t.get("periodic") and fl(t.get("Mach_max")) < 1 and fl(t.get("Tc_K")) >= 3000 and not nan(t.get("E_cpl_fresh"))]
        if ok:
            b = min(ok, key=lambda t: fl(t["E_cpl_fresh"]))
            md.append(f"\n{eos}: lowest E_cpl_fresh among periodic (W max/min <= 1.5), Mach < 1, Tc >= 3000 K conditions: {fl(b['E_cpl_fresh']):.3g} at {b['f_kHz']} kHz, {b['PA_atm']} atm, R0 {b['R0_um']} um, y {b['y_CO2']} (frozen naive {fl(b['E_naive_frozen']):.3g}, ratio {fl(b['ratio_fresh_over_frozen']):.3g}, Mach {fl(b['Mach_max']):.2f})")
        if eos == "vdw":
            ok2 = [t for t in ok if fl(t.get("phi_max")) <= 0.5]
            if ok2:
                b = min(ok2, key=lambda t: fl(t["E_cpl_fresh"]))
                md.append(f"vdw also with phi <= 0.5: {fl(b['E_cpl_fresh']):.3g} at {b['f_kHz']} kHz, {b['PA_atm']} atm, R0 {b['R0_um']} um (ratio {fl(b['ratio_fresh_over_frozen']):.3g}, phi {fl(b['phi_max']):.2f})")
    # ---------------------------------------------------------------- the '2-7' test and the minimum at y = 0.2
    md.append("\n## Test of the factor 2-7 (coupled / frozen, same definitions)\n")
    for label, sel_fn in (("CO2, 12 best conditions, vdW", lambda t: t["group"] == "a_top12" and t["eos"] == "vdw"),
                          ("CO2, 12 best conditions, ideal", lambda t: t["group"] == "a_top12" and t["eos"] == "ideal"),
                          ("CO2, vdW, all 85 conditions with a collapse (top12, y variants, grid)", lambda t: t["group"] in ("a_top12", "a_yvar", "g_grid") and t["eos"] == "vdw"),
                          ("CO2, Henglein", lambda t: t["group"] == "b_henglein" and t["product"] == "CO"),
                          ("H2, 8 minimum conditions + Henglein, vdW", lambda t: t["group"] in ("c_h2", "b_henglein") and t["product"] == "H2" and t["eos"] == "vdw"),
                          ("H2, 8 minimum conditions + Henglein, ideal", lambda t: t["group"] in ("c_h2", "b_henglein") and t["product"] == "H2" and t["eos"] == "ideal"),
                          ("reference Ar y = 0.2", lambda t: t["group"] == "d_reference" and "Ar" in t["label"])):
        sel = [t for t in tab if sel_fn(t)]
        for key in ("ratio_fresh_over_frozen", "ratio_full_over_frozen"):
            v = np.array([fl(t.get(key)) for t in sel], float)
            v = v[np.isfinite(v)]
            if len(v):
                md.append(f"- {label}, {key}: n={len(v)}, in [2, 7]: {int(((v >= 2) & (v <= 7)).sum())}, below 2: {int((v < 2).sum())}, above 7: {int((v > 7).sum())}; min {v.min():.3g}, median {np.median(v):.3g}, max {v.max():.3g}")
    md.append("\n## Lowest coupled floors at y = 0.2 (vdW), by constraint\n")
    for nm, cond in (("all with a coupled yield", lambda t: True), ("periodic (W max/min <= 1.5)", lambda t: t.get("periodic")),
                     ("periodic, Mach < 1, phi <= 0.6", lambda t: t.get("periodic") and fl(t.get("Mach_max")) < 1 and fl(t.get("phi_max")) <= 0.6)):
        c = [t for t in tab if t["eos"] == "vdw" and t.get("product") == "CO" and abs(t["y_CO2"] - 0.2) < 1e-9 and t.get("group") in ("a_top12", "g_grid") and cond(t) and not nan(t.get("E_cpl_fresh"))]
        c = sorted(c, key=lambda t: fl(t["E_cpl_fresh"]))[:3]
        md.append(f"- {nm}: " + "; ".join(f"{fl(t['E_cpl_fresh']):.3g} ({t['f_kHz']} kHz, {t['PA_atm']} atm, R0 {t['R0_um']}; frozen {fl(t['E_naive_frozen']):.3g}; Mach {fl(t['Mach_max']):.2f}, phi {fl(t['phi_max']):.2f}, W max/min {fl(t['W_ratio']):.2f})" for t in c))
    # no-yield / missing counts
    miss = [t for t in tab if t.get("product") == "CO" and nan(t.get("E_cpl_fresh")) and not t.get("error")]
    md.append(f"\nCO conditions with no coupled floor (no net yield or no valid collapse, left missing): {len(miss)} of {sum(1 for t in tab if t.get('product') == 'CO')}: {[t['tag'] for t in miss][:40]}")
    # ---------------------------------------------------------------- H2
    md.append("\n## H2 minimum conditions (Ar-H2O)\n")
    for eos in ("vdw", "ideal"):
        sel = [t for t in tab if t.get("group") == "c_h2" and t["eos"] == eos]
        per = [t for t in sel if t.get("periodic")]
        md.append(f"\n**{eos}**: {len(sel)} conditions ({len(per)} periodic)")
        for k in ("ratio_full_over_frozen", "ratio_fresh_over_frozen", "ratio_freshcyc_over_frozen", "ratio_fresh_over_rebound"):
            md.append(f"- {k}: all {stats([fl(t.get(k)) for t in sel])}; periodic {stats([fl(t.get(k)) for t in per])}")
        for key in ("E_cpl_fresh", "E_cpl_full", "E_cpl_fresh_cyc"):
            c = sorted([t for t in sel if not nan(t.get(key)) and fl(t.get(key)) > 0], key=lambda t: fl(t[key]))[:3]
            md.append(f"- lowest {key}: " + "; ".join(f"{fl(t[key]):.3g} ({t['f_kHz']} kHz, {t['PA_atm']:.3g} atm, R0 {t['R0_um']}, W max/min {fl(t['W_ratio']):.2g}, frozen {fl(t['E_naive_frozen']):.3g})" for t in c))
    # ---------------------------------------------------------------- tolerance
    tol = A.load("results_tol1e-10.jsonl")
    if tol:
        md.append("\n## Tolerance check (rtol 1e-8 against 1e-10 of the radial/thermal integration)\n")
        md.append("| tag | quantity | rtol 1e-8 | rtol 1e-10 | rel. diff |\n|---|---|---|---|---|")
        base = {r["tag"]: r for r in main_rows}
        for r in tol:
            b = base.get(r["tag"])
            for k in ("W_J", "E_naive_fz_V", "E_naive_fz_P", "E_cpl_full", "E_cpl_fresh", "E_cpl_fresh_cyc", "cpl_n_star", "fr_n", "Tmax_K", "cpl_Tmax_K"):
                if b and b.get(k) is not None and r.get(k) is not None:
                    d = (r[k] - b[k]) / b[k] if b[k] else float("nan")
                    md.append(f"| {r['tag']} | {k} | {b[k]:.6g} | {r[k]:.6g} | {d:+.2e} |")
    # ---------------------------------------------------------------- highT
    hot = A.load("results_highT.jsonl")
    if hot:
        md.append("\n## NASA cap check (gri30_highT, thermodynamics to 6000 K, cap 6000 K) against gri30 with cap 5000 K, conditions with Tmax > 4800 K\n")
        md.append("| tag | cpl Tmax 5000-cap | cpl Tmax highT | E_cpl_fresh 5000-cap | highT | rel. | E_cpl_full 5000-cap | highT | rel. |\n|---|---|---|---|---|---|---|---|---|")
        base = {r["tag"]: r for r in main_rows}
        for r in hot:
            b = base.get(r["tag"])
            if not b:
                continue
            def g(d, k):
                return d.get(k) if d.get(k) is not None else float("nan")
            md.append(f"| {r['tag']} | {g(b,'cpl_Tmax_K'):.0f} | {g(r,'cpl_Tmax_K'):.0f} | {g(b,'E_cpl_fresh'):.4g} | {g(r,'E_cpl_fresh'):.4g} | {(g(r,'E_cpl_fresh')/g(b,'E_cpl_fresh')-1):+.1%} | {g(b,'E_cpl_full'):.4g} | {g(r,'E_cpl_full'):.4g} | {(g(r,'E_cpl_full')/g(b,'E_cpl_full')-1):+.1%} |")
    (DATA / "summary.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()


def near_min_block():
    """Active (Tc >= 3000 K) CO2 conditions within +50% of the frozen minimum: ratio statistics, appended to summary.md."""
    rows = A.load("results_main.jsonl") + A.load("results_grid.jsonl") + A.load("results_yvar2.jsonl")
    tab = A.build(rows)
    md = ["\n## Near-minimum region: active (Tc >= 3000 K) CO2 conditions whose frozen per-cycle floor (the headline definition, same eos) is within 1.5 x the lowest frozen floor of the set\n"]
    for eos in ("vdw", "ideal"):
        co2 = [t for t in tab if t["eos"] == eos and t.get("product") == "CO" and t.get("group") in ("a_top12", "a_yvar", "g_grid") and t.get("Tc_K", 0) >= 3000
               and not nan(t.get("E_cyc_frozen")) and not nan(t.get("E_cpl_fresh_cyc"))]
        if not co2:
            continue
        fmin = min(fl(t["E_cyc_frozen"]) for t in co2)
        near = [t for t in co2 if fl(t["E_cyc_frozen"]) <= 1.5 * fmin]
        for key in ("ratio_freshcyc_over_frozen", "ratio_fresh_over_frozen", "ratio_full_over_frozen"):
            md.append(f"- {eos}, {key}: {len(near)} of {len(co2)} active conditions within 1.5 x {fmin:.3g}: {stats([fl(t[key]) for t in near])}; periodic only: {stats([fl(t[key]) for t in near if t.get('periodic')])}")
        md.append(f"- {eos}, E_cpl_fresh_cyc over the same conditions: {stats([fl(t['E_cpl_fresh_cyc']) for t in near])}; E_cpl_fresh: {stats([fl(t['E_cpl_fresh']) for t in near])}; E_cpl_full: {stats([fl(t['E_cpl_full']) for t in near])}")
    with open(DATA / "summary.md", "a", encoding="utf-8") as fh:
        fh.write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    near_min_block()
