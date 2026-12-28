"""Compito 2 (raffinamento): pavimento con contabilita' coerente per ciclo, E_floor,cyc = (W5+W6+W7)/((n5+n6+n7) M), sui casi candidati di run_refine.py (data/refine.csv).
Confronta con il valore 'naive' della griglia (resa del collasso piu' forte dei primi 5 cicli, W medio) e riporta i minimi globali raffinati. Scrive data/floor_refined.csv e
data/floor_refined_minima.csv."""
import numpy as np

from wp3_common import KWH, M_CO2, M_H2, OUT, read_csv, write_csv

CHAIN_MIN, CHAIN_LO, CHAIN_HI = 2.4, 3.6, 5.3
ELY_LO, ELY_HI, ELY_MIN = 47.0, 83.0, 39.4


def main():
    naive = {}
    for r in read_csv(OUT / "floor_all.csv"):
        if r["mode"] == "frozen":
            naive[(r["product"] == "H2", r["f_kHz"], r["PA_atm"], r["R0_um"], round(r["y_CO2"], 3))] = r
    rows = []
    for r in read_csv(OUT / "refine.csv"):
        if r.get("error") or not isinstance(r.get("W5"), float):
            continue
        h2 = r["gas"].startswith("ArH2O")
        M = M_H2 if h2 else M_CO2
        Ws = [r["W5"], r["W6"], r["W7"]]
        for mode, key in (("frozen", "fz"), ("rebound", "rb")):
            ns = [r.get(f"n_{key}{k}") for k in (5, 6, 7)]
            if any(not isinstance(n, float) for n in ns):
                continue
            ns = [max(n, 0.0) for n in ns]
            ok = sum(ns) > 0
            Tc = max(r.get(f"Tc{k}") if isinstance(r.get(f"Tc{k}"), float) else 0.0 for k in (5, 6, 7))
            rec = dict(product="H2" if h2 else "CO2->CO", y_CO2=r["y_CO2"], mode=mode, f_kHz=r["f_kHz"], PA_atm=r["PA_atm"], R0_um=r["R0_um"], Wsum_J=sum(Ws), nsum_mol=sum(ns),
                       E_floor_cyc=sum(Ws) / (sum(ns) * M * KWH) if ok and Tc > 400 else np.nan, W_ratio=max(Ws) / max(min(Ws), 1e-30), n_max_over_mean=max(ns) / (sum(ns) / 3) if ok else np.nan,
                       Mach=r["max_Mach"], mach_gt1=r["max_Mach"] > 1, Tc_K=Tc)
            nv = naive.get((h2, r["f_kHz"], r["PA_atm"], r["R0_um"], round(r["y_CO2"], 3))) if mode == "frozen" else None
            rec["E_floor_naive_frozen"] = nv["E_floor"] if nv else np.nan
            rows.append(rec)
    write_csv(OUT / "floor_refined.csv", rows)
    groups = [("CO2->CO, Ar-CO2 y=0.2", lambda r: r["product"] != "H2" and abs(r["y_CO2"] - 0.2) < 1e-9),
              ("CO2->CO, y free (0.05-0.4)", lambda r: r["product"] != "H2"),
              ("H2, Ar-H2O (y=0)", lambda r: r["product"] == "H2")]
    mins = []
    print("### Table 2f - refined floor (per-cycle accounting, cycles 5-7) on the candidate cases\n")
    print("| product | treatment | criterion | E_floor,cyc min | position | n_cases | naive value of the same case |\n|---|---|---|---|---|---|---|")
    for lab, sel in groups:
        for mode in ("frozen", "rebound"):
            sub = [r for r in rows if sel(r) and r["mode"] == mode and np.isfinite(r["E_floor_cyc"])]
            for crit, c in (("all", lambda r: True), ("Mach<=1", lambda r: not r["mach_gt1"]), ("periodic (W max/min<=1.5)", lambda r: r["W_ratio"] <= 1.5)):
                s = [r for r in sub if c(r)]
                if not s:
                    continue
                b = min(s, key=lambda r: r["E_floor_cyc"])
                mins.append(dict(group=lab, mode=mode, criterion=crit, **{k: b[k] for k in ("E_floor_cyc", "f_kHz", "PA_atm", "R0_um", "y_CO2", "Mach", "W_ratio", "Tc_K", "Wsum_J", "nsum_mol")}, n_cases=len(s)))
                print(f"| {lab} | {mode} | {crit} | {b['E_floor_cyc']:.3g} | {b['f_kHz']:g} kHz, {b['PA_atm']:g} atm, R0 {b['R0_um']:g} um" + (f", y {b['y_CO2']:g}" if b['product'] != 'H2' else "") +
                      f" (Mach {b['Mach']:.2f}, W max/min {b['W_ratio']:.2f}) | {len(s)} | {b['E_floor_naive_frozen']:.3g} |")
    write_csv(OUT / "floor_refined_minima.csv", mins)
    byf = []
    for f in sorted({r["f_kHz"] for r in rows}):
        rec = dict(f_kHz=f)
        for lab, sel, mode in (("co2_y0.2_frozen", groups[0][1], "frozen"), ("co2_yfree_frozen", groups[1][1], "frozen"), ("co2_y0.2_rebound", groups[0][1], "rebound"), ("h2_frozen", groups[2][1], "frozen"), ("h2_rebound", groups[2][1], "rebound")):
            s = [r for r in rows if sel(r) and r["mode"] == mode and r["f_kHz"] == f and np.isfinite(r["E_floor_cyc"])]
            if s:
                b = min(s, key=lambda r: r["E_floor_cyc"])
                rec[lab], rec[lab + "_PA"], rec[lab + "_R0"], rec[lab + "_y"], rec[lab + "_n_cases"] = b["E_floor_cyc"], b["PA_atm"], b["R0_um"], b["y_CO2"], len(s)
        byf.append(rec)
    write_csv(OUT / "floor_refined_by_frequency.csv", byf)
    print("\n### Ten best refined cases (frozen), per product\n")
    for lab, sel in groups[1:]:
        sub = sorted([r for r in rows if sel(r) and r["mode"] == "frozen" and np.isfinite(r["E_floor_cyc"])], key=lambda r: r["E_floor_cyc"])[:10]
        print(f"**{lab}**\n")
        for r in sub:
            print(f"- {r['E_floor_cyc']:.3g} (naive {r['E_floor_naive_frozen']:.3g}): {r['f_kHz']:g} kHz, {r['PA_atm']:g} atm, R0 {r['R0_um']:g} um" + (f", y {r['y_CO2']:g}" if r['product'] != 'H2' else "") +
                  f"; Mach {r['Mach']:.2f}; W max/min {r['W_ratio']:.2f}; strongest/mean yield {r['n_max_over_mean']:.2f}")
    print("\n### Ratios to references (refined, frozen, all)\n")
    for m in mins:
        if m["criterion"] == "all" and m["mode"] == "frozen":
            if m["group"].startswith("H2"):
                print(f"- {m['group']}: {m['E_floor_cyc']:.3g} = {m['E_floor_cyc'] / ELY_HI:.1f}-{m['E_floor_cyc'] / ELY_LO:.1f} x electrolysis (47-83); {m['E_floor_cyc'] / ELY_MIN:.1f} x 39.4")
            else:
                print(f"- {m['group']}: {m['E_floor_cyc']:.3g} = {m['E_floor_cyc'] / CHAIN_HI:.1f}-{m['E_floor_cyc'] / CHAIN_LO:.1f} x practical chain (3.6-5.3); {m['E_floor_cyc'] / CHAIN_MIN:.1f} x minimum 2.4")


if __name__ == "__main__":
    main()
