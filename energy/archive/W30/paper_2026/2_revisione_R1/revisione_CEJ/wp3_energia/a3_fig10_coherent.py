"""Compito 3 (R2-7): Fig. 10 con scala coerente. Definizione:
   Iac(PA) = 10 W/mL x (PA/1.2 atm)^2   (la potenza acustica per volume cresce come il quadrato dell'ampiezza, I = PA^2/(2 rho c); 10 W/mL a 1.2 atm come nello scenario),
   nb = 3500 mL^-1 (scenario), limitata a nb,max = Iac/(W f) quando la scenario densita' violerebbe il tetto (n_b W f > Iac).
   E_AC,coherent = max( E_scaled , E_floor ),   E_scaled = Iac(PA)/(nb f n M),   E_floor = W/(n M).
Ingressi: OLD/pop_map.csv (Ar-CO2 y=0.2 su f x PA x R0 = 3,4,5,6,8,10 um; N2 e CO2-rich a 2 atm) con W_J e rese; per rigenerare con un altro modello usare run_grid.py popmap (opzionale)
e data/s10.csv (R0 = 4.5 um, 5 gas; Tab. S10). 'Attivo' come in Fig. 10 (Tmax >= 3000 K, almeno 3 nuclei) per le mappe; Tc > 400 K per la Tab. S10 (come ac_stats.py).
Uscite: data/fig10a_coherent_grid.csv (mediane per cella), data/fig10_coherent_cases.csv (tutti i casi), data/fig10b_coherent.csv, data/table_s10_coherent.csv; stampa tabelle."""
import os

import numpy as np

from wp3_common import KWH, M_CO2, OLD, OUT, finite_pos, load_popmap, read_csv, write_csv

IAC0, NB, PA0 = 10.0, 3500.0, 1.2



def energies(f, PA, W, n):
    eps_fixed = IAC0 / (NB * f * 1e3)
    eps_scaled = IAC0 * (PA / PA0) ** 2 / (NB * f * 1e3)
    conv = 1.0 / (n * M_CO2 * KWH)
    return dict(E_fixed=eps_fixed * conv, E_scaled=eps_scaled * conv, E_floor=W * conv, E_coh=max(eps_scaled, W) * conv, E_fixed_capped=max(eps_fixed, W) * conv,
                capped_fixed=W > eps_fixed, capped_scaled=W > eps_scaled, eta_fixed=W / eps_fixed, eta_scaled=W / eps_scaled)


def main():
    pm = load_popmap()
    cases = []
    for r in pm:
        if not (r["Tmax_K"] >= 3000 and finite_pos(r["CO_fz"]) and finite_pos(r["W_J"])):
            continue
        e = energies(r["f_kHz"], r["PA_atm"], r["W_J"], r["CO_fz"])
        cases.append(dict(tag=r["tag"], f_kHz=r["f_kHz"], PA_atm=r["PA_atm"], R0_um=r["R0_um"], Mach=r["max_Mach"], W_J=r["W_J"], n_CO_frozen=r["CO_fz"], **e))
    write_csv(OUT / "fig10_coherent_cases.csv", cases)

    # --- mappa Fig. 10a (Ar-CO2 y=0.2)
    ar = [c for c in cases if c["tag"] == "M_Ar_y0.2"]
    fs = sorted({c["f_kHz"] for c in ar})
    pas = sorted({c["PA_atm"] for c in ar})
    grid = []
    for pa in pas:
        for f in fs:
            s = [c for c in ar if c["PA_atm"] == pa and c["f_kHz"] == f]
            allr = [r for r in pm if r["tag"] == "M_Ar_y0.2" and r["PA_atm"] == pa and r["f_kHz"] == f]
            rec = dict(PA_atm=pa, f_kHz=f, n_active=len(s), Mach_median=float(np.median([r["max_Mach"] for r in allr])) if allr else np.nan)
            if len(s) >= 3:
                for k in ("E_fixed", "E_scaled", "E_coh", "E_fixed_capped"):
                    rec[k + "_median"] = float(np.median([c[k] for c in s]))
                    rec[k + "_min"] = float(min(c[k] for c in s))
                rec["n_capped_fixed"] = sum(c["capped_fixed"] for c in s)
                rec["n_capped_scaled"] = sum(c["capped_scaled"] for c in s)
                rec["R0_of_min_coh"] = [c for c in s if c["E_coh"] == rec["E_coh_min"]][0]["R0_um"]
            grid.append(rec)
    write_csv(OUT / "fig10a_coherent_grid.csv", grid)

    def table(key, title):
        print(f"\n{title} (median over active nuclei R0 = 3-10 um; '-' = fewer than three active; '*' = median Mach > 1)\n")
        print("| PA \\ f (kHz) | " + " | ".join(f"{f:g}" for f in fs) + " |\n|" + "---|" * (len(fs) + 1))
        for pa in pas:
            cells = []
            for f in fs:
                g = [x for x in grid if x["PA_atm"] == pa and x["f_kHz"] == f][0]
                cells.append("-" if key not in g else f"{g[key]:.3g}{'*' if g['Mach_median'] > 1 else ''}")
            print(f"| {pa:g} | " + " | ".join(cells) + " |")

    table("E_fixed_median", "### Table 3a - E_AC at fixed Iac = 10 W/mL, nb = 3500 (current Fig. 10a, no cap check)")
    table("E_scaled_median", "### Table 3b - E_AC with Iac = 10 (PA/1.2)^2 W/mL, nb = 3500, without cap")
    table("E_coh_median", "### Table 3c - E_AC coherent: Iac = 10 (PA/1.2)^2 W/mL, nb = min(3500, nb,max)")
    table("E_fixed_capped_median", "### Table 3d - E_AC at fixed Iac = 10 W/mL with nb limited to nb,max (cap only)")

    def gmin(key, lab):
        v = [g for g in grid if key in g]
        b = min(v, key=lambda g: g[key])
        nuc = [c for c in ar if c[key.replace("_median", "")] == min(x[key.replace("_median", "")] for x in ar)][0]
        print(f"- {lab}: minimum of the median over nuclei = {b[key]:.3g} kWh/kg at {b['f_kHz']:g} kHz, {b['PA_atm']:g} atm (median Mach {b['Mach_median']:.2f}); "
              f"best single nucleus = {nuc[key.replace('_median', '')]:.3g} at {nuc['f_kHz']:g} kHz, {nuc['PA_atm']:g} atm, R0 {nuc['R0_um']:g} um (Mach {nuc['Mach']:.2f})")
    print("\n### Table 3e - minima (Ar-CO2 y=0.2, frozen)\n")
    gmin("E_fixed_median", "fixed Iac, no cap (Fig. 10a as submitted)")
    gmin("E_fixed_capped_median", "fixed Iac, with cap")
    gmin("E_scaled_median", "Iac ~ PA^2, no cap")
    gmin("E_coh_median", "Iac ~ PA^2, with cap (coherent)")
    n_act = len(ar)
    print(f"\nActive nuclei: {n_act}; cap violated at fixed Iac: {sum(c['capped_fixed'] for c in ar)} ({100 * sum(c['capped_fixed'] for c in ar) / n_act:.0f}%); with Iac~PA^2: "
          f"{sum(c['capped_scaled'] for c in ar)} ({100 * sum(c['capped_scaled'] for c in ar) / n_act:.0f}%); with Mach>1: {sum(c['Mach'] > 1 for c in ar)} ({100 * sum(c['Mach'] > 1 for c in ar) / n_act:.0f}%)")
    # cella di Fig. 10a citata dal manoscritto: 3.2 atm, 250-300 kHz (22 kWh/kg)
    for f in (250.0, 300.0):
        g = [x for x in grid if x["PA_atm"] == 3.2 and x["f_kHz"] == f]
        if g and "E_fixed_median" in g[0]:
            g = g[0]
            print(f"- Cell 3.2 atm, {f:g} kHz: fixed {g['E_fixed_median']:.3g}; capped {g['E_fixed_capped_median']:.3g}; Iac~PA^2 {g['E_scaled_median']:.3g}; coherent {g['E_coh_median']:.3g}; nuclei capped at fixed Iac {g['n_capped_fixed']}/{g['n_active']}")

    # --- Fig. 10b: Ar, N2 e CO2-rich a 2 atm
    rows = []
    print("\n### Table 3f - Fig. 10b: median E_AC over nuclei at 2 atm (fixed / coherent), Ar vs N2 vs CO2-rich\n")
    print("| f kHz | Ar fixed | Ar coh | N2 fixed | N2 coh | N2/Ar (coh) | CO2-rich fixed | CO2-rich coh | CO2rich/Ar (coh) |\n|---|---|---|---|---|---|---|---|---|")
    for f in fs:
        rec = dict(f_kHz=f)
        for tag, lab in (("M_Ar_y0.2", "Ar"), ("M_N2_y0.2", "N2"), ("M_CO2rich", "CO2rich")):
            s = [c for c in cases if c["tag"] == tag and abs(c["PA_atm"] - 2.0) < 1e-9 and c["f_kHz"] == f]
            if len(s) >= 3:
                rec[lab + "_fixed"] = float(np.median([c["E_fixed"] for c in s]))
                rec[lab + "_coh"] = float(np.median([c["E_coh"] for c in s]))
                rec[lab + "_fixed_min"] = float(min(c["E_fixed"] for c in s))
                rec[lab + "_fixed_max"] = float(max(c["E_fixed"] for c in s))
                rec[lab + "_coh_min"] = float(min(c["E_coh"] for c in s))
                rec[lab + "_coh_max"] = float(max(c["E_coh"] for c in s))
                rec[lab + "_n_active"] = len(s)
        rows.append(rec)
        g = lambda k: f"{rec[k]:.3g}" if k in rec else "-"  # noqa: E731
        rn = f"{rec['N2_coh'] / rec['Ar_coh']:.2f}" if "N2_coh" in rec and "Ar_coh" in rec else "-"
        rc = f"{rec['CO2rich_coh'] / rec['Ar_coh']:.2f}" if "CO2rich_coh" in rec and "Ar_coh" in rec else "-"
        print(f"| {f:g} | {g('Ar_fixed')} | {g('Ar_coh')} | {g('N2_fixed')} | {g('N2_coh')} | {rn} | {g('CO2rich_fixed')} | {g('CO2rich_coh')} | {rc} |")
    write_csv(OUT / "fig10b_coherent.csv", rows)

    # --- Tab. S10 coerente (R0 = 4.5 um, griglia di 12 frequenze x 5 ampiezze, 5 gas)
    sp = OUT / "s10.csv"
    if sp.exists():
        s10 = read_csv(sp)
        names = {"Ar_y0p2": "Ar, y = 0.2", "N2_y0p2": "N2, y = 0.2", "Ar_y0p9": "Ar, y = 0.9", "N2_y0p9": "N2, y = 0.9", "CO2rich_y0p9": "CO2-rich, y = 0.9"}
        out = []
        print("\n### Table S10 recomputed (R0 = 4.5 um, frozen; kWh/kg CO2): E at 26.5 kHz 1.2 atm | min fixed Iac | min Iac~PA^2 (no cap) | min Iac~PA^2 with cap\n")
        print("| gas | E(26.5 kHz, 1.2 atm) | min, fixed Iac | min, Iac ~ PA^2 | min, Iac ~ PA^2 with cap | cap violated at the min of 'Iac~PA^2' |\n|---|---|---|---|---|---|")
        for g, lab in names.items():
            sub = [r for r in s10 if r["tag"].startswith(g + "|") and isinstance(r.get("Tc_K"), float) and r["Tc_K"] > 400 and finite_pos(r["CO_fz"]) and finite_pos(r["W_J"])]
            if not sub:
                continue
            cs = [dict(f=r["f_kHz"], PA=r["PA_atm"], W=r["W_J"], Mach=r["max_Mach"], **energies(r["f_kHz"], r["PA_atm"], r["W_J"], r["CO_fz"])) for r in sub]
            ref = [c for c in cs if c["f"] == 26.5 and abs(c["PA"] - 1.2) < 1e-9]
            a, b, d = min(cs, key=lambda c: c["E_fixed"]), min(cs, key=lambda c: c["E_scaled"]), min(cs, key=lambda c: c["E_coh"])
            rec = dict(gas=lab, E_ref=ref[0]["E_fixed"] if ref else np.nan, min_fixed=a["E_fixed"], at_fixed=f"{a['f']:g} kHz, {a['PA']:g} atm", min_scaled=b["E_scaled"], at_scaled=f"{b['f']:g} kHz, {b['PA']:g} atm",
                       min_coh=d["E_coh"], at_coh=f"{d['f']:g} kHz, {d['PA']:g} atm", cap_at_min_scaled=b["capped_scaled"], cap_violated_fixed_at_min_fixed=a["capped_fixed"],
                       Mach_at_min_coh=d["Mach"], n_active=len(cs))
            out.append(rec)
            print(f"| {lab} | {rec['E_ref']:.4g} | {a['E_fixed']:.3g} ({rec['at_fixed']}){' [cap violated]' if a['capped_fixed'] else ''} | {b['E_scaled']:.3g} ({rec['at_scaled']}) | "
                  f"{d['E_coh']:.3g} ({rec['at_coh']}; Mach {d['Mach']:.2f}) | {'yes' if b['capped_scaled'] else 'no'} |")
        write_csv(OUT / "table_s10_coherent.csv", out)


if __name__ == "__main__":
    main()
