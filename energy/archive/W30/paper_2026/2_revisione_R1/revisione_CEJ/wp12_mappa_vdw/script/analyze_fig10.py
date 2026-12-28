"""WP12 analisi 2: Fig. 10 coerente con vdW. Iac = 10 W/mL (PA/1.2)^2, nb = min(3500, nb,max = Iac/(W f)); E_coh = max(eps_scaled, W)/(n M). 'Attivo': Tmax >= 3000 K, resa frozen > 0, >= 3 nuclei per cella
(come a3_fig10_coherent.py di WP3). Ideale: pop_map.csv storico (dati del manoscritto); vdW: stato V (principale) e P. Uscite: data/fig10_vdw_cases.csv, fig10a_vdw_grid.csv, fig10b_vdw.csv, analysis_fig10_out.md."""
import csv
import os

import numpy as np

from floor_data import load_vdw
from wp12_common import KWH, M_CO2, OUT, REV, finite_pos, write_csv

POP = REV.parent.parent / "3_dati_e_script_analisi" / "data" / "pop_map.csv"
IAC0, NB, PA0 = 10.0, 3500.0, 1.2
FS = (20, 26.5, 30, 40, 50, 60, 80, 100, 150, 200, 250, 300)
PAS = (1.2, 1.5, 2.0, 2.5, 3.2)
RS = (3, 4, 5, 6, 8, 10)
GAS = {"Ar": "ArCO2_y0.2", "N2": "N2CO2_y0.2", "CO2rich": "CO2rich"}
NAN = float("nan")
THR_V = float(os.environ.get("VDW_THR", "3000"))      # soglia Tmax per "attivo" (vdW); ideale sempre 3000 K come WP3
SUF = os.environ.get("F10_SUFFIX", "")
BIG = 1e8                                           # E > BIG: nessun prodotto misurabile


def energies(f, PA, W, n):
    eps_fixed = IAC0 / (NB * f * 1e3)
    eps_scaled = IAC0 * (PA / PA0) ** 2 / (NB * f * 1e3)
    conv = 1.0 / (n * M_CO2 * KWH)
    return dict(E_fixed=eps_fixed * conv, E_scaled=eps_scaled * conv, E_floor=W * conv, E_coh=max(eps_scaled, W) * conv, E_fixed_capped=max(eps_fixed, W) * conv,
                capped_fixed=W > eps_fixed, capped_scaled=W > eps_scaled)


def cases():
    out = []
    for r in csv.DictReader(open(POP, encoding="utf-8")):
        gas = {"M_Ar_y0.2": "Ar", "M_N2_y0.2": "N2", "M_CO2rich": "CO2rich"}[r["tag"]]
        out.append(dict(model="ideal", gas=gas, f_kHz=float(r["f_kHz"]), PA_atm=float(r["PA_atm"]), R0_um=float(r["R0_um"]), Tmax=float(r["Tmax_K"]), Mach=float(r["max_Mach"]),
                        W=float(r["W_J"]), n=float(r["CO_fz"]), phi=NAN))
    V = load_vdw()
    for gname, tag in GAS.items():
        for (g, y, f, pa, R), v in V.items():
            if g != tag or f not in FS or R not in RS or (gname != "Ar" and pa != 2.0) or pa not in PAS:
                continue
            for d in ("V", "P"):
                n = v.get(f"CO_fz_{d}")
                out.append(dict(model=f"vdW_{d}", gas=gname, f_kHz=f, PA_atm=pa, R0_um=R, Tmax=v["Tmax_K"], Mach=v["max_Mach"], W=v["W_J"], n=n if isinstance(n, float) else NAN,
                                phi=v["packing_max"]))
    for c in out:
        c["active"] = bool(c["Tmax"] >= (3000 if c["model"] == "ideal" else THR_V) and finite_pos(c["n"]) and finite_pos(c["W"]))
        if c["active"]:
            c.update(energies(c["f_kHz"], c["PA_atm"], c["W"], c["n"]))
    return out


def med(x):
    return float(np.median(x)) if len(x) else NAN


def main():
    cs = cases()
    write_csv(OUT / f"fig10_vdw_cases{SUF}.csv", cs)
    models = ("ideal", "vdW_V", "vdW_P")
    print("# Analisi 2 - Fig. 10 coerente con vdW\n")
    for m in models:
        n_ar = sum(1 for c in cs if c["model"] == m and c["gas"] == "Ar")
        n_ar_act = sum(1 for c in cs if c["model"] == m and c["gas"] == "Ar" and c["active"])
        print(f"- {m}: casi Ar-CO2 y 0.2 = {n_ar} (attivi {n_ar_act}); N2 = {sum(1 for c in cs if c['model'] == m and c['gas'] == 'N2')}; CO2-rich = {sum(1 for c in cs if c['model'] == m and c['gas'] == 'CO2rich')}")
    grid = []
    for pa in PAS:
        for f in FS:
            rec = dict(PA_atm=pa, f_kHz=f)
            for m in models:
                allr = [c for c in cs if c["model"] == m and c["gas"] == "Ar" and c["PA_atm"] == pa and c["f_kHz"] == f]
                act = [c for c in allr if c["active"]]
                rec[f"{m}_n_cases"] = len(allr)
                rec[f"{m}_n_active"] = len(act)
                rec[f"{m}_Mach_median"] = med([c["Mach"] for c in allr])
                if len(act) >= 3:
                    for k in ("E_fixed", "E_scaled", "E_coh", "E_fixed_capped"):
                        rec[f"{m}_{k}_median"] = med([c[k] for c in act])
                    rec[f"{m}_E_coh_min"] = min(c["E_coh"] for c in act)
                    rec[f"{m}_R0_of_min"] = [c for c in act if c["E_coh"] == rec[f"{m}_E_coh_min"]][0]["R0_um"]
                    rec[f"{m}_n_capped_scaled"] = sum(c["capped_scaled"] for c in act)
                    rec[f"{m}_n_Mach_gt1"] = sum(c["Mach"] > 1 for c in act)
                    if m != "ideal":
                        rec[f"{m}_phi_median"] = med([c["phi"] for c in act])
                        rec[f"{m}_n_phi_gt05"] = sum(c["phi"] > 0.5 for c in act)
            for m in ("vdW_V", "vdW_P"):
                a, b = rec.get(f"{m}_E_coh_median"), rec.get("ideal_E_coh_median")
                rec[f"ratio_{m}_over_ideal"] = a / b if a and b and a < BIG and b < BIG else NAN
            grid.append(rec)
    write_csv(OUT / f"fig10a_vdw_grid{SUF}.csv", grid)

    def table(m, key, title):
        print(f"\n{title} (mediana su nuclei attivi R0 = 3-10 um; '-' = meno di tre attivi; '*' = Mach mediano > 1)\n")
        print("| PA \\ f (kHz) | " + " | ".join(f"{f:g}" for f in FS) + " |\n|" + "---|" * (len(FS) + 1))
        for pa in PAS:
            cells = []
            for f in FS:
                g = [x for x in grid if x["PA_atm"] == pa and x["f_kHz"] == f][0]
                k = f"{m}_{key}"
                cells.append("-" if k not in g else (">1e8" if g[k] > BIG else f"{g[k]:.3g}") + ('*' if g[m + '_Mach_median'] > 1 else ''))
            print(f"| {pa:g} | " + " | ".join(cells) + " |")
    for m in models:
        table(m, "E_coh_median", f"### E_AC coerente (Iac ~ PA^2, tetto), {m}")
    table("vdW_V", "E_fixed_median", "### E_AC a Iac fisso 10 W/mL, nb = 3500 (Fig. 10a come sottomessa), vdW_V")
    print("\n### Rapporto vdW_V / ideale della mediana coerente, per cella\n")
    print("| PA \\ f (kHz) | " + " | ".join(f"{f:g}" for f in FS) + " |\n|" + "---|" * (len(FS) + 1))
    for pa in PAS:
        cells = []
        for f in FS:
            g = [x for x in grid if x["PA_atm"] == pa and x["f_kHz"] == f][0]
            r = g["ratio_vdW_V_over_ideal"]
            cells.append("-" if not np.isfinite(r) else f"{r:.2f}")
        print(f"| {pa:g} | " + " | ".join(cells) + " |")
    for m in ("vdW_V", "vdW_P"):
        rr = np.array([g[f"ratio_{m}_over_ideal"] for g in grid if np.isfinite(g[f"ratio_{m}_over_ideal"])])
        if len(rr):
            print(f"\nRapporto mediane coerenti {m}/ideale su {len(rr)} celle: min {rr.min():.2f}, 10% {np.percentile(rr, 10):.2f}, mediana {np.median(rr):.2f}, 90% {np.percentile(rr, 90):.2f}, max {rr.max():.2f}")
    print("\n### Minimi (Ar-CO2 y = 0.2, frozen)\n")
    mins = []
    for m in models:
        for key, lab in (("E_fixed_median", "Iac fisso 10 W/mL, senza tetto (Fig. 10a sottomessa)"), ("E_fixed_capped_median", "Iac fisso, con tetto"), ("E_scaled_median", "Iac ~ PA^2, senza tetto"),
                         ("E_coh_median", "Iac ~ PA^2, con tetto (coerente)")):
            v = [g for g in grid if f"{m}_{key}" in g]
            if not v:
                continue
            b = min(v, key=lambda g: g[f"{m}_{key}"])
            ck = key.replace("_median", "")
            act = [c for c in cs if c["model"] == m and c["gas"] == "Ar" and c["active"]]
            nuc = min(act, key=lambda c: c[ck])
            ncap = sum(c["capped_fixed"] for c in act)
            ncap2 = sum(c["capped_scaled"] for c in act)
            nm1 = sum(c["Mach"] > 1 for c in act)
            rec = dict(model=m, scale=lab, min_median=b[f"{m}_{key}"], f_kHz=b["f_kHz"], PA_atm=b["PA_atm"], Mach_median=b[f"{m}_Mach_median"], best_nucleus=nuc[ck], nuc_f=nuc["f_kHz"], nuc_PA=nuc["PA_atm"],
                       nuc_R0=nuc["R0_um"], nuc_Mach=nuc["Mach"], n_active=len(act), n_cap_violated_fixed=ncap, n_cap_violated_scaled=ncap2, n_Mach_gt1=nm1)
            mins.append(rec)
            print(f"- {m}, {lab}: minimo della mediana = {b[f'{m}_{key}']:.3g} kWh/kg a {b['f_kHz']:g} kHz, {b['PA_atm']:g} atm (Mach mediano {b[f'{m}_Mach_median']:.2f}); miglior nucleo {nuc[ck]:.3g} "
                  f"({nuc['f_kHz']:g} kHz, {nuc['PA_atm']:g} atm, R0 {nuc['R0_um']:g}, Mach {nuc['Mach']:.2f}); nuclei attivi {len(act)}, tetto violato a Iac fisso {ncap} ({100 * ncap / len(act):.0f}%), "
                  f"con Iac~PA^2 {ncap2} ({100 * ncap2 / len(act):.0f}%), Mach>1 {nm1} ({100 * nm1 / len(act):.0f}%)")
    write_csv(OUT / f"fig10_vdw_minima{SUF}.csv", mins)
    for m in models:
        v = sorted([g for g in grid if f"{m}_E_coh_median" in g], key=lambda g: g[f"{m}_E_coh_median"])[:6]
        print(f"- {m}, 6 celle migliori (coerente): " + "; ".join(f"{g[f'{m}_E_coh_median']:.3g} ({g['f_kHz']:g} kHz, {g['PA_atm']:g} atm)" for g in v))
    for f, pa in ((250, 3.2), (300, 3.2)):
        g = [x for x in grid if x["f_kHz"] == f and x["PA_atm"] == pa][0]
        print(f"- cella {pa:g} atm, {f:g} kHz: fisso (ideale/vdW V) {g.get('ideal_E_fixed_median', NAN):.3g} / {g.get('vdW_V_E_fixed_median', NAN):.3g}; coerente {g.get('ideal_E_coh_median', NAN):.3g} / {g.get('vdW_V_E_coh_median', NAN):.3g}")
    print("\n### Fig. 10b: mediana coerente su nuclei a 2 atm; rapporti N2/Ar e CO2-rich/Ar\n")
    print("| f kHz | Ar ideale | Ar vdW V | Ar vdW P | N2 ideale | N2 vdW V | N2 vdW P | N2/Ar ideale | N2/Ar vdW V | N2/Ar vdW P | CO2rich ideale | CO2rich vdW V | CO2rich/Ar ideale | CO2rich/Ar vdW V | CO2rich/Ar vdW P |\n|" + "---|" * 15)
    rows = []
    for f in FS:
        rec = dict(f_kHz=f)
        for m in models:
            for g in ("Ar", "N2", "CO2rich"):
                s = [c for c in cs if c["model"] == m and c["gas"] == g and c["PA_atm"] == 2.0 and c["f_kHz"] == f and c["active"]]
                if len(s) >= 3:
                    rec[f"{g}_{m}_coh"] = med([c["E_coh"] for c in s])
                    rec[f"{g}_{m}_coh_min"] = min(c["E_coh"] for c in s)
                    rec[f"{g}_{m}_coh_max"] = max(c["E_coh"] for c in s)
                    rec[f"{g}_{m}_n_active"] = len(s)
            for g in ("N2", "CO2rich"):
                if f"{g}_{m}_coh" in rec and f"Ar_{m}_coh" in rec:
                    rec[f"{g}_over_Ar_{m}"] = rec[f"{g}_{m}_coh"] / rec[f"Ar_{m}_coh"]
        rows.append(rec)

        def gg(k, fmt="{:.3g}"):
            return fmt.format(rec[k]) if k in rec else "-"
        print(f"| {f:g} | " + " | ".join([gg("Ar_ideal_coh"), gg("Ar_vdW_V_coh"), gg("Ar_vdW_P_coh"), gg("N2_ideal_coh"), gg("N2_vdW_V_coh"), gg("N2_vdW_P_coh"), gg("N2_over_Ar_ideal", "{:.2f}"),
                                           gg("N2_over_Ar_vdW_V", "{:.2f}"), gg("N2_over_Ar_vdW_P", "{:.2f}"), gg("CO2rich_ideal_coh"), gg("CO2rich_vdW_V_coh"), gg("CO2rich_over_Ar_ideal", "{:.2f}"),
                                           gg("CO2rich_over_Ar_vdW_V", "{:.2f}"), gg("CO2rich_over_Ar_vdW_P", "{:.2f}")]) + " |")
    write_csv(OUT / f"fig10b_vdw{SUF}.csv", rows)
    print()
    for g in ("N2", "CO2rich"):
        for m in models:
            v = [r[f"{g}_over_Ar_{m}"] for r in rows if f"{g}_over_Ar_{m}" in r]
            v = [r[f"{g}_over_Ar_{m}"] for r in rows if f"{g}_over_Ar_{m}" in r and r[f"{g}_{m}_coh"] < BIG and r[f"Ar_{m}_coh"] < BIG]
            if v:
                print(f"- {g}/Ar, {m} (celle con E < 1e8): {min(v):.2f}-{max(v):.0f} su {len(v)} frequenze (mediana {np.median(v):.2f})")
    print("\n### Flag nella mappa (nuclei attivi, Ar y = 0.2)\n")
    for m in ("ideal", "vdW_V"):
        act = [c for c in cs if c["model"] == m and c["gas"] == "Ar" and c["active"]]
        if act:
            print(f"- {m}: attivi {len(act)}; Mach>1 {sum(c['Mach'] > 1 for c in act)} ({100 * sum(c['Mach'] > 1 for c in act) / len(act):.0f}%)" +
                  (f"; phi>0.5 {sum(c['phi'] > 0.5 for c in act)}; phi>0.7 {sum(c['phi'] > 0.7 for c in act)}" if m != "ideal" else ""))
    sel = [c for c in cs if c["model"] == "vdW_V" and c["gas"] == "Ar" and c["active"] and abs(c["PA_atm"] - 2.0) < 1e-9 and c["f_kHz"] in (200, 250, 300)]
    print("- nuclei attivi a 2 atm, 200-300 kHz (vdW V): " + "; ".join(f"{c['f_kHz']:g}/R0 {c['R0_um']:g}: E_coh {c['E_coh']:.3g}, Mach {c['Mach']:.2f}, phi {c['phi']:.2f}" for c in sorted(sel, key=lambda c: (c['f_kHz'], c['R0_um']))))


if __name__ == "__main__":
    main()
