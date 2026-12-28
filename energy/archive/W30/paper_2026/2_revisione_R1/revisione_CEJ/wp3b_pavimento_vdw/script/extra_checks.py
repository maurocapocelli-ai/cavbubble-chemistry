"""Controlli aggiuntivi WP3b: (1) i run ideali ricalcolati con la copia WP1 coincidono con i dati WP3 (floor_refined.csv, scenario.csv)?
(2) regione vicina al minimo (entro 15% e 30% dal minimo) per ideale / vdW(V) / vdW(P); (3) Henglein: massimo di CO su y con i dati WP1 (henglein_chem.csv, sola lettura).
Scrive data/verify_ideal_vs_wp3.csv, data/near_min_region.csv, data/henglein_max_over_y_wp1.csv e stampa tabelle."""
import csv

import numpy as np

from wp3b_common import KWH, M_CO2, OUT, REV, WP3_DATA, eps_merouani, read_csv, write_csv


def main():
    cmp_rows = read_csv(OUT / "compare_all_points.csv")
    # (1) verifica contro WP3
    ref = {}
    for r in read_csv(WP3_DATA / "floor_refined.csv"):
        ref[(r["product"], r["mode"], r["f_kHz"], r["PA_atm"], r["R0_um"], round(r["y_CO2"], 3))] = r["E_floor_cyc"]
    rows, devs = [], []
    for r in cmp_rows:
        prod = "H2" if str(r["gas"]).startswith("ArH2O") else "CO2->CO"
        y = 0.0 if prod == "H2" else float(str(r["gas"]).split("_y")[1])
        for mode, key in (("frozen", "fz"), ("rebound", "rb")):
            k = (prod, mode, r["f_kHz"], r["PA_atm"], r["R0_um"], round(y, 3))
            if k in ref and np.isfinite(ref[k]) and np.isfinite(r[f"floor_cyc_{key}_ideal"]) and r["T_liquid"] == 300.0:
                rel = r[f"floor_cyc_{key}_ideal"] / ref[k] - 1
                devs.append(abs(rel))
                rows.append(dict(product=prod, mode=mode, f_kHz=r["f_kHz"], PA_atm=r["PA_atm"], R0_um=r["R0_um"], y_CO2=y, E_wp3=ref[k], E_this_run_ideal=r[f"floor_cyc_{key}_ideal"], rel_diff=rel))
    write_csv(OUT / "verify_ideal_vs_wp3.csv", rows)
    d = np.array(devs)
    print(f"### Verifica: pavimento per ciclo ideale (questo lavoro) contro WP3 floor_refined.csv: {len(d)} confronti, scarto relativo max {d.max():.2e}, mediana {np.median(d):.2e}\n")

    # (2) regione vicina al minimo
    g = [r for r in cmp_rows if r["gas"] == "ArCO2_y0.2" and r["T_liquid"] == 300.0]
    out = []
    print("### Regione vicina al minimo (CO2->CO, y=0.2, frozen/rebound, tutti i punti calcolati = mini-griglia + extra)\n")
    print("| trattamento | EOS | minimo | punti entro +15% | punti entro +30% | elenco entro +15% (f kHz/PA atm/R0 um) |\n|---|---|---|---|---|---|")
    for mode in ("fz", "rb"):
        for var, col in (("ideale", f"floor_cyc_{mode}_ideal"), ("vdW(V)", f"floor_cyc_{mode}_vdw_V"), ("vdW(P)", f"floor_cyc_{mode}_vdw_P")):
            s = [r for r in g if np.isfinite(r[col])]
            m = min(r[col] for r in s)
            n15 = [r for r in s if r[col] <= 1.15 * m]
            n30 = [r for r in s if r[col] <= 1.30 * m]
            out.append(dict(mode=mode, eos=var, E_min=m, n_within15=len(n15), n_within30=len(n30), list15="; ".join(f"{r['f_kHz']:g}/{r['PA_atm']:g}/{r['R0_um']:g}" for r in n15)))
            print(f"| {'frozen' if mode == 'fz' else 'rebound'} | {var} | {m:.3g} | {len(n15)} | {len(n30)} | " + "; ".join(f"{r['f_kHz']:g}/{r['PA_atm']:g}/{r['R0_um']:g} ({r[col]:.3g})" for r in n15) + " |")
    write_csv(OUT / "near_min_region.csv", out)
    # frozen: intervallo di frequenza, pressione, raggio dei punti entro 30% dal minimo, per ideale e vdW(V)
    print("\nIntervalli (punti entro +30% del minimo, frozen):\n")
    for var, col in (("ideale", "floor_cyc_fz_ideal"), ("vdW(V)", "floor_cyc_fz_vdw_V"), ("vdW(P)", "floor_cyc_fz_vdw_P")):
        s = [r for r in g if np.isfinite(r[col])]
        m = min(r[col] for r in s)
        n30 = [r for r in s if r[col] <= 1.30 * m]
        print(f"- {var}: f {min(r['f_kHz'] for r in n30):g}-{max(r['f_kHz'] for r in n30):g} kHz, PA {min(r['PA_atm'] for r in n30):g}-{max(r['PA_atm'] for r in n30):g} atm, R0 {min(r['R0_um'] for r in n30):g}-{max(r['R0_um'] for r in n30):g} um ({len(n30)} punti)")
    # punti con pavimento frozen < 30 kWh/kg: quanti, e rapporto vdW(V)/ideale
    print("\nPunti con pavimento frozen < 30 kWh/kg in almeno uno dei tre trattamenti: rapporto vdW(V)/ideale e vdW(P)/ideale\n")
    sel = [r for r in g if any(np.isfinite(r[c]) and r[c] < 30 for c in ("floor_cyc_fz_ideal", "floor_cyc_fz_vdw_V", "floor_cyc_fz_vdw_P"))]
    rv = np.array([r["floor_cyc_fz_ratio_V"] for r in sel])
    rp = np.array([r["floor_cyc_fz_ratio_P"] for r in sel])
    print(f"- n = {len(sel)}; vdW(V)/ideale: min {rv.min():.2f}, mediana {np.median(rv):.2f}, max {rv.max():.2f}; vdW(P)/ideale: min {rp.min():.2f}, mediana {np.median(rp):.2f}, max {rp.max():.2f}")
    rows2 = []
    for lab, sel2 in (("frozen", [r for r in g if any(np.isfinite(r[c]) and r[c] < 30 for c in ("floor_cyc_fz_ideal", "floor_cyc_fz_vdw_V", "floor_cyc_fz_vdw_P"))]),):
        rows2.append(dict(group=lab, n=len(sel2), ratioV_min=rv.min(), ratioV_med=np.median(rv), ratioV_max=rv.max(), ratioP_min=rp.min(), ratioP_med=np.median(rp), ratioP_max=rp.max()))
    write_csv(OUT / "ratios_near_floor_frozen.csv", rows2)

    # (3) Henglein, massimo di CO su y (dati WP1)
    print("\n### Henglein: massimo di CO su y (dati WP1 henglein_chem.csv, gri30; stesso profilo a 5 cicli) e E a frequenza abbinata (eps_M = %.3g J)\n" % eps_merouani(300))
    p = REV / "wp1_fisica" / "risultati" / "henglein_chem.csv"
    rows = [r for r in csv.DictReader(open(p, encoding="utf-8")) if r["mech"] == "gri30" and r["eos"] in ("ideal", "vdw")]
    e300 = eps_merouani(300)
    res = []
    print("| EOS (stato) | trattamento | y del massimo | CO max (mol) | E = eps_M/(n M) (kWh/kg CO2) | CO a y=0.2 |\n|---|---|---|---|---|---|")
    for eos, dd, lab in (("ideal", "P", "ideale"), ("vdw", "V", "vdW(V)"), ("vdw", "P", "vdW(P)")):
        for t, tl in (("frozen", "frozen"), ("replay", "rebound")):
            s = sorted([(float(r["y"]), float(r["CO"])) for r in rows if r["eos"] == eos and r["density_from"] == dd and r["treat"] == t])
            b = max(s, key=lambda x: x[1])
            c2 = [x[1] for x in s if abs(x[0] - 0.2) < 1e-9][0]
            res.append(dict(eos=lab, treatment=tl, y_max=b[0], CO_max=b[1], E_kWhkg=e300 / (b[1] * M_CO2 * KWH), CO_y02=c2))
            print(f"| {lab} | {tl} | {b[0]:.2f} | {b[1]:.4g} | {e300 / (b[1] * M_CO2 * KWH):.4g} | {c2:.4g} |")
    write_csv(OUT / "henglein_max_over_y_wp1.csv", res)


if __name__ == "__main__":
    main()
