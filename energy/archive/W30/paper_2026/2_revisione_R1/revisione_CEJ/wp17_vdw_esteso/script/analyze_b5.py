"""WP17 blocco 5: righe rimanenti di Tab. S10 con vdW (R0 = 4.5 um; Ar y = 0.9, N2 y = 0.9, CO2-rich) accanto all'ideale di WP3 (s10.csv); in coda anche le due righe y = 0.2 di WP12 (per avere la tabella completa).
Stessa definizione di WP12 analyze_s10.py / WP3 a3_fig10_coherent.py: E al riferimento (26.5 kHz, 1.2 atm), minimo a Iac fisso 10 W/mL (nb = 3500), minimo con Iac ~ PA^2 e tetto (coerente).
Uscite: data/b5_table_s10_vdw.csv, data/b5_s10_cases.csv, stdout -> data/b5_analysis_out.md."""
import numpy as np

from analyze_fig10 import energies
from wp17_common import OUT, W12, WP3_DATA, finite_pos, read_csv, write_csv

NAN = float("nan")
GASES = (("Ar, y = 0.9", "Ar_y0p9", "ArCO2_y0.9", "b5"), ("N2, y = 0.9", "N2_y0p9", "N2CO2_y0.9", "b5"), ("CO2-rich (5% Ar, 5% N2, 90% CO2)", "CO2rich_y0p9", "CO2rich_y0.9", "b5"),
         ("Ar, y = 0.2", "Ar_y0p2", "ArCO2_y0.2", "w12"), ("N2, y = 0.2", "N2_y0p2", "N2CO2_y0.2", "w12"))


def main():
    ideal = [r for r in read_csv(WP3_DATA / "s10.csv") if not r.get("error")]
    vd = {"b5": read_csv(OUT / "b5_s10_vdw.csv"), "w12": read_csv(W12 / "s10_vdw.csv")}
    import os
    mine = []
    if os.path.exists(OUT / "b5_s10_ideal.csv"):     # ideale ricalcolato qui (stesso codice) dove s10.csv di WP3 non ha le righe
        for r in read_csv(OUT / "b5_s10_ideal.csv"):
            r = dict(r)
            r["tag"] = {"ArCO2_y0.9": "Ar_y0p9", "N2CO2_y0.9": "N2_y0p9", "CO2rich_y0.9": "CO2rich_y0p9"}.get(r["gas"], r["gas"]) + "|"
            r["Tc_K"], r["CO_fz"] = r.get("Tc_naive_K"), r.get("CO_fz_P")
            mine.append(r)
    have = {r["tag"].split("|")[0] for r in ideal}
    ideal = ideal + [r for r in mine if r["tag"].split("|")[0] not in have]
    rows, allcases = [], []
    print("# WP17 blocco 5 - Tab. S10 con vdW (R0 = 4.5 um, frozen; kWh/kg CO2)\n")
    print("| gas | EOS | E (26.5 kHz, 1.2 atm) | min Iac fisso | min Iac ~ PA^2 con tetto (Mach al minimo) | n attivi / 60 | tetto violato (fisso; PA^2) | Mach>1 / phi>0.5 (attivi) |\n|---|---|---|---|---|---|---|---|")
    for gname, itag, vtag, src in GASES:
        for eos, rr, nkey in (("ideale", [r for r in ideal if r["tag"].startswith(itag + "|")], "CO_fz"), ("vdW V", [r for r in vd[src] if r["gas"] == vtag], "CO_fz_V"), ("vdW P", [r for r in vd[src] if r["gas"] == vtag], "CO_fz_P")):
            tcn = "Tc_K" if eos == "ideale" else "Tc_naive_K"
            cs, nrun = [], len(rr)
            for r in rr:
                if isinstance(r.get(tcn), float) and r[tcn] > 400 and finite_pos(r.get(nkey)) and finite_pos(r.get("W_J")):
                    c = dict(f=r["f_kHz"], PA=r["PA_atm"], Mach=r["max_Mach"], Tmax=r["Tmax_K"], phi=r.get("packing_max", NAN), W=r["W_J"], n=r[nkey], **energies(r["f_kHz"], r["PA_atm"], r["W_J"], r[nkey]))
                    cs.append(c)
                    allcases.append(dict(gas=gname, eos=eos, **c))
            ref = [c for c in cs if c["f"] == 26.5 and abs(c["PA"] - 1.2) < 1e-9]
            rec = dict(gas=gname, eos=eos, n_runs=nrun, n_active=len(cs), E_ref=ref[0]["E_fixed"] if ref else NAN)
            if cs:
                a, d = min(cs, key=lambda c: c["E_fixed"]), min(cs, key=lambda c: c["E_coh"])
                rec.update(min_fixed=a["E_fixed"], at_fixed=f"{a['f']:g} kHz, {a['PA']:g} atm", cap_violated_at_min_fixed=bool(a["capped_fixed"]), min_coh=d["E_coh"], at_coh=f"{d['f']:g} kHz, {d['PA']:g} atm",
                           Mach_at_min_coh=d["Mach"], phi_at_min_coh=d["phi"], n_cap_violated_fixed=sum(c["capped_fixed"] for c in cs), n_cap_violated_scaled=sum(c["capped_scaled"] for c in cs),
                           n_Mach_gt1=sum(c["Mach"] > 1 for c in cs), n_phi_gt05=sum(c["phi"] > 0.5 for c in cs if np.isfinite(c["phi"])))
                print(f"| {gname} | {eos} | {rec['E_ref']:.4g} | {a['E_fixed']:.3g} ({rec['at_fixed']}){' [tetto violato]' if a['capped_fixed'] else ''} | {d['E_coh']:.3g} ({rec['at_coh']}; Mach {d['Mach']:.2f}) | "
                      f"{len(cs)}/{nrun} | {rec['n_cap_violated_fixed']}; {rec['n_cap_violated_scaled']} | {rec['n_Mach_gt1']} / {rec['n_phi_gt05'] if eos != 'ideale' else '-'} |")
            else:
                print(f"| {gname} | {eos} | {rec['E_ref']:.4g} | nessun nucleo attivo | - | 0/{nrun} | - | - |")
            rows.append(rec)
    write_csv(OUT / "b5_table_s10_vdw.csv", rows)
    write_csv(OUT / "b5_s10_cases.csv", allcases)
    # rapporti per punto: vdW/ideale della resa e di W (stessa griglia)
    print("\n## Rapporti punto per punto vdW/ideale (60 punti per gas; solo punti con resa ideale > 1e-40 mol)\n\n| gas | n | W vdW/ideale mediana (10-90%) | resa frozen V/ideale mediana (10-90%) | resa P/ideale | Tmax V - ideale (K) mediana |\n|---|---|---|---|---|---|")
    for gname, itag, vtag, src in GASES:
        ir = {(r["f_kHz"], r["PA_atm"]): r for r in ideal if r["tag"].startswith(itag + "|")}
        rW, rV, rP, dT = [], [], [], []
        for r in vd[src]:
            if r["gas"] != vtag:
                continue
            i = ir.get((r["f_kHz"], r["PA_atm"]))
            if not i or not isinstance(i.get("CO_fz"), float) or not i["CO_fz"] > 1e-40:
                continue
            rW.append(r["W_J"] / i["W_J"])
            if isinstance(r.get("CO_fz_V"), float):
                rV.append(r["CO_fz_V"] / i["CO_fz"])
            if isinstance(r.get("CO_fz_P"), float):
                rP.append(r["CO_fz_P"] / i["CO_fz"])
            dT.append(r["Tmax_K"] - i["Tmax_K"])

        def q(x):
            return f"{np.median(x):.3g} ({np.percentile(x, 10):.2g}-{np.percentile(x, 90):.2g})" if len(x) else "-"
        print(f"| {gname} | {len(rW)} | {q(rW)} | {q(rV)} | {q(rP)} | {np.median(dT) if dT else float('nan'):.0f} |")


if __name__ == "__main__":
    main()
