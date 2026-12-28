"""WP12: Tab. S10 con vdW (R0 = 4.5 um; Ar y = 0.2 e N2 y = 0.2). Stessa definizione di a3_fig10_coherent.py (Tc > 400 K, resa frozen > 0): E al riferimento (26.5 kHz, 1.2 atm), minimo a Iac fisso 10 W/mL,
minimo con Iac ~ PA^2 e tetto (coerente). Ideale da wp3_energia/data/s10.csv. Uscite: data/table_s10_vdw.csv, data/analysis_s10_out.md."""
import numpy as np

from analyze_fig10 import energies
from wp12_common import OUT, WP3_DATA, finite_pos, read_csv, write_csv

rows = []
print("# Tab. S10 con vdW (R0 = 4.5 um, frozen; kWh/kg CO2)\n")
print("| gas | EOS | E(26.5 kHz, 1.2 atm) | min Iac fisso | min Iac ~ PA^2 con tetto (Mach al minimo) | tetto violato a Iac fisso al minimo fisso |\n|---|---|---|---|---|---|")
ideal = [r for r in read_csv(WP3_DATA / "s10.csv") if not r.get("error")]
vd = read_csv(OUT / "s10_vdw.csv")
for gname, itag, vtag in (("Ar, y = 0.2", "Ar_y0p2", "ArCO2_y0.2"), ("N2, y = 0.2", "N2_y0p2", "N2CO2_y0.2")):
    for eos, src, nkey in (("ideale", [r for r in ideal if r["tag"].startswith(itag + "|")], "CO_fz"), ("vdW V", [r for r in vd if r["gas"] == vtag], "CO_fz_V"), ("vdW P", [r for r in vd if r["gas"] == vtag], "CO_fz_P")):
        tcn = "Tc_K" if eos == "ideale" else "Tc_naive_K"
        cs = []
        for r in src:
            if isinstance(r.get(tcn), float) and r[tcn] > 400 and finite_pos(r.get(nkey)) and finite_pos(r.get("W_J")):
                cs.append(dict(f=r["f_kHz"], PA=r["PA_atm"], Mach=r["max_Mach"], **energies(r["f_kHz"], r["PA_atm"], r["W_J"], r[nkey])))
        ref = [c for c in cs if c["f"] == 26.5 and abs(c["PA"] - 1.2) < 1e-9]
        a, d = min(cs, key=lambda c: c["E_fixed"]), min(cs, key=lambda c: c["E_coh"])
        rec = dict(gas=gname, eos=eos, E_ref=ref[0]["E_fixed"] if ref else np.nan, min_fixed=a["E_fixed"], at_fixed=f"{a['f']:g} kHz, {a['PA']:g} atm", cap_violated_at_min_fixed=bool(a["capped_fixed"]),
                   min_coh=d["E_coh"], at_coh=f"{d['f']:g} kHz, {d['PA']:g} atm", Mach_at_min_coh=d["Mach"], n_active=len(cs),
                   n_cap_violated_fixed=sum(c["capped_fixed"] for c in cs), n_cap_violated_scaled=sum(c["capped_scaled"] for c in cs))
        rows.append(rec)
        print(f"| {gname} | {eos} | {rec['E_ref']:.4g} | {a['E_fixed']:.3g} ({rec['at_fixed']}){' [tetto violato]' if a['capped_fixed'] else ''} | {d['E_coh']:.3g} ({rec['at_coh']}; Mach {d['Mach']:.2f}) | "
              f"{rec['n_cap_violated_fixed']}/{len(cs)} fisso; {rec['n_cap_violated_scaled']}/{len(cs)} con PA^2 |")
write_csv(OUT / "table_s10_vdw.csv", rows)
