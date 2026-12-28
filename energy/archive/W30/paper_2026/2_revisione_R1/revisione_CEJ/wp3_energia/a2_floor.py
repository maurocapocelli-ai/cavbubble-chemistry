"""Compito 2: pavimento di costo  E_floor = W / (n_prodotto M)  [kWh/kg], con W = energia assorbita per ciclo dalla bolla (-oint P_inf dV) e n_prodotto = mol per ciclo (CO per CO2->CO, H2 per H2).
Corrisponde al costo se TUTTA la potenza fornita fosse assorbita dalle bolle (nb = nb,max = Iac/(W f)); NON dipende dalla densita' di bolle ne' da Iac.
Ingressi: data/floor_co2.csv (Ar-CO2 y=0.2), data/floor_yscan.csv (y = 0.05, 0.1, 0.3, 0.4), data/floor_h2.csv (Ar-H2O), prodotti da run_grid.py.
Uscite: data/floor_all.csv (tutti i casi con E_floor), data/floor_minima.csv (minimi globali), data/floor_by_frequency.csv, stampa le tabelle in markdown.
Criteri di validita': resa > 0, T_collapse > 400 K (bolla che collassa), W > 0. Si riportano anche i minimi con Mach <= 1 e con W periodico (W_ratio <= 1.5)."""
import numpy as np

from wp3_common import KWH, M_CO2, M_H2, OUT, finite_pos, read_csv, write_csv

CHAIN_MIN, CHAIN_LO, CHAIN_HI = 2.4, 3.6, 5.3        # kWh/kg CO2 (Tab. S11)
ELY_LO, ELY_HI, ELY_MIN = 47.0, 83.0, 39.4           # kWh/kg H2


def load():
    rows = []
    for name in ("floor_co2.csv", "floor_yscan.csv", "floor_h2.csv"):
        p = OUT / name
        if not p.exists():
            continue
        for r in read_csv(p):
            if r.get("error") or not isinstance(r.get("W_J"), float):
                continue
            h2 = r["gas"].startswith("ArH2O")
            prod, M = ("H2", M_H2) if h2 else ("CO2->CO", M_CO2)
            for mode, key in (("frozen", "fz"), ("rebound", "rb")):
                n = r.get(("H2_" if h2 else "CO_") + key)
                ok = finite_pos(n) and r["W_J"] > 0 and isinstance(r.get("Tc_K"), float) and r["Tc_K"] > 400
                rows.append(dict(product=prod, gas=r["gas"], y_CO2=r["y_CO2"], mode=mode, f_kHz=r["f_kHz"], PA_atm=r["PA_atm"], R0_um=r["R0_um"], W_J=r["W_J"], n_mol=n if ok else np.nan,
                                 E_floor=r["W_J"] / (n * M * KWH) if ok else np.nan, Mach=r["max_Mach"], mach_gt1=r["max_Mach"] > 1, W_ratio=r["W_ratio"], Tc_K=r.get("Tc_K"),
                                 Rmax_um=r["Rmax_um"], nb_cap_10Wml=10.0 / (r["W_J"] * r["f_kHz"] * 1e3)))
    return rows


def where(r):
    return (f"{r['f_kHz']:g} kHz, {r['PA_atm']:g} atm, R0 {r['R0_um']:g} um" + (f", y {r['y_CO2']:g}" if r["product"] != "H2" else "")
            + f" (Mach {r['Mach']:.2f}, Tc {r['Tc_K']:.0f} K)")


def best(rows):
    v = [r for r in rows if np.isfinite(r["E_floor"])]
    return min(v, key=lambda r: r["E_floor"]) if v else None


def main():
    rows = load()
    write_csv(OUT / "floor_all.csv", rows)
    mins = []
    groups = [("CO2->CO, Ar-CO2 y=0.2", lambda r: r["product"] != "H2" and abs(r["y_CO2"] - 0.2) < 1e-9),
              ("CO2->CO, y free (0.05-0.4)", lambda r: r["product"] != "H2"),
              ("H2, Ar-H2O (y=0)", lambda r: r["product"] == "H2")]
    crits = (("all", lambda r: True), ("Mach<=1", lambda r: not r["mach_gt1"]), ("periodic W (max/min<=1.5)", lambda r: r["W_ratio"] <= 1.5),
             ("Mach<=1 and periodic", lambda r: (not r["mach_gt1"]) and r["W_ratio"] <= 1.5))
    print("### Table 2a - global minima of E_floor (kWh/kg): f 20-1000 kHz, PA 1.2-3.2 atm, R0 1-10 um (H2: up to 25 um)\n")
    print("| product | treatment | criterion | E_floor min | position | valid cases | with Mach>1 |\n|---|---|---|---|---|---|---|")
    for lab, sel in groups:
        for mode in ("frozen", "rebound"):
            valid = [r for r in rows if sel(r) and r["mode"] == mode and np.isfinite(r["E_floor"])]
            for crit, c in crits:
                b = best([r for r in valid if c(r)])
                if b is None:
                    continue
                nm = sum(r["mach_gt1"] for r in valid)
                mins.append(dict(group=lab, mode=mode, criterion=crit, E_floor=b["E_floor"], f_kHz=b["f_kHz"], PA_atm=b["PA_atm"], R0_um=b["R0_um"], y_CO2=b["y_CO2"], Mach=b["Mach"],
                                 W_ratio=b["W_ratio"], Tc_K=b["Tc_K"], W_J=b["W_J"], n_mol=b["n_mol"], n_valid=len(valid), n_mach_gt1=nm))
                print(f"| {lab} | {mode} | {crit} | {b['E_floor']:.3g} | {where(b)} | {len(valid)} | {nm} |")
    write_csv(OUT / "floor_minima.csv", mins)
    byf = []
    print("\n### Table 2b - minimum per frequency (over PA, R0, and y where free): E_floor (PA atm, R0 um) [* = Mach>1]\n")
    fs = sorted({r["f_kHz"] for r in rows})
    print("| f kHz | CO2->CO y=0.2 frozen | CO2->CO y free frozen | CO2->CO y=0.2 rebound | H2 frozen | H2 rebound |\n|---|---|---|---|---|---|")
    for f in fs:
        line, rec = [f"{f:g}"], dict(f_kHz=f)
        for lab, sel, mode in (("co2_y0.2_frozen", groups[0][1], "frozen"), ("co2_yfree_frozen", groups[1][1], "frozen"), ("co2_y0.2_rebound", groups[0][1], "rebound"),
                               ("h2_frozen", groups[2][1], "frozen"), ("h2_rebound", groups[2][1], "rebound")):
            b = best([r for r in rows if sel(r) and r["mode"] == mode and r["f_kHz"] == f])
            if b is None:
                line.append("-")
                rec[lab] = np.nan
            else:
                ytxt = (", y " + format(b["y_CO2"], "g")) if lab.startswith("co2_yfree") else ""
                line.append(f"{b['E_floor']:.3g} ({b['PA_atm']:g}, {b['R0_um']:g}{ytxt}){'*' if b['mach_gt1'] else ''}")
                rec[lab] = b["E_floor"]
                rec[lab + "_PA"] = b["PA_atm"]
                rec[lab + "_R0"] = b["R0_um"]
                rec[lab + "_Mach"] = b["Mach"]
        byf.append(rec)
        print("| " + " | ".join(line) + " |")
    write_csv(OUT / "floor_by_frequency.csv", byf)
    print("\n### Table 2c - minimum per amplitude (over f, R0) - frozen\n")
    print("| PA atm | CO2->CO y=0.2 | H2 |\n|---|---|---|")
    for pa in sorted({r["PA_atm"] for r in rows}):
        l = [f"{pa:g}"]
        for sel in (groups[0][1], groups[2][1]):
            b = best([r for r in rows if sel(r) and r["mode"] == "frozen" and r["PA_atm"] == pa])
            l.append("-" if b is None else f"{b['E_floor']:.3g} ({b['f_kHz']:g} kHz, R0 {b['R0_um']:g}){'*' if b['mach_gt1'] else ''}")
        print("| " + " | ".join(l) + " |")
    print("\n### Table 2d - cases within a factor 2 of the global minimum (frozen) and how many have Mach > 1\n")
    for lab, sel in groups:
        sub = [r for r in rows if sel(r) and r["mode"] == "frozen" and np.isfinite(r["E_floor"])]
        if not sub:
            continue
        m = min(r["E_floor"] for r in sub)
        near = [r for r in sub if r["E_floor"] <= 2 * m]
        print(f"- {lab}: minimum {m:.3g}; cases <= {2 * m:.3g}: {len(near)}, with Mach>1: {sum(r['mach_gt1'] for r in near)}; frequencies: {sorted({r['f_kHz'] for r in near})}; PA: {sorted({r['PA_atm'] for r in near})}")
    print("\n### Table 2e - ten best cases per product (frozen)\n")
    for lab, sel in groups[1:]:
        sub = sorted([r for r in rows if sel(r) and r["mode"] == "frozen" and np.isfinite(r["E_floor"])], key=lambda r: r["E_floor"])[:10]
        print(f"**{lab}**\n")
        for r in sub:
            print(f"- {r['E_floor']:.3g}: {where(r)}; W {r['W_J']:.3g} J; W max/min {r['W_ratio']:.2f}")
    print("\n### Ratios to the references (frozen, all cases)\n")
    for m in mins:
        if m["criterion"] == "all" and m["mode"] == "frozen":
            if m["group"].startswith("H2"):
                print(f"- {m['group']}: {m['E_floor']:.3g} = {m['E_floor'] / ELY_HI:.1f}-{m['E_floor'] / ELY_LO:.1f} x electrolysis (47-83), {m['E_floor'] / ELY_MIN:.1f} x minimum 39.4")
            else:
                print(f"- {m['group']}: {m['E_floor']:.3g} = {m['E_floor'] / CHAIN_HI:.1f}-{m['E_floor'] / CHAIN_LO:.1f} x practical chain (3.6-5.3), {m['E_floor'] / CHAIN_MIN:.1f} x minimum 2.4")


if __name__ == "__main__":
    main()
