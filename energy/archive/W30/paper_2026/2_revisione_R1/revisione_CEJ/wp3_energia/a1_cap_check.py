"""Compito 1: verifica del tetto di potenza n_b*W*f <= Iac per i casi dello scenario (10 W/mL, 3500 mL^-1) e per la griglia di Fig. 10 / Tab. S10.
Ingressi: data/scenario.csv (run_grid.py scenario), data/s10.csv (run_grid.py s10), OLD/pop_map.csv (dati storici, R0 = 3-10 um; con W_J).
Uscite: data/cap_check_scenario.csv, data/cap_check_fig10_cases.csv (tutti i casi con eta > 1), data/cap_check_summary.csv, stampa le tabelle in markdown."""
import numpy as np

from wp3_common import KWH, M_CO2, M_H2, OLD, OUT, eps_merouani, finite_pos, load_popmap, read_csv, write_csv

IAC, NB = 10.0, 3500.0            # scenario: W/mL, mL^-1


def E_kwh(eps_J, n, M):
    return eps_J / (n * M * KWH) if finite_pos(n) else np.inf


def eta(nb, W, f_kHz, iac):        # frazione della potenza fornita assorbita dalle bolle
    return nb * W * f_kHz * 1e3 / iac


def md_table(header, rows):
    s = "| " + " | ".join(header) + " |\n|" + "---|" * len(header) + "\n"
    for r in rows:
        s += "| " + " | ".join(r) + " |\n"
    return s


def main():
    # ---------------- (1) casi dello scenario con le loro condizioni originali
    sc = read_csv(OUT / "scenario.csv")
    out = []
    labels = {
        (26.5, 4.5, 300.0, 1.2): "Reference 26.5 kHz, 1.2 atm, R0 4.5 um, Ar-CO2 y=0.2 (323 kWh/kg, Tab. 13/Sez. 3.5)",
    }
    for r in sc:
        gas, f, R0, T, PA = r["gas"], r["f_kHz"], r["R0_um"], r["T_liquid"], r["PA_atm"]
        co2 = gas.startswith("ArCO2")
        n_fz, n_rb = (r["CO_fz"], r["CO_rb"]) if co2 else (r["H2_fz"], r["H2_rb"])
        M = M_CO2 if co2 else M_H2
        W = r["W_J"]
        eps_s = IAC / (NB * f * 1e3)
        out.append(dict(gas=gas, f_kHz=f, PA_atm=round(PA, 3), R0_um=R0, T_K=T, W_J=W, Mach=r["max_Mach"], W_ratio_cycles=r["W_ratio"], n_fz=n_fz, n_rb=n_rb,
                        eps_scen_J=eps_s, nb_cap_per_mL=IAC / (W * f * 1e3), eta_scen=eta(NB, W, f, IAC), W_over_eps_scen=W / eps_s,
                        E_scen_fz=E_kwh(eps_s, n_fz, M), E_scen_rb=E_kwh(eps_s, n_rb, M), E_floor_fz=E_kwh(W, n_fz, M), E_floor_rb=E_kwh(W, n_rb, M),
                        eps_Merouani_J=eps_merouani(f), W_over_eps_Merouani=W / eps_merouani(f)))
    write_csv(OUT / "cap_check_scenario.csv", out)
    print("### Tabella 1 - tetto sui casi dello scenario (Iac = 10 W/mL, nb = 3500 mL^-1)\n")
    hdr = ["gas", "f kHz", "PA atm", "R0 um", "T K", "W J", "nb,max mL-1", "eta(3500)", "violato", "E_scen fz/rb", "E_floor fz/rb", "Mach", "W max/min"]
    rows = [[o["gas"], f"{o['f_kHz']:g}", f"{o['PA_atm']:.3g}", f"{o['R0_um']:g}", f"{o['T_K']:g}", f"{o['W_J']:.3g}", f"{o['nb_cap_per_mL']:.3g}", f"{o['eta_scen']:.2f}",
             "SI" if o["eta_scen"] > 1 else "no", f"{o['E_scen_fz']:.4g} / {o['E_scen_rb']:.4g}", f"{o['E_floor_fz']:.4g} / {o['E_floor_rb']:.4g}", f"{o['Mach']:.2f}",
             f"{o['W_ratio_cycles']:.2f}"] for o in out]
    print(md_table(hdr, rows))

    # ---------------- (2) griglia di Fig. 10 (pop_map: R0 = 3-10 um) a Iac fisso e Iac ~ PA^2
    pm = load_popmap()
    pm = [r for r in pm if r["tag"] == "M_Ar_y0.2"]
    cases, summ = [], []
    n_act = n_v_fixed = n_v_sc = 0
    for r in pm:
        if not (r["Tmax_K"] >= 3000 and finite_pos(r["CO_fz"])):
            continue
        n_act += 1
        f, PA, R0, W = r["f_kHz"], r["PA_atm"], r["R0_um"], r["W_J"]
        e_fixed = eta(NB, W, f, IAC)
        e_sc = eta(NB, W, f, IAC * (PA / 1.2) ** 2)
        Es = E_kwh(IAC / (NB * f * 1e3), r["CO_fz"], M_CO2)
        Ef = E_kwh(W, r["CO_fz"], M_CO2)
        n_v_fixed += e_fixed > 1
        n_v_sc += e_sc > 1
        if e_fixed > 1 or e_sc > 1:
            cases.append(dict(f_kHz=f, PA_atm=PA, R0_um=R0, W_J=W, Mach=r["max_Mach"], eta_fixed10=e_fixed, eta_scaled=e_sc, nb_cap_fixed=IAC / (W * f * 1e3),
                              E_scen_fixed=Es, E_floor=Ef, E_scen_scaled=Es * (PA / 1.2) ** 2))
    cases.sort(key=lambda c: -c["eta_fixed10"])
    write_csv(OUT / "cap_check_fig10_cases.csv", cases)
    print(f"\n### Tabella 2 - Fig. 10a (Ar-CO2 y=0.2, R0 = 3,4,5,6,8,10 um; dati storici pop_map.csv)\n")
    print(f"Casi attivati (Tmax >= 3000 K, CO > 0): {n_act}; tetto violato a Iac = 10 W/mL fisso: {n_v_fixed} ({100 * n_v_fixed / n_act:.0f}%); "
          f"violato con Iac = 10 (PA/1.2)^2 W/mL: {n_v_sc}.\n")
    # per cella (f, PA): mediana di eta e numero violazioni
    cells = {}
    for r in pm:
        if r["Tmax_K"] >= 3000 and finite_pos(r["CO_fz"]):
            cells.setdefault((r["PA_atm"], r["f_kHz"]), []).append(eta(NB, r["W_J"], r["f_kHz"], IAC))
    pas = sorted({k[0] for k in cells}); fs = sorted({k[1] for k in cells})
    rows = []
    for pa in pas:
        rows.append([f"{pa:g}"] + [(f"{np.median(cells[(pa, f)]):.2f} ({sum(x > 1 for x in cells[(pa, f)])}/{len(cells[(pa, f)])})" if (pa, f) in cells else "-") for f in fs])
    print("eta mediana = 3500 W f / 10 W/mL (violazioni/nuclei attivi), righe PA (atm), colonne f (kHz)\n")
    print(md_table(["PA \ f"] + [f"{f:g}" for f in fs], rows))

    # ---------------- (3) Tab. S10: R0 = 4.5 um, 5 gas (s10.csv)
    s10 = read_csv(OUT / "s10.csv")
    rows = []
    sm = []
    for g in ("Ar_y0p2", "N2_y0p2", "Ar_y0p9", "N2_y0p9", "CO2rich_y0p9"):
        sub = [r for r in s10 if r["tag"].startswith(g + "|") and r["Tc_K"] > 400 and finite_pos(r["CO_fz"])]
        nv_f = sum(eta(NB, r["W_J"], r["f_kHz"], IAC) > 1 for r in sub)
        nv_s = sum(eta(NB, r["W_J"], r["f_kHz"], IAC * (r["PA_atm"] / 1.2) ** 2) > 1 for r in sub)
        sm.append(dict(gas=g, n_active=len(sub), n_violated_fixed=nv_f, n_violated_scaled=nv_s))
        rows.append([g, str(len(sub)), str(nv_f), str(nv_s)])
    write_csv(OUT / "cap_check_summary.csv", sm)
    print("\n### Tabella 3 - griglia di Tab. S10 (R0 = 4.5 um, T = 300 K): casi attivi e casi con tetto violato\n")
    print(md_table(["gas", "casi attivi (Tc>400 K)", "violati a 10 W/mL fisso", "violati con 10 (PA/1.2)^2"], rows))

    # ---------------- (4) tetto con la densita' di Merouani et al.: n_b,M = (30 W/0.3 L)/(eps_M f) -> eta = W/eps_M
    mx = max((r["W_J"] / eps_merouani(r["f_kHz"]), r["f_kHz"], r["PA_atm"], r["R0_um"]) for r in pm if finite_pos(r["W_J"]))
    print(f"\n### Densita' di Merouani et al.: eta = W/eps_M; massimo sulla griglia di Fig. 10a: {mx[0]:.3g} a f={mx[1]:g} kHz, PA={mx[2]:g} atm, R0={mx[3]:g} um "
          f"(<1: il tetto non e' mai violato con la densita' di [55]; essa corrisponde a 0.1 W/mL calorimetrici).")


if __name__ == "__main__":
    main()
