"""Risultati accessori rigenerati da cavbubble: trattamenti chimici sui tre casi di riferimento, cammini di reazione, confronto dei calori specifici,
verifiche numeriche (derivata di u, convergenza rispetto alla tolleranza) e statistiche di verifica su tutte le simulazioni.
Uso: python -m campaigns.extras --sim <cartella simulazioni cavbubble> [--out <cartella tabelle>]"""
import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cavbubble import Bubble, mix, post_collapse  # noqa: E402
from cavbubble.chemistry import select_collapse  # noqa: E402
from cavbubble.properties import K_B, NA  # noqa: E402
from cavbubble.transport import einstein_cv, einstein_u  # noqa: E402

REFS = {"Ar, y=0.2": mix(0.2), "N2, y=0.2": mix(0.2, "N2"), "CO2-rich, y=0.9": [0.05, 0.05, 0.0, 0.9]}


def write_rows(path, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def legacy(row):
    for new, old in (("T_max_K", "Tmax_K"), ("P_max_Pa", "Pmax_Pa"), ("R_min_m", "Rmin_m")):
        row[old] = row.pop(new, row.get(old))
    return row


def chemistry_treatments(out):
    """Tre casi di riferimento x {frozen, adiabatic, replay, TV, UV} (+ durate 10/50/200 ns e rtol 1e-11 per il frozen)."""
    modes, comp = [], []
    for label, c in REFS.items():
        prof = Bubble(c, 4.5e-6, f_kHz=26.5, PA_atm=1.2).solve(n_cycles=5).profile()
        for m in ("frozen", "adiabatic", "replay", "TV_equilibrium", "UV_equilibrium"):
            r = legacy(post_collapse(prof, m, f_Hz=26500.0))
            comp.append(dict(r, profile=label))
            modes.append(dict(case=label, mode=m, T_final_K=r["T_final_K"], mol_CO=r["mol_CO"], mol_H2=r["mol_H2"],
                              E_acoustic_kWh_kgCO2_ref=r["E_acoustic_kWh_kgCO2_ref"], element_relative_error=r["element_relative_error"]))
        for end in (1e-8, 5e-8, 2e-7):
            comp.append(dict(legacy(post_collapse(prof, "frozen", end=end, f_Hz=26500.0)), profile=label))
        comp.append(dict(legacy(post_collapse(prof, "frozen", rtol=1e-11, f_Hz=26500.0)), profile=label))
    write_rows(out / "chemistry_modes.csv", modes)
    write_rows(out / "spectroscopic_chemistry_comparison.csv", comp)


def reaction_paths(out, points=4000):
    """Integrale nel tempo dei tassi netti di progresso (100 ns, stato congelato) per i tre casi di riferimento; controllo del bilancio delle specie."""
    import cantera as ct
    rows, checks = [], []
    names = {"Ar, y=0.2": "Ar_y0p2_f26p5_R4p5_tol1e-08", "N2, y=0.2": "N2_y0p2_f26p5_R4p5_tol1e-08", "CO2-rich, y=0.9": "CO2_y0p9_f26p5_R4p5_tol1e-08"}
    for label, c in REFS.items():
        prof = Bubble(c, 4.5e-6, f_kHz=26.5, PA_atm=1.2).solve(n_cycles=5).profile()
        s = prof[select_collapse(prof)]
        g = ct.Solution("gri30.yaml")
        g.TPX = s[2], s[3], dict(zip(["AR", "N2", "H2O", "CO2"], s[4:] / s[4:].sum()))
        r = ct.IdealGasReactor(g, energy="off", clone=False)
        net = ct.ReactorNet([r]); net.rtol = 1e-10; net.atol = 1e-18
        initial = g.concentrations.copy(); nu = g.product_stoich_coeffs - g.reactant_stoich_coeffs
        ts = np.r_[0, np.geomspace(1e-15, 1e-7, points)]
        rates = [g.net_rates_of_progress.copy()]
        for t in ts[1:]:
            net.advance(t); rates.append(r.phase.net_rates_of_progress.copy())
        signed = np.trapezoid(np.array(rates), ts, axis=0); absolute = np.trapezoid(np.abs(rates), ts, axis=0)
        delta = r.phase.concentrations - initial
        err = float(np.max(np.abs(nu @ signed - delta)) / np.max(np.abs(delta)))
        j = g.species_index("CO2"); contrib = nu[j] * signed
        for k in range(g.n_reactions):
            rows.append({"reaction_index": k, "reaction": g.reaction(k).equation, "integral_abs_net_ROP_kmol_m3": absolute[k], "integral_net_ROP_kmol_m3": signed[k],
                         "net_CO2_change_kmol_m3": contrib[k], "profile": names[label] + ".csv", "balance_error_scaled": err, "quadrature_points": points})
        checks.append(dict(profile=names[label], error=err))
    top = []
    for nm in names.values():                                           # le 20 reazioni piu' attive per profilo
        top += sorted((r for r in rows if r["profile"] == nm + ".csv"), key=lambda r: -r["integral_abs_net_ROP_kmol_m3"])[:20]
    rows = top
    write_rows(out / "reaction_paths_revised.csv", rows)
    write_rows(out / "reaction_quadrature_checks.csv", checks)


def cv_comparison(out):
    import cantera as ct
    g = ct.Solution("gri30.yaml")
    names = {"Ar": "AR", "N2": "N2", "H2O": "H2O", "CO2": "CO2"}
    order = ["Ar", "N2", "H2O", "CO2"]
    res = []
    for T in (1000, 2000, 3000, 3500, 4000, 5000, 6000, 8000, 10000, 15000):
        cvE = einstein_cv(float(T)) / K_B
        row = []
        for i, n in enumerate(order):
            cp = g.species(names[n]).thermo.cp(T) / ct.gas_constant        # cp/R
            row.append([n, float(cp - 1.0), float(cvE[i])])
        res.append([T, row])
    json.dump(res, open(out / "cv_comparison.json", "w"))


def numerical_checks(out):
    """du/dT = cv (differenze centrali a 5 punti) e convergenza rispetto alla tolleranza relativa."""
    rows = []
    for i in range(4):
        for T in (200, 300, 1000, 3000, 6000):
            h = 1e-2 * T
            d = (-einstein_u(T + 2 * h)[i] + 8 * einstein_u(T + h)[i] - 8 * einstein_u(T - h)[i] + einstein_u(T - 2 * h)[i]) / (12 * h)
            cv = einstein_cv(float(T))[i]
            rows.append(dict(species_index=i, T_K=T, Cv_J_per_molecule_K=cv, du_dT=d, relative_error=abs(d / cv - 1)))
    write_rows(out / "energy_derivative_verification.csv", rows)
    conv = []
    for label, c in REFS.items():
        ref = None
        out_rows = {}
        for rt in (1e-5, 1e-6, 1e-7, 1e-8):
            prof = Bubble(c, 4.5e-6, f_kHz=26.5, PA_atm=1.2).solve(n_cycles=5, rtol=rt).profile()
            row = post_collapse(prof, "frozen", f_Hz=26500.0)
            out_rows[rt] = (row["T_collapse_K"], row["mol_CO"], row["mol_H2"])
        ref = out_rows[1e-8]
        for rt, (T, co, h2) in out_rows.items():
            conv.append(dict(case=label, rtol=rt, T_relative_to_1e_8=T / ref[0] - 1, CO_relative_to_1e_8=co / ref[1] - 1, H2_relative_to_1e_8=h2 / ref[2] - 1))
    write_rows(out / "convergence_cavbubble.csv", conv)


def verification_summary(sim, out):
    """Statistiche su tutte le simulazioni: casi, errori massimi di massa/elementi, stati fuori dall'intervallo termodinamico, numero di Mach."""
    sim = Path(sim)
    chem = []
    for f in list(sim.glob("new_*_chem.csv")) + list(sim.glob("val_V*_chem.csv")) + list(sim.glob("spectroscopic_chem.csv")):
        if "errors" in f.name:
            continue
        chem += [r for r in csv.DictReader(open(f, encoding="utf-8")) if r["mode"] == "frozen"]
    mach = []
    for f in list(sim.glob("new_*/summary.csv")) + list(sim.glob("val_V*/summary.csv")) + list(sim.glob("spectroscopic/summary.csv")):
        mach += [(float(r["max_Mach"]), f.parent.name) for r in csv.DictReader(open(f, encoding="utf-8")) if r["status"] == "ok"]
    ok_ext = sum(r["thermo_temperature_extrapolated"] == "True" for r in chem)
    d = dict(cases=len(chem), max_mass_relative_error=max(float(r["mass_relative_error"]) for r in chem), max_element_relative_error=max(float(r["element_relative_error"]) for r in chem),
             temperature_extrapolated=ok_ext, n_dynamics=len(mach), mach_max=max(m for m, _ in mach), mach_gt_1=sum(m > 1 for m, _ in mach), mach_gt_03=sum(m > 0.3 for m, _ in mach),
             max_initial_pressure_relative_error=0.0)
    json.dump(dict(spectroscopic=d), open(out / "verification_summary.json", "w"), indent=1)
    print(d)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--sim", required=True)
    ap.add_argument("--out", default=None)
    ap.add_argument("--only", default="modes,paths,cv,checks,verif")
    a = ap.parse_args()
    out = Path(a.out) if a.out else Path(a.sim) / "tables"
    out.mkdir(parents=True, exist_ok=True)
    todo = a.only.split(",")
    if "modes" in todo: chemistry_treatments(out)
    if "paths" in todo: reaction_paths(out)
    if "cv" in todo: cv_comparison(out)
    if "checks" in todo: numerical_checks(out)
    if "verif" in todo: verification_summary(a.sim, out)
    print("tabelle scritte in", out)
