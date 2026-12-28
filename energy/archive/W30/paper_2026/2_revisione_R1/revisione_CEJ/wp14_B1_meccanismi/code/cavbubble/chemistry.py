"""Chimica post-collasso con GRI-Mech 3.0 (Cantera) a partire dallo stato della bolla al collasso.

Trattamenti (tutti a gas ideale, rese in moli per bolla e per collasso):
  'frozen'          : T e V del minimo di raggio mantenuti per `end` = 100 ns (limite alto delle specie persistenti);
  'replay'          : T(t) e V(t) dell'espansione successiva imposti per 100 ns (limite basso, sistema chiuso, senza retroazione sulla bolla);
  'adiabatic'       : reattore a volume fisso adiabatico;
  'TV_equilibrium', 'UV_equilibrium' : equilibri di riferimento.
Il collasso e' scelto dal minimo di raggio (acustica) oppure dalla massima temperatura (idrodinamica, piu' collassi per passaggio).
Il CO gia' presente in una bolla senza carbonio non e' mai accreditato come produzione."""
import numpy as np

from .properties import NA

SPECIES = ("AR", "N2", "H2O", "CO2", "H2")        # il profilo ha 4 o 5 colonne di specie (la quinta e' H2)
PRODUCTS = ("H", "OH", "H2", "CO", "CO2", "H2O", "O2", "NO", "CH4", "C2H4", "C2H6", "C2H2", "CH3OH", "CH2O", "CH3", "HCO")
N_RESAMPLE = 1500          # punti della traiettoria imposta nel 'replay' (evita riavvii eccessivi dell'integratore con traiettorie molto fitte)


def select_collapse(profile, end=1e-7, how="min_radius"):
    """Indice del collasso da usare. how = 'min_radius' (minimo globale di R con almeno `end` di traiettoria successiva) o 'max_temperature'."""
    a = np.asarray(profile)
    if how == "max_temperature":
        return int(np.argmax(a[:, 2]))
    ok = a[:, 0] <= a[-1, 0] - end
    if not ok.any():
        raise ValueError("traiettoria troppo corta")
    R = np.where(ok, a[:, 1], np.inf)
    return int(np.argmin(R))


def _prescribed_tv_class():
    import cantera as ct

    class PrescribedTV(ct.ExtensibleIdealGasReactor):
        def after_eval(self, t, lhs, rhs):
            j = int(np.clip(np.searchsorted(self.ts, t, side="right") - 1, 0, len(self.ts) - 2))
            dt = self.ts[j + 1] - self.ts[j]
            k = self.component_index("temperature"); lhs[k] = 1; rhs[k] = (self.temps[j + 1] - self.temps[j]) / dt
            k = self.component_index("volume"); lhs[k] = 1; rhs[k] = (self.volumes[j + 1] - self.volumes[j]) / dt
    return PrescribedTV


def post_collapse(profile, mode="frozen", end=1e-7, rtol=1e-9, how="min_radius", index=None, f_Hz=26500.0, mech="gri30", density_from="P"):
    """Chimica dopo il collasso. profile: array (n, 8) [t, R, T, P, N_Ar, N_N2, N_H2O, N_CO2] (molecole), vedi Result.profile().
    Restituisce un dizionario con T_collapse, mol_<specie> (moli per bolla), CO2 consumata, kg di CO2 convertita in CO, ecc.
    mech: 'gri30' (default, termodinamica NASA fino a 3000-5000 K secondo la specie) oppure 'gri30_highT' (stesse 325 reazioni, NASA TM-4513 a 6000 K).
    density_from (WP1, importante solo con eos non ideale nella dinamica; con eos ideale i due sono identici):
      'P' : lo stato iniziale della chimica e' (T, P) del profilo e la densita' e' quella del gas IDEALE a quella P (con vdW e' >= densita' reale: limite alto per le velocita');
      'V' : lo stato iniziale e' (T, V del minimo di raggio): densita' molare = N/V reale (la pressione ideale di Cantera e' allora minore di quella del profilo)."""
    import cantera as ct
    a = np.asarray(profile, float)
    i = select_collapse(a, end, how) if index is None else int(index)
    state = a[i]
    n0 = state[4:] / NA
    n0tot = n0.sum()
    gas = ct.Solution(mech if str(mech).endswith(".yaml") else mech + ".yaml")   # WP14: accetta anche un percorso completo .yaml
    gas.TPX = state[2], state[3], dict(zip(SPECIES[:len(n0)], n0 / n0tot))
    if density_from == "V":
        Vb = 4.0 / 3.0 * np.pi * state[1] ** 3
        gas.TDX = state[2], n0tot * gas.mean_molecular_weight / 1000.0 / Vb, dict(zip(SPECIES[:len(n0)], n0 / n0tot))
    elif density_from != "P":
        raise ValueError("density_from deve essere 'P' o 'V'")
    initial = gas.X.copy()
    scale = n0tot / (gas.density_mole * 1000)          # volume di riferimento di 1 m3 -> moli per bolla
    row = {"mech": mech, "density_from": density_from, "P_profile_Pa": float(state[3]), "mode": mode, "end_s": end, "rtol": rtol, "T_initial_K": float(gas.T), "P_initial_Pa": float(gas.P), "y_CO2_initial": float(a[0, 7] / a[0, 4:].sum()),
           "R0_um": float(a[0, 1] * 1e6), "Nmol_initial": float(n0tot), "frequency_Hz": float(f_Hz),
           "thermo_temperature_extrapolated": bool(state[2] > gas.max_temp or state[2] < gas.min_temp),
           "T_collapse_K": float(state[2]), "P_collapse_Pa": float(state[3]), "R_min_m": float(state[1]), "t_collapse_s": float(state[0]),
           "T_max_K": float(a[:, 2].max()), "P_max_Pa": float(a[:, 3].max()), "N_molecules": float(state[4:].sum())}
    if mode in ("TV_equilibrium", "UV_equilibrium"):
        m0 = gas.density
        gas.equilibrate(mode[:2], solver="auto", rtol=1e-10, max_steps=2000)
        mass, final = m0, gas
    else:
        if mode == "replay":
            if a[-1, 0] < state[0] + end:
                raise ValueError("traiettoria successiva al collasso insufficiente")
            r = _prescribed_tv_class()(gas, energy="on", clone=False, volume=1)
            m = (a[:, 0] >= state[0]) & (a[:, 0] <= state[0] + end)
            ts, temps, vols = a[m, 0] - state[0], a[m, 2], (a[m, 1] / state[1]) ** 3
            if len(ts) > N_RESAMPLE:
                tg = np.linspace(0.0, ts[-1], N_RESAMPLE); temps = np.interp(tg, ts, temps); vols = np.interp(tg, ts, vols); ts = tg
            r.ts = np.append(ts, end)
            r.temps = np.append(temps, np.interp(state[0] + end, a[:, 0], a[:, 2]))
            r.volumes = np.append(vols, (np.interp(state[0] + end, a[:, 0], a[:, 1]) / state[1]) ** 3)
        else:
            r = ct.IdealGasReactor(gas, energy="on" if mode == "adiabatic" else "off", clone=False, volume=1)
        net = ct.ReactorNet([r]); net.rtol = rtol; net.atol = 1e-18
        try:
            net.max_steps = 2000000
        except Exception:  # noqa: BLE001
            pass
        if mode == "replay":
            net.max_time_step = end / 500
        net.advance(end)
        mass, final = r.mass, r.phase
        if mode == "replay":
            err = max(abs(r.T / r.temps[-1] - 1), abs(r.volume / r.volumes[-1] - 1))
            row["replay_T_relative_error"], row["replay_V_relative_error"] = float(abs(r.T / r.temps[-1] - 1)), float(abs(r.volume / r.volumes[-1] - 1))
            if err > 1e-4:
                raise ValueError("inseguimento della traiettoria imposta fallito")
    mol = mass * final.Y / final.molecular_weights * 1000 * scale
    atoms = np.array([[final.n_atoms(s, e) for s in range(final.n_species)] for e in range(final.n_elements)])
    n_init = n0tot * initial
    a0, a1 = atoms @ n_init, atoms @ mol
    present = a0 > n0tot * 1e-12
    err_el = float(np.max(np.abs((a1[present] - a0[present]) / a0[present])))
    m0, m1 = float(np.dot(n_init, final.molecular_weights)), float(np.dot(mol, final.molecular_weights))
    if err_el > 1e-6 or abs(m1 / m0 - 1) > 1e-6:
        raise ValueError("bilancio degli elementi o della massa non rispettato")
    row.update({"time_reached_s": float(net.time) if mode not in ("TV_equilibrium", "UV_equilibrium") else 0.0, "T_final_K": float(final.T), "P_final_Pa": float(final.P),
                "final_temperature_extrapolated": bool(final.T > final.max_temp or final.T < final.min_temp), "Nmol_final": float(mol.sum()),
                "mole_ratio_final_initial": float(mol.sum() / n0tot), "element_relative_error": err_el, "mass_relative_error": float(abs(m1 / m0 - 1)),
                "old_mole_count_bias_factor": float(n0tot / mol.sum())})
    for sp in PRODUCTS:
        if sp not in final.species_names:                                       # WP14 (come WP5): specie assente nel meccanismo
            row["X_" + sp] = row["mol_" + sp] = row["init_" + sp] = float("nan")
            continue
        row["X_" + sp] = float(final.X[final.species_index(sp)])
        row["mol_" + sp] = float(mol[final.species_index(sp)])
        row["init_" + sp] = float(n_init[final.species_index(sp)])          # moli presenti nello stato iniziale del collasso
    j = final.species_index("CO2")
    row["mol_CO2_consumed"] = float(n_init[j] - mol[j])
    row["CO2_conversion_fraction"] = float(row["mol_CO2_consumed"] / n_init[j]) if n_init[j] > 0 else 0.0
    # il CO presente in una bolla senza carbonio non e' produzione
    kg = (row["mol_CO"] if n0[3] > 0 else 0.0) * 0.0440095
    row["kg_CO2_as_CO"] = row["kg_CO2_equivalent_as_CO"] = kg
    row["E_acoustic_kWh_kgCO2_ref"] = 10.0 / (3500.0 * f_Hz * kg * 3.6e6) if kg > 0 else float("inf")      # scenario 10 W/mL, 3500 mL^-1
    return row
