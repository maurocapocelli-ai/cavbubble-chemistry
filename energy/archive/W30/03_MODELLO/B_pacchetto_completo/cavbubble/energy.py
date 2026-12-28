"""Metriche energetiche: energia per collasso, requisito acustico/idraulico per kg di prodotto, densita' di bolle implicita."""
import numpy as np

KWH = 3.6e6                    # J/kWh
M_CO2, M_H2 = 44.0095e-3, 2.016e-3           # kg/mol

# energia per collasso (J) da Merouani et al. (2015, Ultrason. Sonochem. 22, 51): 30 W calorimetrici in 0.3 L / numero di bolle collassanti al secondo
_F_KHZ = np.array([20.0, 200.0, 500.0, 800.0])
_EPS_J = np.array([13.755e-3, 19.157e-6, 2.681e-6, 1.565e-6])


def merouani_energy_per_collapse(f_kHz):
    """Energia per collasso (J) interpolata in coordinate logaritmiche tra i dati di Merouani et al. (2015)."""
    return float(np.exp(np.interp(np.log(f_kHz), np.log(_F_KHZ), np.log(_EPS_J))))


def energy_per_collapse(I_ac_W_mL, n_b_per_mL, f_kHz):
    """eps = I_ac / (n_b f)  (J), con potenza acustica per volume I_ac (W/mL), densita' di bolle n_b (mL^-1) e un collasso per ciclo."""
    return I_ac_W_mL / (n_b_per_mL * f_kHz * 1e3)


def acoustic_requirement(eps_J, n_mol, molar_mass=M_CO2):
    """kWh per kg di prodotto: eps / (n_prodotto M) con n_prodotto = moli per collasso (CO2 convertita in CO, o H2 con molar_mass=M_H2)."""
    return eps_J / (n_mol * molar_mass * KWH)


def hydraulic_requirement(delta_P_Pa, alpha0, R0_m, n_mol, molar_mass=M_CO2):
    """kWh per kg: prevalenza spesa per passaggio / (n_b n M), con n_b = alpha0 / V0 nuclei per m3."""
    n_b = alpha0 / (4 / 3 * np.pi * R0_m ** 3)
    return delta_P_Pa / (n_b * n_mol * molar_mass * KWH)


def implied_bubble_density(rate_mol_s, n_mol_per_collapse, f_kHz, volume_mL):
    """Densita' di bolle (mL^-1) richiesta da una produzione misurata (mol/s) per una resa per collasso data, un collasso per ciclo."""
    return rate_mol_s / n_mol_per_collapse / (f_kHz * 1e3) / volume_mL
