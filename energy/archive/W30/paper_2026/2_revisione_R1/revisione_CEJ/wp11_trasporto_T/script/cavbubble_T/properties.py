"""Costanti, dati molecolari e proprieta' del liquido (SI).

Specie del modello di bolla: 0 = Ar, 1 = N2, 2 = H2O, 3 = CO2.
I dati sono quelli del modello originale (tabella 'Dissolvedgasprop'); la k di Boltzmann e' 1.38e-23 come nel codice
originale, per mantenere l'equivalenza numerica con le simulazioni MATLAB del manoscritto."""
import numpy as np

K_B = 1.38e-23                 # J/K (valore del codice originale)
NAV_KMOL = 6.02e26             # molecole/kmol (valore del codice originale)
NA = 6.02214076e23             # 1/mol (conversioni mol <-> molecole)

SPECIES = ("Ar", "N2", "H2O", "CO2", "H2")        # le prime 4 sono la base storica; H2 e' opzionale (5a specie)
IDX = {s: i for i, s in enumerate(SPECIES)}

# gradi di liberta' traslazionali+rotazionali f_i
FI = np.array([3.0, 5.0, 6.0, 5.0, 5.0])
# massa molare (kg/kmol)
MW = np.array([40.0, 28.0, 18.0, 44.0, 2.016])
# diametro cinetico (m)
D_KIN = np.array([3.42e-10, 3.798e-10, 2.65e-10, 3.94e-10, 2.89e-10])
# profondita' del pozzo di Lennard-Jones eps/k (K)
EPS_K = np.array([124.0, 92.0, 380.0, 195.2, 59.7])
# temperature vibrazionali caratteristiche (K); la flessione di CO2 (960 K, doppiamente degenere) compare due volte
THETA = np.array([
    [0.0, 0.0, 0.0, 0.0],
    [3350.0, 0.0, 0.0, 0.0],
    [2295.0, 5255.0, 5400.0, 0.0],
    [960.0, 2000.0, 3380.0, 960.0],
    [6330.0, 0.0, 0.0, 0.0],
])
MASS = MW / NAV_KMOL           # kg/molecola

# liquido (acqua)
RHO_L = 1000.0                 # kg/m3
MU_L = 1.0e-3                  # Pa s
SIGMA = 0.072                  # N/m
C_L = 1481.0                   # m/s
NU_L = MU_L / RHO_L

T_REF = 300.0                  # K: temperatura di riferimento del modello
PV_REF = 3540.7207488462536    # Pa: tensione di vapore usata a 300 K nel modello originale


def vapour_pressure(T):
    """Tensione di vapore dell'acqua (Pa). A 300 K il valore del modello originale; altrimenti equazione di Antoine."""
    if abs(T - T_REF) < 1e-9:
        return PV_REF
    return 133.322 * 10 ** (8.07131 - 1730.63 / (233.426 + (T - 273.15)))


def acoustic_amplitude_from_intensity(I_W_cm2):
    """Ampiezza di pressione (atm) di un'onda piana di intensita' I: P_A = sqrt(2 rho c I)."""
    return np.sqrt(2 * RHO_L * C_L * I_W_cm2 * 1e4) / 101325.0


def bubble_composition_from_gas(x_co2, S=26.0):
    """Frazione di CO2 nella bolla y a partire da quella nel gas x, con rapporto di solubilita' CO2/Ar S (composizione della bolla = gas disciolto)."""
    return S * x_co2 / (S * x_co2 + 1.0 - x_co2)


# solubilita' di Henry in acqua a 298.15 K (mol/(L atm)) e coefficiente di temperatura -d ln H / d(1/T) (K) (compilazione di Sander, approssimata)
_HENRY = {"Ar": (1.4e-3, 1300.0), "N2": (6.1e-4, 1300.0), "CO2": (3.4e-2, 2400.0), "H2": (7.8e-4, 500.0)}


def henry_solubility(species, T):
    H0, K = _HENRY[species]
    return H0 * np.exp(K * (1.0 / T - 1.0 / 298.15))


def bubble_composition_dissolved(gas_fractions, T_liquid, p_total_atm=1.0):
    """Composizione [Ar, N2, H2O, CO2, H2] del nucleo secondo l'ipotesi di Henglein: la bolla ha la composizione del gas disciolto, proporzionale a x_i H_i(T).
    gas_fractions: dict {specie: frazione molare nel gas}; a due componenti (Ar-CO2) equivale a y = S x /(S x + 1 - x)."""
    w = {k: v * henry_solubility(k, T_liquid) for k, v in gas_fractions.items() if v > 0}
    tot = sum(w.values())
    out = [0.0] * 5
    for k, v in w.items():
        out[SPECIES.index(k)] = v / tot
    return out
