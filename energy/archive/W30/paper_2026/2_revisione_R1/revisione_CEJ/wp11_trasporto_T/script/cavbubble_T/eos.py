"""Equazione di stato opzionale (van der Waals / volume escluso) e costanti a_i, b_i. NUOVO (revisione CEJ, WP1).

eos = 'ideal'    : P = N k T / V                                    (modello di base del manoscritto)
eos = 'hardcore' : P = N k T / (V - B),  B = sum_i N_i b_i          (solo volume escluso, a = 0)
eos = 'vdw'      : P = N k T / (V - B) - S^2 / V^2,  S = sum_i N_i sqrt(a_i)     (a_ij = sqrt(a_i a_j), b lineare nelle moli)

Energia interna: U = sum_i N_i u_i(T) - S^2/V  (la parte di volume escluso non cambia U; (dU/dV)_T = T (dP/dT)_V - P = S^2/V^2).
Costanti da proprieta' critiche: a = 27 R^2 Tc^2 / (64 Pc), b = R Tc / (8 Pc) (per mole); qui per molecola (a in Pa m^6/molecola^2, b in m^3/molecola).
"""
import numpy as np

R_GAS = 8.314462618          # J/(mol K)
NA = 6.02214076e23

# (Tc [K], Pc [Pa], fonte)
_CANTERA = "Cantera 3.2 data/critical-properties.yaml (Karakaya; Lemmon et al. 2022 NIST WebBook; Poling 5a ed.; Yaws 2001)"
CRIT = {
    "AR":   (150.86, 4.89805e6, "NIST Chemistry WebBook, argon, Tc e Pc di Gosman et al. 1969 (Cantera non ha Ar)"),
    "H2O":  (647.1, 22.064e6, "NIST Chemistry WebBook, acqua: Tc = 647 +- 2 K; Pc = 220.64 bar (Sato et al. 1991); Tc = 647.096 K IAPWS-95 (a memoria)"),
    "N2":   (126.2, 3.39e6, _CANTERA),
    "CO2":  (304.2, 7.39e6, _CANTERA),
    "H2":   (32.98, 1.293e6, _CANTERA),
    "O2":   (154.58, 5.043e6, _CANTERA),
    "CO":   (133.4, 3.5e6, _CANTERA),
    "CH4":  (190.7, 4.63e6, _CANTERA),
    "CH2O": (402.7, 6.59e6, _CANTERA),
    "C2H2": (309.2, 6.25e6, _CANTERA),
    "C2H4": (282.8, 5.11e6, _CANTERA),
    "C2H6": (305.4, 4.88e6, _CANTERA),
    "C3H8": (369.7, 4.25e6, _CANTERA),
}


def vdw_from_critical(Tc, Pc):
    """(a, b) per molecola: a [Pa m^6 / molecola^2], b [m^3 / molecola]."""
    a = 27.0 * R_GAS ** 2 * Tc ** 2 / (64.0 * Pc) / NA ** 2
    b = R_GAS * Tc / (8.0 * Pc) / NA
    return a, b


def base_species(names):
    """a, b dei nomi forniti (maiuscoli, nomenclatura GRI-Mech: AR, N2, H2O, CO2, H2) dalle proprieta' critiche."""
    a = np.empty(len(names)); b = np.empty(len(names))
    for i, n in enumerate(names):
        a[i], b[i] = vdw_from_critical(*CRIT[n.upper()][:2])
    return a, b


_LJ_CACHE = {}


def _lj(sigma_A, eps_K):
    """Stime a, b per molecola dal potenziale di Lennard-Jones (prima del fattore di calibrazione): b = (2 pi/3) sigma^3, a = (16 pi/9) eps sigma^3."""
    s = sigma_A * 1e-10
    return (16.0 * np.pi / 9.0) * 1.380649e-23 * eps_K * s ** 3, (2.0 * np.pi / 3.0) * s ** 3


def gri_species(mech="gri30"):
    """a, b (per molecola) di tutte le 53 specie del meccanismo, nell'ordine di gas.species_names.
    Specie con proprieta' critiche (CRIT): valori vdW diretti. Le altre (radicali, atomi, ecc.): stima da sigma e eps/k di Lennard-Jones del file di trasporto
    del meccanismo, moltiplicata per i fattori kappa_a, kappa_b calibrati (media geometrica del rapporto vdW-critico/LJ) sulle specie con dati critici.
    Restituisce (names, a, b, info) con info = dict(kappa_a, kappa_b, scatter_a, scatter_b, n_direct, n_estimated, estimated=[...])."""
    key = mech
    if key in _LJ_CACHE:
        return _LJ_CACHE[key]
    import cantera as ct
    g = ct.Solution(mech + ".yaml")
    names = list(g.species_names)
    # Cantera (SI): diameter in m, well_depth in J
    lj = {s.name: _lj(s.transport.diameter * 1e10, s.transport.well_depth / 1.380649e-23) for s in g.species()}
    ra, rb = [], []
    for n in names:
        if n in CRIT:
            a, b = vdw_from_critical(*CRIT[n][:2])
            ra.append(np.log(a / lj[n][0])); rb.append(np.log(b / lj[n][1]))
    ka, kb = float(np.exp(np.mean(ra))), float(np.exp(np.mean(rb)))
    a = np.empty(len(names)); b = np.empty(len(names)); est = []
    for i, n in enumerate(names):
        if n in CRIT:
            a[i], b[i] = vdw_from_critical(*CRIT[n][:2])
        else:
            a[i], b[i] = ka * lj[n][0], kb * lj[n][1]
            est.append(n)
    info = dict(kappa_a=ka, kappa_b=kb, scatter_a=float(np.std(ra)), scatter_b=float(np.std(rb)), n_direct=len(names) - len(est), n_estimated=len(est), estimated=est)
    _LJ_CACHE[key] = (names, a, b, info)
    return _LJ_CACHE[key]


class EOS:
    """Contenitore dei coefficienti; kind in {'ideal','hardcore','vdw'}. Gli array a, b hanno l'ordine delle specie del vettore N della dinamica.
    b_diag e' sempre disponibile (anche per 'ideal') per calcolare il diagnostico del volume escluso n*b. `a=` e `b=` sostituiscono i valori (es. zeri per i test)."""

    def __init__(self, kind, a, b):
        if kind not in ("ideal", "hardcore", "vdw"):
            raise ValueError("eos deve essere 'ideal', 'hardcore' o 'vdw'")
        self.kind = kind
        self.a_diag, self.b_diag = np.asarray(a, float), np.asarray(b, float)
        self.ideal = kind == "ideal"
        self.b = np.zeros_like(self.b_diag) if self.ideal else self.b_diag.copy()
        self.sqa = np.sqrt(self.a_diag) if kind == "vdw" else np.zeros_like(self.a_diag)

    def pressure(self, Ntot, N, V, T, kB):
        """Pressione dal vettore N (molecole), V, T."""
        B, S = float(self.b @ N), float(self.sqa @ N)
        return Ntot * kB * T / (V - B) - S * S / (V * V)

    def N_from_pressure(self, P, V, T, x, kB):
        """Numero di molecole N tale che P(N, V, T) = P con composizione x (frazioni molari)."""
        if self.ideal:
            return P * V / (kB * T)
        from scipy.optimize import brentq
        bm, sm = float(self.b @ x), float(self.sqa @ x)
        f = lambda N: N * kB * T / (V - N * bm) - (N * sm / V) ** 2 - P
        N_id = P * V / (kB * T)
        hi = min(V / bm * (1 - 1e-9) if bm > 0 else 2 * N_id, 2 * N_id)
        return brentq(f, 0.5 * N_id, hi, xtol=1e-12 * N_id, rtol=1e-14)
