"""WP22 COPY of cavbubble.py (release 1.0.0) with an additional PHYSICAL vapour model (non-equilibrium evaporation/condensation).
Only additions: Bubble(..., vapour='beta'|'hks'|'hksd', alpha_m=, evap_opts=). With vapour='beta' (default) the code is identical, bit for bit, to the original.
  vapour='hks'  : Hertz-Knudsen(-Schrage) flux at the wall, uniform bubble (Yasui 1997 type), NO gas-side diffusion layer:
                  Jn = alpha_eff/sqrt(2 pi m_w k) * ( Pv(T_int)/sqrt(T_int) - p_w/sqrt(T_gas) ), molecules per m2 per s, evaporation positive;
                  T_int = T_liquid (latent heat not charged to the bubble), p_w = x_w Pb (default) or N_w k T/V, alpha_eff = alpha_m (Hertz-Knudsen)
                  or 2 alpha_m/(2 - alpha_m) (evap_opts schrage=True, first-order bulk-flow correction of Schrage). dN_w/dt = 4 pi R^2 Jn.
  vapour='hksd' : the kinetic resistance of the interface in SERIES with the gas-side diffusion layer of the original model:
                  dN_w/dt = 4 pi R^2 (C_s - C_w) / (1/K_k + l/(beta D)),  K_k = alpha_eff sqrt(k T_int/(2 pi m_w)),  C_s = Pv/(k T_int), C_w = N_w/V
                  (alpha -> infinity gives the original model with the same beta; alpha -> 0 gives no exchange).
  evap_opts: schrage (False), tgas ('bulk': T of the gas in the bubble, as in the task; 'wall': T_int, no thermal transpiration), pw ('xPb' or 'nkT'),
             latent (False; True charges the latent heat L_v = 2.45e6 J/kg to the gas: dU gets -L_v dN_w).
Original header follows.

cavbubble: single-bubble model for cavitation-driven H2 production and CO2 activation.

One spherical bubble (Ar, N2, H2O, CO2) in water: Keller-Miksis radial dynamics, water-vapour exchange through a diffusion layer,
conduction through a thermal layer, and post-collapse chemistry with GRI-Mech 3.0 (Cantera). SI units throughout.
Companion code of: M. Capocelli et al., "Cavitation-driven H2 production and CO2 activation in a single-bubble model: calibration against
sonochemical data and energy accounting", Chemical Engineering Journal (see README.md and CITATION.cff).

Equation of state of the gas in the bubble dynamics (Bubble(..., eos=...)); the default is the ideal gas
  'ideal'    : P = N k T / V.
  'hardcore' : P = N k T / (V - B), B = sum N_i b_i (excluded volume only).
  'vdw'      : van der Waals, P = N k T/(V - B) - S^2/V^2, S = sum N_i sqrt(a_i) (a_ij = sqrt(a_i a_j)); internal energy U = sum N_i u_i(T) - S^2/V.
               a = 27 R^2 Tc^2/(64 Pc), b = R Tc/(8 Pc) from critical properties; for the radicals of the GRI species a, b are ESTIMATES.
  'cs'       : Carnahan-Starling hard spheres + the van der Waals attraction, P = (N k T/V) Z_CS(eta) - S^2/V^2, eta = B/(4 V),
               Z_CS = (1 + eta + eta^2 - eta^3)/(1 - eta)^3, with the van der Waals b_i (about 4 x the molecular volume).
               Residual energy -S^2/V as in 'vdw' (the athermal repulsion has none); only P and dP/dt differ from 'vdw'.
  'pr'       : Peng-Robinson, P = N k T/(V - B) - A(T)/(V^2 + 2 B V - B^2), A = (sum N_i s_i(T))^2 (k_ij = 0), s_i = sqrt(a_c,i alpha_i(T)),
               b_i = 0.07780 R Tc/Pc, a_c,i = 0.45724 R^2 Tc^2/Pc; Soave alpha up to a reduced temperature of 2.5, then a power law
               (see EOS). U_res = (T A' - A) ell(B/V)/V, ell(x) = ln[(1+(1+sqrt2)x)/(1+(1-sqrt2)x)]/(2 sqrt2 x).
With eos='ideal' (default) and mech='gri30' (default) the results are identical, bit for bit, to those of the ideal-gas code
that produced the ideal-gas results of the article; 'vdw' likewise (tests/test_cavbubble.py).

Other options
  mech='gri30_highT'     : GRI-Mech 3.0 with NASA thermodynamics valid to 6000 K (Cantera file gri30_highT.yaml), same 325 reactions.
  post_collapse(..., density_from='P'|'V') : initial state of the post-collapse chemistry from the profile pressure (ideal density at that
                           pressure, default) or from the real number density N/V at the radius minimum.
  post_collapse(..., index=i) : use the collapse at profile index i instead of the global radius minimum (per-cycle yields).
  collapse_flags(result): unphysical-collapse criterion (wall Mach number > 1, gas density > liquid density, n*b >= 1; warning n*b > 0.5).
  coherent_profile(...)  : venturi-type pressure history consistent with Bernoulli's equation (exploratory, NOT validated; see README).

Thermodynamics / chemistry during the dynamics (Bubble.mode)
  'einstein' : 4 species, Einstein vibrational internal energy, no chemistry (fast; chemistry is added afterwards);
  'nasa'     : 53 GRI-Mech 3.0 species with NASA thermodynamics (capped at `tcap`), chemistry off;
  'coupled'  : as 'nasa' with GRI-Mech 3.0 kinetics coupled to the bubble energy balance and volume.
Post-collapse chemistry (post_collapse, from the 'einstein' trajectory; the chemistry is always an ideal-gas mixture in Cantera)
  'frozen'   : temperature and volume of the radius minimum held for 100 ns (upper bound on persistent species);
  'rebound'  : T(t) and V(t) of the following expansion imposed for 100 ns (lower bound, closed system); alias 'replay'.

Install:  pip install -r requirements.txt   (or: conda env create -f environment.yml)
Run:      python cavbubble.py                  reference case (ideal gas: T_max 5103 K, CO 2.11e-15 mol frozen, 1.29e-15 mol rebound)
          python cavbubble.py vdw              Table 3 of the article (ideal gas vs van der Waals, three reference bubbles)
          python cavbubble.py eos              the three reference bubbles with ideal, van der Waals, Carnahan-Starling and Peng-Robinson gases
          python cavbubble.py henglein|hydro|energy|constants   other examples;  python cavbubble.py --help"""
import argparse
from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

__version__ = "1.0.0"

# ----------------------------------------------------------------------------------------------------- constants
# Molecular and liquid constants are the values of the code that produced the results of the article (Table 2 of the article); they are kept
# unchanged so that the published numbers are reproduced exactly. Where no primary source is cited, the source was not recorded.
K_B = 1.38e-23                  # J/K, Boltzmann constant used in the dynamics (CODATA: 1.380649e-23; 5e-4 relative difference, kept for exact reproducibility)
NA = 6.02214076e23              # 1/mol (CODATA 2018, exact)
NAV_KMOL = 6.02e26              # molecules/kmol, used only to convert molar masses to kg/molecule (rounded value, kept for reproducibility)
SPECIES = ("Ar", "N2", "H2O", "CO2")
FI = np.array([3.0, 5.0, 6.0, 5.0])                        # translational + rotational degrees of freedom
MASS = np.array([40.0, 28.0, 18.0, 44.0]) / NAV_KMOL       # kg/molecule (rounded molar masses)
D_LJ = np.array([3.42e-10, 3.798e-10, 2.65e-10, 3.94e-10])      # Lennard-Jones diameter (m), Table 2 of the article
EPS_K = np.array([124.0, 92.0, 380.0, 195.2])              # Lennard-Jones well depth eps/k (K), Table 2 of the article
THETA = np.array([[0.0, 0.0, 0.0, 0.0], [3350.0, 0.0, 0.0, 0.0], [2295.0, 5255.0, 5400.0, 0.0],
                  [960.0, 2000.0, 3380.0, 960.0]])         # vibrational temperatures (K); CO2 bend (960 K) counted twice
_MASK = THETA > 0
RHO_L, MU_L, SIGMA, C_L = 1000.0, 1.0e-3, 0.072, 1481.0     # water (about 20-25 C): density kg/m3, viscosity Pa s, surface tension N/m, sound speed m/s
NU_L = MU_L / RHO_L
P_ATM = 101325.0
KWH, M_CO2, M_H2 = 3.6e6, 44.0095e-3, 2.016e-3   # J per kWh; molar masses of CO2 and H2 (kg/mol)
L_VAP = 2.45e6                  # J/kg, latent heat of water near 300 K (only used with evap_opts latent=True)
R_GAS = 8.314462618             # J/(mol K) (CODATA 2018), used only for the equation-of-state constants
K_B_SI = 1.380649e-23           # J/K (CODATA 2018, exact), used only for the Lennard-Jones estimates of a, b


def vapour_pressure(T):
    """Water vapour pressure (Pa) at temperature T (K). At exactly T = 300 K it returns 3540.72 Pa = 133.32 exp(20.386 - 5132/T), the expression printed
    in the article; at any other T it uses the Antoine equation (log10 p[mmHg] = 8.07131 - 1730.63/(233.426 + t[C]), constants for water at 1-100 C).
    The two expressions differ by 0.5% at 300 K (Antoine: 3523.7 Pa) and 1.9% at 293.15 K (2329.6 against 2374.1 Pa), so the function is discontinuous
    at 300 K and the runs at other temperatures (e.g. the 293.15 K cases) use the Antoine value. Kept as is for reproducibility of the published results."""
    if abs(T - 300.0) < 1e-9:
        return 3540.7207488462536
    return 133.322 * 10 ** (8.07131 - 1730.63 / (233.426 + (T - 273.15)))


def mix(y_co2, carrier="Ar"):
    """Dry nucleus composition [Ar, N2, H2O, CO2] with CO2 fraction y; carrier Ar or N2, the other gas in trace (1e-4)."""
    y = min(y_co2, 0.9999)
    major = max(1.0 - y - 1e-4, 0.0)
    return [major, 1e-4, 0.0, y] if carrier == "Ar" else [1e-4, major, 0.0, y]


def bubble_composition_from_gas(x_co2, S=26.0):
    """CO2 fraction in the bubble y from that in the dissolved gas x, with CO2/Ar solubility ratio S (bubble composition = dissolved gas)."""
    return S * x_co2 / (S * x_co2 + 1.0 - x_co2)


# ----------------------------------------------------------------------------------------------------- equation of state
# Critical constants (Tc [K], Pc [Pa], source). Ar and H2O from the NIST Chemistry WebBook; the others are the values of Cantera 3.2,
# data/critical-properties.yaml (Lemmon et al. 2022; Yaws 2001; Poling et al., 5th ed.; Karakaya), copied here so that the constants do not
# depend on the Cantera version. test_cavbubble.py checks them against the Cantera file when it is available.
_NIST = "NIST Chemistry WebBook"
_CANTERA = "Cantera data/critical-properties.yaml"
CRIT = {
    "AR": (150.86, 4.89805e6, _NIST + " (not in the Cantera file)"),
    "H2O": (647.1, 22.064e6, _NIST),
    "N2": (126.2, 3.39e6, _CANTERA),
    "CO2": (304.2, 7.39e6, _CANTERA),
    "H2": (32.98, 1.293e6, _CANTERA),
    "O2": (154.58, 5.043e6, _CANTERA),
    "CO": (133.4, 3.5e6, _CANTERA),
    "CH4": (190.7, 4.63e6, _CANTERA),
    "CH2O": (402.7, 6.59e6, _CANTERA),
    "C2H2": (309.2, 6.25e6, _CANTERA),
    "C2H4": (282.8, 5.11e6, _CANTERA),
    "C2H6": (305.4, 4.88e6, _CANTERA),
    "C3H8": (369.7, 4.25e6, _CANTERA),
}


def vdw_from_critical(Tc, Pc):
    """(a, b) per molecule: a in Pa m^6/molecule^2, b in m^3/molecule, from a = 27 R^2 Tc^2/(64 Pc), b = R Tc/(8 Pc)."""
    a = 27.0 * R_GAS ** 2 * Tc ** 2 / (64.0 * Pc) / NA ** 2
    b = R_GAS * Tc / (8.0 * Pc) / NA
    return a, b


def base_species(names):
    """a, b (per molecule) of the species `names` (upper case, GRI-Mech names: AR, N2, H2O, CO2, H2, ...) from critical properties."""
    a = np.empty(len(names)); b = np.empty(len(names))
    for i, n in enumerate(names):
        a[i], b[i] = vdw_from_critical(*CRIT[n.upper()][:2])
    return a, b


_LJ_CACHE = {}


def _lj(sigma_A, eps_K):
    """Lennard-Jones estimates of a, b per molecule (before calibration): b = (2 pi/3) sigma^3, a = (16 pi/9) eps sigma^3."""
    s = sigma_A * 1e-10
    return (16.0 * np.pi / 9.0) * K_B_SI * eps_K * s ** 3, (2.0 * np.pi / 3.0) * s ** 3


def gri_species(mech="gri30"):
    """a, b (per molecule) of all the species of the mechanism, in the order of gas.species_names.
    Species with critical properties in CRIT (13 of 53): direct van der Waals values. All the others (radicals, atoms, ...): ESTIMATES from the
    Lennard-Jones sigma and eps/k of the transport file of the mechanism, times calibration factors kappa_a, kappa_b (geometric mean of the ratio
    critical-property value / Lennard-Jones value over the species that have both). The scatter of that ratio is 18-25%: these are estimates, not data.
    Returns (names, a, b, info), info = dict(kappa_a, kappa_b, scatter_a, scatter_b, n_direct, n_estimated, estimated=[...])."""
    if mech in _LJ_CACHE:
        return _LJ_CACHE[mech]
    import cantera as ct
    g = ct.Solution(mech + ".yaml")
    names = list(g.species_names)
    lj = {s.name: _lj(s.transport.diameter * 1e10, s.transport.well_depth / K_B_SI) for s in g.species()}   # Cantera: diameter in m, well depth in J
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
    info = dict(kappa_a=ka, kappa_b=kb, scatter_a=float(np.std(ra)), scatter_b=float(np.std(rb)), n_direct=len(names) - len(est),
                n_estimated=len(est), estimated=est)
    _LJ_CACHE[mech] = (names, a, b, info)
    return _LJ_CACHE[mech]


# ---- Carnahan-Starling and Peng-Robinson equations of state
SQ2 = float(np.sqrt(2.0))
# Acentric factors omega of the species with critical constants in CRIT (literature values as in Poling, Prausnitz and O'Connell, The Properties
# of Gases and Liquids, 5th ed., 2001); they were entered without re-checking against the source tables. Species not listed (radicals, atoms) use omega = 0.
OMEGA = {"AR": -0.002, "N2": 0.040, "H2O": 0.344, "CO2": 0.225, "H2": -0.216, "O2": 0.022, "CO": 0.048, "CH4": 0.011, "CH2O": 0.253,
         "C2H2": 0.187, "C2H4": 0.087, "C2H6": 0.099, "C3H8": 0.152}
PR_TRC = 2.5                 # reduced temperature above which the Soave alpha is replaced by a power law (see EOS._s)
ETA_CP = float(np.pi / (3.0 * np.sqrt(2.0)))     # hard-sphere close packing, 0.7405
ETA_FREEZE = 0.494           # hard-sphere freezing: end of the stable fluid branch (CS is only a fluid-branch equation)
PHI_PR_DENSE = 0.7           # B_PR/V of a triple-point liquid (about 2.7 rho_c with B_PR/V_c = 0.253): PR is not meant for denser states
ETA_FLOOR = 1e-4             # numerical floor of 1 - eta in the CS equation (analogue of Vf >= 1e-4 V)


def z_cs(eta):
    """Carnahan-Starling compressibility factor of hard spheres."""
    return (1.0 + eta + eta * eta - eta ** 3) / (1.0 - eta) ** 3


def dz_cs(eta):
    """dZ_CS/d eta = 2 (2 + 2 eta - eta^2)/(1 - eta)^4."""
    return 2.0 * (2.0 + 2.0 * eta - eta * eta) / (1.0 - eta) ** 4


def _ell(x):
    """ell(x) = ln[(1 + (1 + sqrt2) x)/(1 + (1 - sqrt2) x)]/(2 sqrt2 x) (ell(0) = 1) and its derivative; x = B/V."""
    x = np.asarray(x, float)
    small = np.abs(x) < 1e-9
    xs = np.where(small, 1.0, x)
    l = (np.log1p((1.0 + SQ2) * xs) - np.log1p((1.0 - SQ2) * xs)) / (2.0 * SQ2 * xs)
    dl = (1.0 / (1.0 + 2.0 * xs - xs * xs) - l) / xs
    return np.where(small, 1.0 - x, l), np.where(small, -1.0 + 10.0 * x / 3.0, dl)


class EOS:
    """Equation-of-state coefficients; kind in {'ideal', 'hardcore', 'vdw', 'cs', 'pr'}. The arrays a, b (vdW constants, per molecule) follow the order
    of the species of the state vector N. b_diag is always available (also for 'ideal') to compute the packing diagnostic n*b (always the vdW covolume).
    'cs' uses the vdW a and b; 'pr' derives Tc, Pc of each species from the vdW a, b (Tc = 8a/(27 R b), Pc = R Tc/(8b): identical to the critical constants
    of CRIT for the species that have them, ESTIMATES for the radicals), takes omega from OMEGA (0 if absent) and builds the Peng-Robinson constants from them.
    opts (pr): Trc (reduced-temperature cutoff of the Soave alpha, default PR_TRC), alpha ('ext' = Soave + power-law tail, 'soave' = raw Soave, 'const' = alpha = 1),
    a_scale, b_scale (multiply the PR a_c and b; a_scale = 0 switches the attraction off)."""

    def __init__(self, kind, a, b, names=None, opts=None):
        if kind not in ("ideal", "hardcore", "vdw", "cs", "pr"):
            raise ValueError("eos must be 'ideal', 'hardcore', 'vdw', 'cs' or 'pr'")
        self.kind = kind
        self.a_diag, self.b_diag = np.asarray(a, float), np.asarray(b, float)
        self.ideal = kind == "ideal"
        self.b = np.zeros_like(self.b_diag) if self.ideal else self.b_diag.copy()
        self.sqa = np.sqrt(self.a_diag) if kind in ("vdw", "cs") else np.zeros_like(self.a_diag)
        self.opts = dict(Trc=PR_TRC, alpha="ext", a_scale=1.0, b_scale=1.0)
        if opts:
            self.opts.update(opts)
        if kind == "pr":
            self._init_pr(names)

    # ---- Peng-Robinson constants
    def _init_pr(self, names):
        am, bm = self.a_diag * NA ** 2, self.b_diag * NA              # molar vdW constants
        self.Tc = 8.0 * am / (27.0 * R_GAS * bm)
        self.Pc = R_GAS * self.Tc / (8.0 * bm)
        w = np.array([OMEGA.get(str(n).upper(), 0.0) for n in names]) if names is not None else np.zeros_like(self.Tc)
        self.omega = w
        self.kappa = 0.37464 + 1.54226 * w - 0.26992 * w * w
        self.b = 0.07780 * R_GAS * self.Tc / self.Pc / NA * float(self.opts["b_scale"])
        self.sac = np.sqrt(0.45724 * R_GAS ** 2 * self.Tc ** 2 / self.Pc / NA ** 2 * float(self.opts["a_scale"]))     # sqrt(a_c) per molecule
        Trc = float(self.opts["Trc"])
        if self.opts["alpha"] == "ext" and np.any(1.0 + self.kappa * (1.0 - np.sqrt(Trc)) <= 0):
            raise ValueError("Trc beyond the zero of the Soave alpha for some species")

    def _s(self, T):
        """s_i(T) = sqrt(a_i(T)) and its first and second derivatives with respect to T, arrays (n_species,) + T.shape.
        alpha 'ext': Soave, sqrt(alpha) = 1 + kappa (1 - sqrt(Tr)), for Tr <= Trc; beyond it sqrt(alpha) = sqrt(alpha_c) (Tr/Trc)^-q with
        q = kappa sqrt(Trc)/(2 (1 + kappa (1 - sqrt(Trc)))): value and first derivative are continuous at Trc, the second is not.
        'soave': raw Soave (unphysical above sqrt(Tr) = 1 + 1/kappa). 'const': alpha = 1."""
        T = np.asarray(T, float)
        sh = (-1,) + (1,) * T.ndim
        Tc, kap, sac = self.Tc.reshape(sh), self.kappa.reshape(sh), self.sac.reshape(sh)
        mode = self.opts["alpha"]
        if mode == "const":
            z = np.zeros(np.broadcast(Tc, T).shape)
            return sac + z, z, z.copy()
        sT = np.sqrt(T / Tc)
        s = sac * (1.0 + kap * (1.0 - sT))
        ds = -sac * kap / (2.0 * Tc * sT)
        d2 = sac * kap / (4.0 * Tc * Tc * sT ** 3)
        if mode == "soave":
            return s, ds, d2
        Trc = float(self.opts["Trc"])
        sc = sac * (1.0 + kap * (1.0 - np.sqrt(Trc)))
        q = kap * np.sqrt(Trc) / (2.0 * (1.0 + kap * (1.0 - np.sqrt(Trc))))
        Tcut = Trc * Tc
        se = sc * (T / Tcut) ** (-q)
        hi = sT * sT > Trc
        return np.where(hi, se, s), np.where(hi, -q * se / T, ds), np.where(hi, q * (q + 1.0) * se / (T * T), d2)

    def pr_state(self, Nm, V, T, kB=K_B):
        """All the Peng-Robinson quantities for the molecule numbers Nm (n_species,) or (n_species, nt), volume V, temperature T.
        Returns dict(P, B, Vf, floored, D, S, S1, S2, A, A1, A2, G, ell, dell, s, ds, Ntot) with S = sum N s, S1 = dS/dT, S2 = d2S/dT2,
        A = S^2 (A1, A2 its T derivatives), G = T A1 - A; Vf = max(V - B, 1e-4 V)."""
        B = (self.b[(slice(None),) + (None,) * (Nm.ndim - 1)] * Nm).sum(axis=0)
        s, ds, d2s = self._s(T)
        S, S1, S2 = (Nm * s).sum(axis=0), (Nm * ds).sum(axis=0), (Nm * d2s).sum(axis=0)
        Ntot = Nm.sum(axis=0)
        Vf = np.maximum(V - B, 1e-4 * V)
        A, A1, A2 = S * S, 2.0 * S * S1, 2.0 * (S1 * S1 + S * S2)
        D = V * V + 2.0 * B * V - B * B
        ell, dell = _ell(B / V)
        return dict(P=Ntot * kB * T / Vf - A / D, B=B, Vf=Vf, floored=bool(np.any(Vf > V - B)), D=D, S=S, S1=S1, S2=S2, A=A, A1=A1, A2=A2, G=T * A1 - A,
                    ell=ell, dell=dell, s=s, ds=ds, Ntot=Ntot)

    def pressure(self, N, V, T, kB=K_B):
        """Gas pressure for N (n_species,) or (n_species, nt), V, T, with the numerical floors of the dynamics (cs, pr; used by Bubble.solve)."""
        if self.kind == "pr":
            return self.pr_state(np.asarray(N, float), V, T, kB)["P"]
        eta = np.minimum((self.b @ N) / (4.0 * V), 1.0 - ETA_FLOOR)
        return N.sum(axis=0) * kB * T * z_cs(eta) / V - (self.sqa @ N) ** 2 / V ** 2

    def U_res(self, N, V, T):
        """Residual internal energy (J), U = sum N u(T) + U_res: vdw/cs: -S^2/V; pr: (T A' - A) ell(B/V)/V; ideal/hardcore: 0."""
        N = np.asarray(N, float)
        if self.kind in ("vdw", "cs"):
            return -(self.sqa @ N) ** 2 / V
        if self.kind == "pr":
            st = self.pr_state(N, V, T)
            return st["G"] * st["ell"] / V
        return 0.0 * V

    def excl(self, N, V):
        """Excluded-volume fraction of the equation itself: B_vdw/V (ideal, hardcore, vdw), eta = B/(4V) (cs), B_PR/V (pr)."""
        N = np.asarray(N, float)
        if self.kind == "cs":
            return (self.b_diag @ N) / (4.0 * V)
        if self.kind == "pr":
            return (self.b @ N) / V
        return (self.b_diag @ N) / V

    @property
    def excl_limits(self):
        """(limit of impossibility, limit of validity) of excl(): ideal/hardcore/vdw: (1, 0.5); cs: (close packing 0.7405, freezing 0.494); pr: (1, 0.7)."""
        return {"cs": (ETA_CP, ETA_FREEZE), "pr": (1.0, PHI_PR_DENSE)}.get(self.kind, (1.0, 0.5))

    def N_from_pressure(self, P, V, T, x, kB):
        """Number of molecules N such that P(N, V, T) = P for the mole fractions x."""
        if self.ideal:
            return P * V / (kB * T)
        if self.kind in ("cs", "pr"):
            N_id = P * V / (kB * T)
            xv = np.asarray(x, float)
            f = lambda N: float(self.pressure(N * xv, V, T, kB)) - P
            return brentq(f, 0.5 * N_id, 2.0 * N_id, xtol=1e-12 * N_id, rtol=1e-14)
        bm, sm = float(self.b @ x), float(self.sqa @ x)
        f = lambda N: N * kB * T / (V - N * bm) - (N * sm / V) ** 2 - P
        N_id = P * V / (kB * T)
        hi = min(V / bm * (1 - 1e-9) if bm > 0 else 2 * N_id, 2 * N_id)
        return brentq(f, 0.5 * N_id, hi, xtol=1e-12 * N_id, rtol=1e-14)


# ----------------------------------------------------------------------------------------------------- gas properties
def einstein_u(T):
    """Internal energy per molecule (J) of the 4 species: kT [f/2 + sum x/(e^x - 1)], x = theta/T."""
    x = np.where(_MASK, THETA / T, 1.0)
    return K_B * T * (FI / 2 + np.where(_MASK, x / np.expm1(x), 0.0).sum(axis=1))


def einstein_cv(T):
    """Constant-volume heat capacity per molecule (J/K) of the 4 species."""
    x = np.where(_MASK, THETA / T, 1.0)
    return K_B * (FI / 2 + np.where(_MASK, x * x * np.exp(x) / np.expm1(x) ** 2, 0.0).sum(axis=1))


def transport_tables(T):
    """Chapman-Enskog viscosity, modified-Eucken conductivity, binary n*D and Wilke matrix, evaluated at the liquid temperature
    (ideal-gas transport: no density correction, whatever the equation of state of the dynamics)."""
    Tr = T / EPS_K
    om22 = -34.90317 + 0.83841 * Tr ** -0.73653 + 35.6314 * Tr ** -0.00109
    eta = (5 / 16) * np.sqrt(np.pi * MASS * K_B * T) / (np.pi * D_LJ ** 2 * om22)
    lam = (15 / 4) * (K_B / MASS) * eta * ((4 / 15) * (FI / 2) + 3 / 5)
    Dij = np.zeros((4, 4))
    for i in range(4):
        for j in range(4):
            Tr2 = T / np.sqrt(EPS_K[i] * EPS_K[j])
            om11 = -34.8998 + 0.69463 * Tr2 ** -0.825232 + 35.63592 * Tr2 ** -0.00146
            tau = 2 * MASS[i] * MASS[j] / (MASS[i] + MASS[j])
            Dij[i, j] = (3 / 8) * np.sqrt(np.pi * K_B * T / tau) / (np.pi * (0.5 * (D_LJ[i] + D_LJ[j])) ** 2 * om11)
    m3 = MASS[:, None] / MASS[None, :]
    phi = (1 + (eta[:, None] / eta[None, :]) ** 0.5 * m3 ** -0.25) ** 2 / np.sqrt(8 * (1 + m3))
    return eta, lam, Dij, phi


# ----------------------------------------------------------------------------------------------------- liquid pressure P_inf(t)
def acoustic(P0_Pa, PA_atm, f_kHz):
    """P_inf(t) = P0 - PA sin(2 pi f t). Returns (function, period)."""
    w, PA = 2 * np.pi * f_kHz * 1e3, PA_atm * P_ATM
    return (lambda t: P0_Pa - PA * np.sin(w * t)), 1.0 / (f_kHz * 1e3)


def hydrodynamic_profile(P_in, P_throat, P_down=P_ATM, u_th=29.12, tau_ms=1.6, t_conv_ms=0.3, t_th_ms=0.1, uFl=2.55,
                         f_turb_kHz=4.55, t_tail_ms=0.5, dt=2e-6, p_min=-5e4):
    """LEGACY pressure profile (the one of the first version of the study) along the path of a bubble in a venturi-type device: converging section (P_in -> P_throat, cosine
    blend), throat, diffuser (mean pressure recovers linearly from P_throat to P_down in tau, velocity from Bernoulli) with a turbulent velocity
    fluctuation uFl sin(w t). Pressure is limited below to p_min. Returns (function, t_end).
    NOT consistent with Bernoulli's equation: P_throat is set independently of P_in and u_th (see coherent_profile)."""
    tc, tt, tau = t_conv_ms * 1e-3, t_th_ms * 1e-3, tau_ms * 1e-3
    ts = np.arange(0.0, (t_conv_ms + t_th_ms + tau_ms + t_tail_ms) * 1e-3 + dt, dt)
    w = 2 * np.pi * f_turb_kHz * 1e3
    P = np.empty_like(ts)
    for a, s in enumerate(ts):
        if s <= tc:
            P[a] = P_throat + (P_in - P_throat) * 0.5 * (1 + np.cos(np.pi * s / tc))
        elif s <= tc + tt:
            P[a] = P_throat
        else:
            r = s - tc - tt
            Pm = P_down if r >= tau else P_throat + (P_down - P_throat) * r / tau
            u = np.sqrt(max(P_throat + 0.5 * RHO_L * u_th ** 2 - Pm, 0.0) / (0.5 * RHO_L))
            if r >= tau:
                P[a] = P_down + 0.5 * RHO_L * (u ** 2 - (u + uFl * np.sin(w * r)) ** 2)
            else:
                P[a] = P_throat + 0.5 * RHO_L * (u_th ** 2 - (u + uFl * np.sin(w * r)) ** 2)
    interp = PchipInterpolator(ts, np.maximum(P, p_min))
    return (lambda t: float(interp(t))), float(ts[-1])


def bernoulli_state(P_in, u_th=29.12, Cp=0.8, floor=None, K_conv=0.0):
    """Throat and downstream state consistent with Bernoulli's equation (rho = 1000 kg/m3). floor = lower limit of the pressure (Pa; default
    the vapour pressure at 300 K). Returns dict(P_th_bernoulli, P_th, u_eff, P_down, sigma, clamped):
      P_th,B = P_in - (1 + K) 0.5 rho u_th^2;  P_th = max(P_th,B, floor);  u_eff = sqrt(2 (P_in - P_th)/(rho (1 + K)))  (< u_th if the throat cavitates);
      P_down = P_th + Cp 0.5 rho u_eff^2 (Cp = pressure-recovery coefficient of the diffuser);  sigma = (P_in - Pv)/(0.5 rho u_th^2)."""
    floor = vapour_pressure(300.0) if floor is None else float(floor)
    P_thB = P_in - (1.0 + K_conv) * 0.5 * RHO_L * u_th ** 2
    P_th = max(P_thB, floor)
    u_e = float(np.sqrt(max(2.0 * (P_in - P_th) / (RHO_L * (1.0 + K_conv)), 0.0)))
    return dict(P_th_bernoulli=P_thB, P_th=P_th, u_eff=u_e, P_down=P_th + Cp * 0.5 * RHO_L * u_e ** 2,
                sigma=(P_in - vapour_pressure(300.0)) / (0.5 * RHO_L * u_th ** 2), clamped=bool(P_thB < floor))


def coherent_profile(P_in, u_th=29.12, Cp=0.8, floor=None, K_conv=0.0, tau_ms=1.6, t_conv_ms=0.3, t_th_ms=0.1, uFl=2.55, f_turb_kHz=4.55,
                     t_tail_ms=0.5, dt=2e-6):
    """Venturi-type pressure history consistent with Bernoulli's equation (EXPLORATORY, no hydrodynamic data are used to calibrate or
    validate it; its constants u_th = 29.12 m/s, tau = 1.6 ms, uFl = 2.55 m/s, 4.55 kHz are inherited from the legacy profile, source not recorded).
    Converging section: P = P_th + (P_in - P_th) (1 + cos(pi t/t_c))/2; throat: P_th; diffuser (r = time since the throat, 0 < r < tau): mean pressure
    P_m = P_th + (P_down - P_th) r/tau, velocity u = sqrt(u_eff^2 - 2 (P_m - P_th)/rho), P = P_m - rho u uFl sin(w r) - 0.5 rho uFl^2 sin^2(w r);
    afterwards P_m = P_down. P is limited below by `floor`. State from bernoulli_state. Returns (function, t_end)."""
    st = bernoulli_state(P_in, u_th, Cp, floor, K_conv)
    floor_Pa = vapour_pressure(300.0) if floor is None else float(floor)
    P_th, u_e, Pd = st["P_th"], st["u_eff"], st["P_down"]
    tc, tt, tau = t_conv_ms * 1e-3, t_th_ms * 1e-3, tau_ms * 1e-3
    ts = np.arange(0.0, (t_conv_ms + t_th_ms + tau_ms + t_tail_ms) * 1e-3 + dt, dt)
    w = 2 * np.pi * f_turb_kHz * 1e3
    P = np.empty_like(ts)
    for a, s in enumerate(ts):
        if s <= tc:
            P[a] = P_th + (P_in - P_th) * 0.5 * (1 + np.cos(np.pi * s / tc))
        elif s <= tc + tt:
            P[a] = P_th
        else:
            r = s - tc - tt
            Pm = Pd if r >= tau else P_th + (Pd - P_th) * r / tau
            u = np.sqrt(max(u_e ** 2 - 2.0 * (Pm - P_th) / RHO_L, 0.0))
            sn = np.sin(w * r)
            P[a] = Pm - RHO_L * u * uFl * sn - 0.5 * RHO_L * uFl ** 2 * sn ** 2
    interp = PchipInterpolator(ts, np.maximum(P, floor_Pa))
    return (lambda t: float(interp(t))), float(ts[-1])


# ----------------------------------------------------------------------------------------------------- bubble dynamics
@dataclass
class Result:
    t: np.ndarray            # s
    R: np.ndarray            # m
    T: np.ndarray            # K
    N: np.ndarray            # molecules, (n_species, n_times): 4 ('einstein') or 53 ('nasa', 'coupled')
    P: np.ndarray            # Pa, gas pressure (from the equation of state of the run)
    Rdot: np.ndarray         # m/s
    species: tuple
    status: int
    mass: np.ndarray = None  # kg/molecule per species
    b: np.ndarray = None     # m3/molecule, van der Waals b_i (always present, also for eos='ideal': used for the n*b diagnostic)
    eos: str = "ideal"
    n_vfloor: int = 0        # number of right-hand-side evaluations with V - B limited by the numerical floor (0 = never)
    excl_frac: np.ndarray = None    # excluded-volume fraction of the equation itself (EOS.excl): B_vdw/V, eta (cs), B_PR/V (pr)
    excl_limits: tuple = (1.0, 0.5)  # (impossible above, validity limit) of excl_frac

    def profile(self):
        """(n, 8) array [t, R, T, P, N_Ar, N_N2, N_H2O, N_CO2] used by post_collapse (mode 'einstein' only)."""
        return np.column_stack([self.t, self.R, self.T, self.P, self.N.T])

    def V(self):
        return 4 / 3 * np.pi * self.R ** 3

    def rho_gas(self):
        """Mass density of the gas (kg/m3) = sum N_i m_i / V."""
        return (self.mass @ self.N) / self.V()

    def packing(self):
        """n*b = sum N_i b_i / V (1 = the whole bubble volume is van der Waals excluded volume)."""
        return (self.b @ self.N) / self.V()

    def mach(self):
        """Wall Mach number |Rdot|/c_L (the first-order Keller-Miksis equation is valid for Mach << 1)."""
        return np.abs(self.Rdot) / C_L


class Bubble:
    """One bubble in water (see the module docstring); `solve` integrates it and returns a `Result`."""

    def __init__(self, comp, R0, forcing=None, f_kHz=None, PA_atm=None, P0=P_ATM, P_init=None, T_liquid=300.0, Pv=None,
                 beta=1.0, mode="einstein", tcap=5000.0, period=None, eos="ideal", mech="gri30", eos_params=None, eos_opts=None,
                 vapour="beta", alpha_m=0.04, evap_opts=None):
        """comp: initial mole fractions [Ar, N2, H2O, CO2] (sum 1); R0 in m.
        forcing: function P_inf(t) (Pa), or f_kHz and PA_atm for an acoustic wave with static pressure P0.
        P_init: liquid pressure at which the nucleus is in equilibrium (default P0); the number of molecules N0 solves P_gas(N0, V0, T_liquid) = P_init + 2 sigma/R0.
        beta: vapour-exchange factor (1 = base value, 0 = no exchange, 1000 = equilibrium).
        eos: 'ideal' (default), 'hardcore' (excluded volume only), 'vdw' (van der Waals), 'cs' (Carnahan-Starling + vdW attraction) or 'pr' (Peng-Robinson);
        eos_params = dict(a=, b=) overrides the vdW constants (e.g. zeros for tests); eos_opts: options of 'pr' (see EOS).
        mech: 'gri30' (default) or 'gri30_highT' (thermodynamics to 6000 K) for the 'nasa' and 'coupled' modes."""
        if not R0 > 0:
            raise ValueError(f"R0 must be a positive radius in metres (got {R0!r}; micrometres are a common mistake)")
        if not float(T_liquid) > 0 or not float(beta) >= 0:
            raise ValueError("T_liquid must be positive (K) and beta non-negative")
        self.mode, self.tcap, self.beta = mode, tcap, float(beta)
        if vapour not in ("beta", "hks", "hksd"):
            raise ValueError("vapour must be 'beta', 'hks' or 'hksd'")
        if not (float(alpha_m) >= 0):
            raise ValueError("alpha_m must be non-negative")
        self.vapour, self.alpha_m = vapour, float(alpha_m)
        self.evap = dict(schrage=False, tgas="bulk", pw="xPb", latent=False)
        if evap_opts:
            self.evap.update(evap_opts)
        self.L_mol = L_VAP * MASS[2]                  # J per molecule of water
        self.mech, self.n_vfloor = mech, 0
        self.T_inf = float(T_liquid)
        self.Pv = vapour_pressure(self.T_inf) if Pv is None else float(Pv)
        comp = np.asarray(comp, float)
        if comp.shape != (4,) or abs(comp.sum() - 1) > 1e-6:
            raise ValueError("comp must be 4 mole fractions [Ar, N2, H2O, CO2] summing to 1")
        _, self.lam, self.Dij, self.phi = transport_tables(self.T_inf)      # (viscosity not needed in the dynamics)
        self.R0 = float(R0)
        if forcing is None:
            if f_kHz is None or PA_atm is None:
                raise ValueError("give forcing, or f_kHz and PA_atm")
            self.forcing, self.period = acoustic(P0, PA_atm, f_kHz)
        else:
            self.forcing, self.period = forcing, period
        Pb0 = (P0 if P_init is None else P_init) + 2 * SIGMA / self.R0
        self.u_inf = einstein_u(self.T_inf)
        self.h_inf = self.u_inf + K_B * self.T_inf
        if mode == "einstein":
            self.species = SPECIES
            self.y0 = np.concatenate([[1.0, 0.0, 1.0], comp])
            xfull = comp
            a_i, b_i = base_species(("AR", "N2", "H2O", "CO2"))
            self.mass_vec = MASS.copy()
        elif mode in ("nasa", "coupled"):
            import cantera as ct
            self.gas = ct.Solution(mech + ".yaml")
            names = self.gas.species_names
            self.idx = [names.index(s.upper()) for s in SPECIES]
            self.species = tuple(names)
            x = np.zeros(self.gas.n_species); x[self.idx] = comp
            self.y0 = np.concatenate([[1.0, 0.0, 1.0], x])
            self.chem = mode == "coupled"
            self._hw_inf = None
            xfull = x
            _, a_i, b_i, self.ab_info = gri_species(mech)
            self.mass_vec = np.asarray(self.gas.molecular_weights) / NAV_KMOL
        else:
            raise ValueError("mode must be 'einstein', 'nasa' or 'coupled'")
        if eos_params is not None:                 # explicit a, b (e.g. zeros, for the tests)
            a_i = np.broadcast_to(np.asarray(eos_params["a"], float), np.shape(a_i)).copy()
            b_i = np.broadcast_to(np.asarray(eos_params["b"], float), np.shape(b_i)).copy()
        names_eos = ("AR", "N2", "H2O", "CO2") if mode == "einstein" else tuple(self.gas.species_names)
        self.eos = EOS(eos, a_i, b_i, names=names_eos, opts=eos_opts)
        if self.eos.ideal:                          # closed form, kept (instead of the root finder) for bit-for-bit reproducibility of the ideal-gas results
            self.N0 = Pb0 * 4 / 3 * np.pi * self.R0 ** 3 / (K_B * self.T_inf)
        else:
            try:
                self.N0 = self.eos.N_from_pressure(Pb0, 4 / 3 * np.pi * self.R0 ** 3, self.T_inf, xfull / xfull.sum(), K_B)
            except ValueError as err:
                raise ValueError(f"no initial number of molecules solves the '{eos}' equation of state at P = {Pb0:.4g} Pa, R0 = {self.R0:.3g} m, "
                                 f"T = {self.T_inf:g} K (check the units of R0, P0 and P_init)") from err

    def _transport(self, Nb, V, Pb):
        """Water diffusivity (Blanc), mixture conductivity (Wilke), interface and bulk concentrations."""
        xb = (Nb + 1e-30) / (Nb + 1e-30).sum()
        dry = np.array([0, 1, 3])
        Pint = np.empty(4)
        Pint[2] = self.Pv
        Pint[dry] = (Pb - self.Pv) * xb[dry] / xb[dry].sum()
        Cint = Pint / (K_B * self.T_inf)
        dby = self.Dij / (Cint[:, None] + Cint[None, :])
        A = xb[None, :] / (np.maximum(1 - xb, 1e-12)[:, None] * dby)
        np.fill_diagonal(A, 0.0)
        lm = np.sum(xb * self.lam / (self.phi * xb[None, :]).sum(axis=1))
        return 1.0 / A.sum(axis=1), lm, Cint, Nb / V

    def _pr_energy_source(self, pr, dN, V, T, Vt):
        """Peng-Robinson residual terms of the energy balance, -(dU_res/dV) V' - sum_i (dU_res/dN_i) N_i', to be added to the right-hand side of
        (sum N cv + dU_res/dT) T' = ...:  U_res = G ell(B/V)/V,  dU_res/dV = -G/D,  dU_res/dN_i = [T (A1)'_i - A'_i] ell/V + G ell' b_i/V^2."""
        eo = self.eos
        G, S, S1, D = float(pr["G"]), float(pr["S"]), float(pr["S1"]), float(pr["D"])
        sdN, dsdN, bdN = float(np.dot(pr["s"], dN)), float(np.dot(pr["ds"], dN)), float(eo.b @ dN)
        dU_N = (T * 2.0 * (S1 * sdN + S * dsdN) - 2.0 * S * sdN) * float(pr["ell"]) / V + G * float(pr["dell"]) * bdN / (V * V)
        return G * Vt / D - dU_N

    def _evap_flux(self, R, T, V, Pb, Nm, Dw, Cs_unused, Cbw, l_diff):
        """Non-equilibrium water exchange (molecules/s, evaporation positive). See the module header. Cs = Pv/(k T_liquid) is the saturated vapour
        concentration at the interface (the original model also uses T_liquid there)."""
        ev = self.evap
        A = 4 * np.pi * R ** 2
        al = self.alpha_m
        aeff = al * (2.0 / (2.0 - al) if ev["schrage"] else 1.0)
        iw = 2 if self.mode == "einstein" else self.idx[2]
        mw = MASS[2]
        if self.vapour == "hks":
            pw = Nm[iw] * K_B * T / V if ev["pw"] == "nkT" else Nm[iw] / Nm.sum() * Pb
            Tg = T if ev["tgas"] == "bulk" else self.T_inf
            J = aeff / np.sqrt(2.0 * np.pi * mw * K_B) * (self.Pv / np.sqrt(self.T_inf) - pw / np.sqrt(Tg))
            return A * J
        Cs = self.Pv / (K_B * self.T_inf)
        Kk = aeff * np.sqrt(K_B * self.T_inf / (2.0 * np.pi * mw))        # m/s, kinetic conductance of the interface
        gd = self.beta * Dw / l_diff                                       # m/s, diffusion conductance of the gas-side layer
        if Kk * gd <= 0.0:
            return 0.0
        return A * (Cs - Cbw) * Kk * gd / (Kk + gd)

    def rhs(self, t, y):
        R, Rd = y[0] * self.R0, y[1] * C_L
        T = min(max(y[2] * self.T_inf, 150.0), 2.0e5)
        einstein = self.mode == "einstein"
        Nm = np.maximum(y[3:], 0.0) * self.N0 + (0.0 if einstein else 1e-30)
        Nb = Nm if einstein else Nm[self.idx]
        Ntot = Nm.sum()
        V = 4 / 3 * np.pi * R ** 3
        Vt = 4 * np.pi * R ** 2 * Rd
        eo = self.eos
        cres, pr = 0.0, None
        if eo.ideal:
            Pb, Vf, Sa = Ntot * K_B * T / V, V, 0.0
        elif eo.kind == "pr":
            pr = eo.pr_state(Nm, V, T)
            if pr["floored"]:
                self.n_vfloor += 1
            Pb, Vf, Sa = float(pr["P"]), float(pr["Vf"]), 0.0
            cres = float(T * pr["A2"] * pr["ell"] / V)             # dU_res/dT at constant N, V
        elif eo.kind == "cs":
            B, Sa = float(eo.b @ Nm), float(eo.sqa @ Nm)
            eta = B / (4.0 * V)
            if eta > 1.0 - ETA_FLOOR:              # numerical floor of the CS equation (1 - eta >= 1e-4), counted in n_vfloor
                eta = 1.0 - ETA_FLOOR
                self.n_vfloor += 1
            Zc, Vf = z_cs(eta), V
            Pb = Ntot * K_B * T * Zc / V - Sa * Sa / (V * V)
        else:
            B, Sa = float(eo.b @ Nm), float(eo.sqa @ Nm)
            Vf = V - B
            if Vf < 1e-4 * V:                      # numerical floor: the excluded volume cannot exceed 99.99% of V (counted in n_vfloor)
                Vf = 1e-4 * V
                self.n_vfloor += 1
            Pb = Ntot * K_B * T / Vf - Sa * Sa / (V * V)
        Di, lm, Cint, Cb = self._transport(Nb, V, Pb)
        kappa = lm / np.sum((einstein_cv(T) + K_B) * Cb)
        absRd = max(abs(Rd), 1e-30)
        l_diff = min(np.sqrt(R * Di[2] / absRd), R / np.pi)             # diffusion layer
        l_th = min(np.sqrt(R * kappa / absRd), R / np.pi)               # thermal layer
        if self.vapour == "beta":
            dNw = self.beta * 4 * np.pi * R ** 2 * Di[2] * (Cint[2] - Cb[2]) / l_diff        # water vapour, molecules/s
        else:
            dNw = self._evap_flux(R, T, V, Pb, Nm, Di[2], Cint[2], Cb[2], l_diff)
        self._dNw = dNw
        Qt = 4 * np.pi * R ** 2 * (self.T_inf - T) * lm / l_th
        dN = np.zeros_like(Nm)
        if einstein:
            dN[2] = dNw
            uT = einstein_u(T)
            h_flow = uT[2] + K_B * T if dNw < 0 else self.h_inf[2]
            dEx = (h_flow - uT[2]) * dNw
            if self.evap["latent"] and self.vapour != "beta":
                dEx -= self.L_mol * dNw
            if eo.kind in ("vdw", "cs"):             # U = sum N u(T) - S^2/V: attraction term of the energy balance
                dEx += 2.0 * Sa * float(eo.sqa @ dN) / V - Sa * Sa * Vt / (V * V)
            elif eo.kind == "pr":
                dEx += self._pr_energy_source(pr, dN, V, T, Vt)
            dT = (Qt - Pb * Vt + dEx) / (np.sum(Nm * einstein_cv(T)) + cres)
        else:
            g = self.gas
            if not np.isfinite(Pb) or Pb <= 0:
                raise FloatingPointError(f"invalid pressure at t = {t:g}")
            Te = min(T, self.tcap)                      # NASA polynomials are unphysical far above ~5000 K: constant cp beyond Te
            xfull = Nm / Ntot
            g.TPX = Te, Ntot * K_B * Te / V, xfull
            cp = g.partial_molar_cp / 1000.0 / NA
            hmol = g.partial_molar_enthalpies / 1000.0 / NA + cp * (T - Te)
            umol = hmol - K_B * T
            dN[self.idx[2]] = dNw
            if self.chem:
                dN += g.net_production_rates * V * 1000.0 * NA
            if self._hw_inf is None:
                g.TPX = self.T_inf, Ntot * K_B * self.T_inf / V, xfull
                self._hw_inf = g.partial_molar_enthalpies[self.idx[2]] / 1000.0 / NA
                g.TPX = Te, Ntot * K_B * Te / V, xfull
            h_flow = hmol[self.idx[2]] if dNw < 0 else self._hw_inf
            num = Qt - Pb * Vt + h_flow * dNw - np.dot(umol, dN)
            if self.evap["latent"] and self.vapour != "beta":
                num -= self.L_mol * dNw
            if eo.kind in ("vdw", "cs"):
                num += 2.0 * Sa * float(eo.sqa @ dN) / V - Sa * Sa * Vt / (V * V)
            elif eo.kind == "pr":
                num += self._pr_energy_source(pr, dN, V, T, Vt)
            dT = num / (np.sum(Nm * (cp - K_B)) + cres)
        if eo.ideal:
            dPb = K_B * (T * dN.sum() + Ntot * dT) / V - Pb * Vt / V
        elif eo.kind == "pr":
            bdN = float(eo.b @ dN)
            S, S1, B, D = float(pr["S"]), float(pr["S1"]), float(pr["B"]), float(pr["D"])
            dsN = float(np.dot(pr["s"], dN))
            dPb = (K_B * T * dN.sum() / Vf + Ntot * K_B * T * bdN / (Vf * Vf) - 2.0 * S * dsN / D + S * S * (2.0 * V - 2.0 * B) * bdN / (D * D)
                   + (Ntot * K_B / Vf - 2.0 * S * S1 / D) * dT + (-Ntot * K_B * T / (Vf * Vf) + S * S * (2.0 * V + 2.0 * B) / (D * D)) * Vt)
        elif eo.kind == "cs":
            bdN = float(eo.b @ dN)
            etadot = bdN / (4.0 * V) - eta * Vt / V
            dPb = (K_B * (T * dN.sum() + Ntot * dT) * Zc / V + Ntot * K_B * T * dz_cs(eta) * etadot / V - Ntot * K_B * T * Zc * Vt / (V * V)
                   - 2.0 * Sa * float(eo.sqa @ dN) / (V * V) + 2.0 * Sa * Sa * Vt / V ** 3)
        else:
            dPb = (K_B * (T * dN.sum() + Ntot * dT) / Vf - Ntot * K_B * T * (Vt - float(eo.b @ dN)) / (Vf * Vf)
                   - 2.0 * Sa * float(eo.sqa @ dN) / (V * V) + 2.0 * Sa * Sa * Vt / V ** 3)
        self._dPb = dPb                                  # kept for the consistency tests
        ph1, ph2, ph3 = 1 - Rd / C_L, 1 - Rd / (3 * C_L), 1 + Rd / C_L
        Rdd = (ph3 * (Pb - self.forcing(t)) / (ph1 * RHO_L * R) + dPb / (ph1 * RHO_L * C_L) - 4 * NU_L * Rd / (ph1 * R ** 2)
               - 2 * SIGMA / (ph1 * RHO_L * R ** 2) - 1.5 * ph2 * Rd ** 2 / (ph1 * R))          # Keller-Miksis
        out = np.empty_like(y)
        out[0], out[1], out[2], out[3:] = Rd / self.R0, Rdd / C_L, dT / self.T_inf, dN / self.N0
        return out

    def solve(self, t_end=None, n_cycles=5, rtol=1e-8, max_step=None, method="LSODA"):
        """Integrate to t_end (s) or for n_cycles acoustic periods."""
        if t_end is None:
            if self.period is None:
                raise ValueError("t_end is required for a non-periodic forcing")
            t_end = n_cycles * self.period
        atol = np.full(len(self.y0), 1e-14); atol[:3] = 1e-8; atol[3:] = 1e-16
        sol = solve_ivp(self.rhs, [0.0, t_end], self.y0, method=method, rtol=rtol, atol=atol,
                        max_step=max_step or (self.period / 100 if self.period else 1e-6))
        t, R, T = sol.t, sol.y[0] * self.R0, sol.y[2] * self.T_inf
        N = sol.y[3:] * self.N0
        V = 4 / 3 * np.pi * R ** 3
        eo = self.eos
        if eo.ideal:
            P = N.sum(axis=0) * K_B * T / (4 / 3 * np.pi * R ** 3)
        elif eo.kind in ("cs", "pr"):
            P = eo.pressure(N, V, T)
        else:
            P = N.sum(axis=0) * K_B * T / np.maximum(V - eo.b @ N, 1e-4 * V) - (eo.sqa @ N) ** 2 / V ** 2
        return Result(t=t, R=R, T=T, N=N, P=P, Rdot=sol.y[1] * C_L, species=self.species, status=int(sol.status), mass=self.mass_vec,
                      b=eo.b_diag, eos=eo.kind, n_vfloor=self.n_vfloor, excl_frac=eo.excl(N, V), excl_limits=eo.excl_limits)


# ----------------------------------------------------------------------------------------------------- unphysical-collapse criterion
def collapse_flags(res, i=None, window=4.0, rho_limit=RHO_L, dense=0.5):
    """Physical-validity check of a collapse. Index i of the radius minimum (default: global minimum). In the window around it where R <= `window` R_min:
    maximum wall Mach number, maximum gas density, maximum n*b. A collapse is flagged UNPHYSICAL ('nonphysical') if Mach > 1 (Keller-Miksis invalid),
    or gas density > liquid density `rho_limit`, or n*b >= 1 (excluded volume of the molecules larger than the bubble). `dense` is a warning only
    (n*b > 0.5: regime in which the van der Waals equation is itself unreliable). n*b is computed with the van der Waals b of critical properties
    also for eos='ideal' (the ideal gas cannot reach n*b >= 1 in the equation, so for eos='vdw'/'hardcore' the 'excl' flag cannot fire by construction)."""
    R = res.R
    i = int(np.argmin(R)) if i is None else int(i)
    lo = i
    while lo > 0 and R[lo - 1] <= window * R[i]:
        lo -= 1
    hi = i
    while hi < len(R) - 1 and R[hi + 1] <= window * R[i]:
        hi += 1
    w = slice(lo, hi + 1)
    rho, pk, mach = res.rho_gas(), res.packing(), res.mach()
    out = dict(index=i, t_s=float(res.t[i]), Rmin_um=float(R[i] * 1e6), T_at_min_K=float(res.T[i]), Tmax_K=float(res.T[w].max()),
               Pmax_Pa=float(res.P[w].max()), mach_max=float(mach[w].max()), rho_min_kgm3=float(rho[i]), rho_max_kgm3=float(rho[w].max()),
               packing_at_min=float(pk[i]), packing_max=float(pk[w].max()))
    out["flag_mach"] = bool(out["mach_max"] > 1.0)
    out["flag_rho"] = bool(out["rho_max_kgm3"] > rho_limit)
    out["flag_excl"] = bool(out["packing_max"] >= 1.0)
    out["nonphysical"] = bool(out["flag_mach"] or out["flag_rho"] or out["flag_excl"])
    out["dense_warning"] = bool(out["packing_max"] > dense)
    if res.excl_frac is not None:             # limits of the equation of state in use (cs: eta, pr: B_PR/V); n*b criterion unchanged for ideal/hardcore/vdw
        lim_imp, lim_val = res.excl_limits
        out["eosfrac_max"] = float(res.excl_frac[w].max())
        out["eosfrac_at_min"] = float(res.excl_frac[i])
        out["eta_max"] = out["packing_max"] / 4.0
        if res.eos in ("cs", "pr"):
            out["flag_excl"] = bool(out["eosfrac_max"] >= lim_imp)
            out["nonphysical"] = bool(out["flag_mach"] or out["flag_rho"] or out["flag_excl"])
            out["dense_warning"] = bool(out["eosfrac_max"] > lim_val)
        out["beyond_validity"] = bool(out["eosfrac_max"] > lim_val) if res.eos != "ideal" else bool(out["packing_max"] > 0.5)
    return out


# ----------------------------------------------------------------------------------------------------- post-collapse chemistry
PRODUCTS = ("H", "OH", "H2", "CO", "CO2", "H2O", "O2", "NO", "CH4", "C2H4", "C2H6", "C2H2", "CH3OH", "CH2O", "CH3", "HCO")
N_RESAMPLE = 1500          # points of the imposed rebound trajectory


def select_collapse(profile, end=1e-7, how="min_radius"):
    """Index of the collapse used: global radius minimum with at least `end` of trajectory after it (acoustic), or the maximum
    temperature (hydrodynamic, several collapses per passage)."""
    a = np.asarray(profile)
    if how == "max_temperature":
        return int(np.argmax(a[:, 2]))
    ok = a[:, 0] <= a[-1, 0] - end
    if not ok.any():
        raise ValueError("trajectory too short")
    return int(np.argmin(np.where(ok, a[:, 1], np.inf)))


def post_collapse(profile, mode="frozen", end=1e-7, rtol=1e-9, how="min_radius", mech="gri30", density_from="P", index=None):
    """Chemistry after the collapse. profile: (n, 8) array from Result.profile(). Returns a dict with the collapse state and the moles
    per bubble and collapse of the main products (mol_CO, mol_H2, mol_OH, ...). CO already present in a carbon-free bubble is not production.
    The chemistry is an IDEAL-gas mixture in Cantera whatever the equation of state of the dynamics. mech: 'gri30' or 'gri30_highT'.
    density_from (matters only for a profile computed with a non-ideal eos; with eos='ideal' both choices are identical):
      'P' : initial state (T, P) of the profile; the density is the IDEAL-gas density at that pressure (an upper bound of the real density, hence of the rates);
      'V' : initial state (T, V at the radius minimum): molar density = N/V of the profile (the ideal pressure of Cantera is then lower than the profile pressure)."""
    import cantera as ct
    if mode == "replay":
        mode = "rebound"
    a = np.asarray(profile, float)
    if a.ndim != 2 or a.shape[1] != 8:
        raise ValueError("profile must be the (n, 8) array [t, R, T, P, N_Ar, N_N2, N_H2O, N_CO2] of Result.profile() of a mode='einstein' run "
                         f"(got shape {a.shape})")
    i = select_collapse(a, end, how) if index is None else int(index)
    state = a[i]
    n0 = state[4:] / NA
    n0tot = n0.sum()
    gas = ct.Solution(mech + ".yaml")
    X0 = dict(zip(("AR", "N2", "H2O", "CO2"), n0 / n0tot))
    gas.TPX = state[2], state[3], X0
    if density_from == "V":
        Vb = 4.0 / 3.0 * np.pi * state[1] ** 3
        gas.TDX = state[2], n0tot * gas.mean_molecular_weight / 1000.0 / Vb, X0
    elif density_from != "P":
        raise ValueError("density_from must be 'P' or 'V'")
    n_init = n0tot * gas.X
    scale = n0tot / (gas.density_mole * 1000)          # 1 m3 reference volume -> moles per bubble
    row = {"mode": mode, "mech": mech, "density_from": density_from, "T_collapse_K": float(state[2]), "P_collapse_Pa": float(state[3]),
           "P_initial_Pa": float(gas.P), "R_min_m": float(state[1]), "T_max_K": float(a[:, 2].max()), "P_max_Pa": float(a[:, 3].max())}
    if mode == "rebound":
        if a[-1, 0] < state[0] + end:
            raise ValueError("trajectory after the collapse is too short")

        class PrescribedTV(ct.ExtensibleIdealGasReactor):          # T and V follow the bubble trajectory
            def after_eval(self, t, lhs, rhs):
                j = int(np.clip(np.searchsorted(self.ts, t, side="right") - 1, 0, len(self.ts) - 2))
                dt = self.ts[j + 1] - self.ts[j]
                k = self.component_index("temperature"); lhs[k] = 1; rhs[k] = (self.temps[j + 1] - self.temps[j]) / dt
                k = self.component_index("volume"); lhs[k] = 1; rhs[k] = (self.volumes[j + 1] - self.volumes[j]) / dt
        r = PrescribedTV(gas, energy="on", clone=False, volume=1)
        m = (a[:, 0] >= state[0]) & (a[:, 0] <= state[0] + end)
        ts, temps, vols = a[m, 0] - state[0], a[m, 2], (a[m, 1] / state[1]) ** 3
        if len(ts) > N_RESAMPLE:
            tg = np.linspace(0.0, ts[-1], N_RESAMPLE); temps = np.interp(tg, ts, temps); vols = np.interp(tg, ts, vols); ts = tg
        r.ts = np.append(ts, end)
        r.temps = np.append(temps, np.interp(state[0] + end, a[:, 0], a[:, 2]))
        r.volumes = np.append(vols, (np.interp(state[0] + end, a[:, 0], a[:, 1]) / state[1]) ** 3)
    elif mode == "frozen":
        r = ct.IdealGasReactor(gas, energy="off", clone=False, volume=1)
    else:
        raise ValueError("mode must be 'frozen' or 'rebound'")
    net = ct.ReactorNet([r]); net.rtol = 1e-9 if rtol is None else rtol; net.atol = 1e-18
    try:
        net.max_steps = 2000000
    except Exception:  # noqa: BLE001
        pass
    if mode == "rebound":
        net.max_time_step = end / 500
    net.advance(end)
    final = r.phase
    mol = r.mass * final.Y / final.molecular_weights * 1000 * scale
    for sp in PRODUCTS:          # species absent from another mechanism (e.g. NO, CH3OH) are reported as NaN
        row["mol_" + sp] = float(mol[final.species_index(sp)]) if sp in final.species_names else float("nan")
    j = final.species_index("CO2")
    row["mol_CO2_consumed"] = float(n_init[j] - mol[j])
    row["kg_CO2_as_CO"] = (row["mol_CO"] if n0[3] > 0 else 0.0) * M_CO2
    return row


# ----------------------------------------------------------------------------------------------------- energy accounting
_F_KHZ = np.array([20.0, 200.0, 500.0, 800.0])
_EPS_J = np.array([13.755e-3, 19.157e-6, 2.681e-6, 1.565e-6])


def energy_per_collapse(f_kHz):
    """Acoustic energy per collapse (J), log-interpolated between the values of Merouani et al. (2015, Ultrason. Sonochem. 22, 51)
    (30 W calorimetric in 0.3 L divided by the collapsing-bubble rate). Frequencies outside 20-800 kHz return the value of the nearest end of the table."""
    return float(np.exp(np.interp(np.log(f_kHz), np.log(_F_KHZ), np.log(_EPS_J))))


def energy_requirement(eps_J, n_mol, molar_mass=M_CO2):
    """kWh per kg of product: eps / (n M), n = mol of product per collapse (CO2 converted to CO, or H2 with molar_mass = M_H2)."""
    return eps_J / (n_mol * molar_mass * KWH)


# ----------------------------------------------------------------------------------------------------- examples
REF_CASES = {"Ar, y = 0.2": mix(0.2, "Ar"), "N2, y = 0.2": mix(0.2, "N2"), "CO2-rich, y = 0.9": [0.05, 0.05, 0.0, 0.9]}
# Table 3 of the article (26.5 kHz, 1.2 atm, R0 = 4.5 um, 300 K, 5 cycles): (T_max K, P_max GPa, rho at the radius minimum kg/m3), ideal and vdW
TAB3 = {"Ar, y = 0.2": {"ideal": (5103, 2.13, 1818), "vdw": (4857, 1.63, 634)},
        "N2, y = 0.2": {"ideal": (3386, 3.39, 3454), "vdw": (3117, 2.03, 573)},
        "CO2-rich, y = 0.9": {"ideal": (2350, 4.28, 7966), "vdw": (2158, 2.16, 779)}}


def _reference(args):
    """Reference case: Ar-CO2 (y = 0.2), 26.5 kHz, 1.2 atm, R0 = 4.5 um, 5 cycles (ideal gas unless --eos is given)."""
    kw = dict(f_kHz=args.f, PA_atm=args.PA, T_liquid=args.T, beta=args.beta, eos=args.eos)
    res = Bubble(mix(args.y), args.R0 * 1e-6, **kw).solve(n_cycles=5)
    print(f"R_max/R_0 = {res.R.max() / res.R[0]:.2f}   R_min = {res.R.min() * 1e6:.3f} um   "
          f"T_max = {res.T.max():.0f} K   P_max = {res.P.max() / 1e9:.2f} GPa   (eos = {args.eos})")
    cf = collapse_flags(res)
    print(f"collapse check: rho_gas at R_min = {cf['rho_min_kgm3']:.0f} kg/m3, n*b max = {cf['packing_max']:.2f}, Mach max = {cf['mach_max']:.2f} -> "
          + ("UNPHYSICAL (" + ", ".join(k[5:] for k in ("flag_mach", "flag_rho", "flag_excl") if cf[k]) + ")" if cf["nonphysical"] else "not flagged as unphysical")
          + (" [dense: n*b > 0.5]" if cf["dense_warning"] else ""))
    for mode in ("frozen", "rebound"):
        r = post_collapse(res.profile(), mode, density_from=args.density_from)
        print(f"{mode:8s} CO = {r['mol_CO']:.3e} mol   H2 = {r['mol_H2']:.3e} mol   OH = {r['mol_OH']:.3e} mol")
    if args.coupled:
        c = Bubble(mix(args.y), args.R0 * 1e-6, mode="coupled", **kw).solve(n_cycles=5)
        names = list(c.species)
        print(f"coupled  CO = {c.N[names.index('CO'), -1] / NA:.3e} mol   H2 = {c.N[names.index('H2'), -1] / NA:.3e} mol   (T_max = {c.T.max():.0f} K)")


def _vdw(args):
    """Table 3 of the article: three reference bubbles (26.5 kHz, 1.2 atm, R0 = 4.5 um, 300 K, 5 cycles), ideal gas vs van der Waals.
    Prints T_max, P_max, R_min, gas density at the radius minimum, n*b, wall Mach number and the unphysical-collapse flag, and checks the
    values of the article (T_max to 1 K, P_max to 0.01 GPa, density to 1 kg/m3). --chem adds the post-collapse chemistry (frozen and rebound,
    initial state from P and from V). --csv FILE writes the table."""
    rows = []
    print(f"{'case':18s} {'eos':6s} {'Tmax K':>7s} {'Pmax GPa':>8s} {'Rmin um':>8s} {'rho_min':>8s} {'n*b max':>8s} {'Mach':>5s}  flag        vs Table 3")
    for name, comp in REF_CASES.items():
        for eos in ("ideal", "vdw"):
            res = Bubble(comp, 4.5e-6, f_kHz=26.5, PA_atm=1.2, T_liquid=300.0, eos=eos).solve(n_cycles=5)
            cf = collapse_flags(res)
            T3, P3, rho3 = TAB3[name][eos]
            ok = abs(res.T.max() - T3) < 1 and abs(res.P.max() / 1e9 - P3) < 0.0101 and abs(cf["rho_min_kgm3"] - rho3) < 1.5
            flag = "UNPHYSICAL" if cf["nonphysical"] else ("dense" if cf["dense_warning"] else "ok")
            print(f"{name:18s} {eos:6s} {res.T.max():7.0f} {res.P.max() / 1e9:8.2f} {cf['Rmin_um']:8.3f} {cf['rho_min_kgm3']:8.0f} "
                  f"{cf['packing_max']:8.2f} {cf['mach_max']:5.2f}  {flag:11s} {'matches' if ok else 'DIFFERS'} ({T3}, {P3}, {rho3})")
            row = dict(case=name, eos=eos, Tmax_K=float(res.T.max()), Pmax_GPa=float(res.P.max() / 1e9), Rmax_over_R0=float(res.R.max() / res.R[0]),
                       Rmin_um=cf["Rmin_um"], rho_min_kgm3=cf["rho_min_kgm3"], rho_max_kgm3=cf["rho_max_kgm3"], packing_max=cf["packing_max"],
                       mach_max=cf["mach_max"], nonphysical=cf["nonphysical"], dense_warning=cf["dense_warning"], matches_table3=bool(ok))
            if args.chem:
                for dens in ("P", "V") if eos != "ideal" else ("P",):
                    for mode in ("frozen", "rebound"):
                        r = post_collapse(res.profile(), mode, density_from=dens)
                        row[f"CO_{mode}_{dens}"], row[f"H2_{mode}_{dens}"] = r["mol_CO"], r["mol_H2"]
                        print(f"{'':25s} chemistry {mode:7s} (state from {dens}): CO = {r['mol_CO']:.3e} mol   H2 = {r['mol_H2']:.3e} mol")
            rows.append(row)
    if args.csv:
        import csv
        keys = list(dict.fromkeys(k for r in rows for k in r))
        with open(args.csv, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
        print("written", args.csv)


def _henglein(args):
    """CO yield vs CO2 fraction, 300 kHz, 3.22 bar, 20 C, R0 = 5 um (Henglein conditions); maximum expected near y = 0.2 (frozen)."""
    print(f"   y    x(gas, %)   CO (mol)     H2 (mol)      (eos = {args.eos})")
    S = 26.0
    for y in (0.0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5):
        res = Bubble(mix(y), 5e-6, f_kHz=300, PA_atm=3.22e5 / P_ATM, T_liquid=293.15, eos=args.eos).solve(n_cycles=5)
        r = post_collapse(res.profile(), "frozen", density_from=args.density_from)
        print(f"{y:5.2f}  {100 * y / (S * (1 - y) + y):8.2f}   {r['mol_CO']:.3e}   {r['mol_H2']:.3e}")


def _hydrodynamic(args):
    """CO yield per passage through a venturi-type pressure profile (Ar-CO2, y = 0.2).
    EXPLORATORY SENSITIVITY STUDY, NOT VALIDATED: the profile is not mapped to a device, its constants (u_th = 29.12 m/s, tau = 1.6 ms,
    uFl = 2.55 m/s at 4.55 kHz) are inherited from the legacy profile, and no hydrodynamic-cavitation data are used to calibrate or check it.
    The default profile is consistent with Bernoulli's equation (coherent_profile: throat pressure max(P_in - 0.5 rho u^2, Pv), diffuser recovery
    Cp = 0.8, pressure limited below by Pv); --legacy-profile uses the legacy profile (throat pressure Pv regardless of P_in and u_th).
    The numbers are not predictions for a device (single spherical bubble, no fragmentation: a Weber criterion excludes bubbles of this size)."""
    print("EXPLORATORY SENSITIVITY STUDY - NOT VALIDATED against hydrodynamic-cavitation data; not a prediction for any device.")
    print("profile:", "LEGACY (not Bernoulli-consistent)" if args.legacy_profile else "Bernoulli-consistent (u_th = 29.12 m/s, Cp = 0.8, floor Pv)")
    print("R0 (um)  P_in (bar)  P_th (kPa)  T_max (K)   CO per passage (mol)")
    for P_in in (P_ATM, 3e5, 5e5):
        st = bernoulli_state(P_in)
        for R0 in (5, 20):
            if args.legacy_profile:
                forcing, t_end = hydrodynamic_profile(P_in=P_in, P_throat=vapour_pressure(300.0))
                P_th = vapour_pressure(300.0)
            else:
                forcing, t_end = coherent_profile(P_in)
                P_th = st["P_th"]
            res = Bubble(mix(0.2), R0 * 1e-6, forcing=forcing, P_init=P_in, eos=args.eos).solve(t_end=t_end, max_step=1e-6)
            r = post_collapse(res.profile(), "frozen", how="max_temperature", density_from=args.density_from)
            print(f"{R0:7d}  {P_in / 1e5:9.2f}  {P_th / 1e3:10.2f}  {res.T.max():9.0f}   {r['mol_CO']:.3e}")


def _energy(args):
    """Energy requirement at matched frequency: yield per bubble (Henglein conditions, 300 kHz) divided into the energy per collapse."""
    res = Bubble(mix(0.2), 5e-6, f_kHz=300, PA_atm=3.22e5 / P_ATM, T_liquid=293.15, eos=args.eos).solve(n_cycles=5)
    r = post_collapse(res.profile(), "frozen", density_from=args.density_from)
    eps = energy_per_collapse(300.0)
    print(f"energy per collapse at 300 kHz: {eps * 1e6:.1f} uJ;  CO yield: {r['mol_CO']:.2e} mol per collapse  (eos = {args.eos})")
    print(f"acoustic energy requirement: {energy_requirement(eps, r['mol_CO']):.2e} kWh per kg CO2 converted to CO")


def _constants(args):
    """Van der Waals constants of the four gases and of H2 from critical properties; summary of the estimates for the GRI-Mech species."""
    print(f"{'species':7s} {'Tc K':>7s} {'Pc MPa':>8s} {'a Pa m6/mol2':>13s} {'b L/mol':>8s} {'1/b kg/m3':>10s}  source")
    mw = {"AR": 39.948, "N2": 28.0134, "H2O": 18.015, "CO2": 44.01, "H2": 2.016}
    for n in ("AR", "N2", "H2O", "CO2", "H2"):
        Tc, Pc, src = CRIT[n]
        a, b = vdw_from_critical(Tc, Pc)
        print(f"{n:7s} {Tc:7.2f} {Pc / 1e6:8.3f} {a * NA ** 2:13.4f} {b * NA * 1e3:8.4f} {mw[n] * 1e-3 / (b * NA):10.0f}  {src}")
    _, _, _, info = gri_species("gri30")
    print(f"GRI-Mech 3.0 (53 species): {info['n_direct']} with critical properties, {info['n_estimated']} ESTIMATED from Lennard-Jones "
          f"(kappa_a = {info['kappa_a']:.2f}, kappa_b = {info['kappa_b']:.2f}; scatter of ln ratio {info['scatter_a']:.2f} / {info['scatter_b']:.2f})")


def _eos_comparison(args):
    """The three reference bubbles of Table 3 with the ideal, van der Waals, Carnahan-Starling and Peng-Robinson gases (dynamics only; add --chem
    for the frozen post-collapse chemistry, initial state from V). The admissibility flag uses the limits of each equation (EOS.excl_limits).
    --csv FILE writes the table."""
    rows = []
    print(f"{'case':18s} {'eos':6s} {'Tmax K':>7s} {'Pmax GPa':>8s} {'Rmin um':>8s} {'rho/rho_L':>9s} {'eos frac':>8s} {'Mach':>5s}  flag")
    for name, comp in REF_CASES.items():
        for eos in ("ideal", "vdw", "cs", "pr"):
            res = Bubble(comp, 4.5e-6, f_kHz=26.5, PA_atm=1.2, T_liquid=300.0, eos=eos).solve(n_cycles=5)
            cf = collapse_flags(res)
            flag = "UNPHYSICAL" if cf["nonphysical"] else ("beyond validity" if cf["beyond_validity"] else "ok")
            print(f"{name:18s} {eos:6s} {res.T.max():7.0f} {res.P.max() / 1e9:8.2f} {cf['Rmin_um']:8.3f} {cf['rho_min_kgm3'] / RHO_L:9.2f} "
                  f"{cf['eosfrac_max']:8.2f} {cf['mach_max']:5.2f}  {flag}")
            row = dict(case=name, eos=eos, Tmax_K=float(res.T.max()), Pmax_GPa=float(res.P.max() / 1e9), Rmin_um=cf["Rmin_um"],
                       rho_over_rhoL=cf["rho_min_kgm3"] / RHO_L, eos_fraction_max=cf["eosfrac_max"], mach_max=cf["mach_max"],
                       nonphysical=cf["nonphysical"], beyond_validity=cf["beyond_validity"])
            if args.chem:
                r = post_collapse(res.profile(), "frozen", density_from="V")
                row["CO_frozen_V"], row["H2_frozen_V"] = r["mol_CO"], r["mol_H2"]
                print(f"{'':25s} frozen chemistry (state from V): CO = {r['mol_CO']:.3e} mol   H2 = {r['mol_H2']:.3e} mol")
            rows.append(row)
    if args.csv:
        import csv
        with open(args.csv, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
        print("written", args.csv)


EXAMPLES = {"reference": _reference, "vdw": _vdw, "eos": _eos_comparison, "henglein": _henglein, "hydro": _hydrodynamic, "energy": _energy,
            "constants": _constants}

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Single-bubble cavitation model. Examples: " + ", ".join(EXAMPLES))
    ap.add_argument("example", nargs="?", default="reference", choices=list(EXAMPLES))
    ap.add_argument("--f", type=float, default=26.5, help="[reference] frequency (kHz)")
    ap.add_argument("--PA", type=float, default=1.2, help="[reference] pressure amplitude (atm)")
    ap.add_argument("--R0", type=float, default=4.5, help="[reference] initial radius (um)")
    ap.add_argument("--y", type=float, default=0.2, help="[reference] CO2 fraction in the nucleus")
    ap.add_argument("--T", type=float, default=300.0, help="[reference] liquid temperature (K)")
    ap.add_argument("--beta", type=float, default=1.0, help="[reference] vapour-exchange factor")
    ap.add_argument("--coupled", action="store_true", help="[reference] add the coupled-kinetics run (~30 s)")
    ap.add_argument("--eos", default="ideal", choices=("ideal", "hardcore", "vdw", "cs", "pr"), help="equation of state of the dynamics (default: ideal gas)")
    ap.add_argument("--density-from", dest="density_from", default="P", choices=("P", "V"),
                    help="initial density of the post-collapse chemistry: ideal gas at the profile pressure (P) or real N/V (V)")
    ap.add_argument("--chem", action="store_true", help="[vdw] add the post-collapse chemistry (frozen and rebound)")
    ap.add_argument("--csv", default=None, help="[vdw] write the table to this CSV file")
    ap.add_argument("--legacy-profile", action="store_true", help="[hydro] use the legacy pressure profile (not Bernoulli-consistent)")
    args = ap.parse_args()
    EXAMPLES[args.example](args)
