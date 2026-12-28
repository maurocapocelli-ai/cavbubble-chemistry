"""Dinamica di una bolla sferica di gas ideale (Ar, N2, H2O, CO2) in liquido debolmente comprimibile.

Equazioni (vedi docs/MODEL.md):
  - raggio: Keller-Miksis nella forma compressibile del 1o ordine (codice originale), con dP_b/dt dalla legge dei gas;
  - scambio di massa: solo l'acqua scambia vapore, per diffusione attraverso uno strato l = min(sqrt(R D/|Rdot|), R/pi), moltiplicata dal
    fattore di apporto di vapore `beta` (1 = valore di base, 0 = nessuno scambio, 1000 = equilibrio); i gas secchi non scambiano;
  - energia: (sum N_i cv_i) dT/dt = Q - P_b dV/dt + (h_flow - u_w) dN_w/dt, con Q conduttivo attraverso uno strato termico;
  - trasporto: Chapman-Enskog valutato alla temperatura del liquido, conducibilita' di miscela alla Wilke, diffusivita' alla Blanc.

Modalita' di termodinamica/chimica:
  'einstein' : 4 specie, energia interna di Einstein, nessuna chimica (verifica del modello MATLAB; il post-processing chimico si fa
               con cavbubble.chemistry);
  'nasa'     : 53 specie GRI-Mech 3.0 con termodinamica NASA (cappata a `tcap`), chimica spenta;
  'coupled'  : come 'nasa' con la cinetica GRI-Mech 3.0 accoppiata (calore di reazione, variazione delle moli).
Unita' SI; i conteggi di molecole sono in molecole (k = 1.38e-23 come nel codice originale)."""
from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp

from .forcing import acoustic
from .properties import C_L, IDX, K_B, NA, NU_L, RHO_L, SIGMA, vapour_pressure
from .transport import einstein_cv, einstein_u, transport_tables


@dataclass
class Result:
    t: np.ndarray            # s
    R: np.ndarray            # m
    T: np.ndarray            # K
    N: np.ndarray            # molecole, (n_specie, n_tempi): 4 specie (einstein) o 53 (nasa/coupled)
    P: np.ndarray            # Pa, pressione della bolla
    Rdot: np.ndarray = None  # m/s, velocita' della parete
    species: tuple = ()
    status: int = 0
    mode: str = ""

    def profile(self):
        """Matrice (n, 8) [t, R, T, P, N_Ar, N_N2, N_H2O, N_CO2] nel formato usato dal post-processing chimico."""
        if self.N.shape[0] not in (4, 5):
            raise ValueError("profile() richiede la modalita' 'einstein' (4 o 5 specie)")
        return np.column_stack([self.t, self.R, self.T, self.P, self.N.T])


class Bubble:
    def __init__(self, comp, R0, forcing=None, f_kHz=None, PA_atm=None, P0=101325.0, P_init=None, T_liquid=300.0, Pv=None,
                 beta=1.0, mode="einstein", tcap=5000.0, period=None, gas_exchange=None):
        """comp: frazioni molari iniziali [Ar, N2, H2O, CO2] (somma 1); R0 in m.
        forcing: funzione P_inf(t) (Pa), oppure f_kHz e PA_atm per l'onda acustica con pressione statica P0.
        P_init: pressione del liquido alla quale il nucleo e' in equilibrio (default P0); N0 = (P_init + 2 sigma/R0) V0/(k T_liquid).
        gas_exchange: None oppure dict(c_inf, kH, D, pcap, beta) per lo scambio dei gas disciolti (solo modalita' 'einstein'):
          c_inf (mol/m3), kH (mol/m3/Pa) e D (m2/s) per le specie (Ar, N2, H2O, CO2[, H2]) (il valore per H2O e' ignorato), pcap (Pa) limite della
          pressione parziale usata nella legge di Henry all'interfaccia, beta moltiplicatore del flusso."""
        self.mode, self.tcap, self.beta = mode, tcap, float(beta)
        self.gx = None
        if gas_exchange is not None:
            if mode != "einstein":
                raise ValueError("lo scambio dei gas disciolti e' implementato solo in modalita' 'einstein'")
            self.gx = {k: (np.asarray(v, float) if k in ("c_inf", "kH", "D") else float(v)) for k, v in gas_exchange.items()}
            self.gx.setdefault("pcap", 1e7)
            self.gx.setdefault("beta", 1.0)
            self.gx_idx = [i for i in range(len(comp)) if i != 2]
        self.T_inf = float(T_liquid)
        self.Pv = vapour_pressure(self.T_inf) if Pv is None else float(Pv)
        comp = np.asarray(comp, float)
        self.nb = len(comp)                              # 4 (Ar, N2, H2O, CO2) oppure 5 (con H2)
        if self.nb not in (4, 5):
            raise ValueError("comp deve avere 4 [Ar, N2, H2O, CO2] o 5 [.., H2] frazioni")
        self.eta, self.lam, self.Dij, self.phi = transport_tables(self.T_inf, self.nb)
        self.R0 = float(R0)
        if forcing is None:
            if f_kHz is None or PA_atm is None:
                raise ValueError("servono forcing oppure f_kHz e PA_atm")
            self.forcing, self.period = acoustic(P0, PA_atm, f_kHz)
        else:
            self.forcing, self.period = forcing, period
        Pb0 = (P0 if P_init is None else P_init) + 2 * SIGMA / self.R0
        V0 = 4 / 3 * np.pi * self.R0 ** 3
        self.N0 = Pb0 * V0 / (K_B * self.T_inf)
        if abs(comp.sum() - 1) > 1e-6:
            raise ValueError("le frazioni di comp devono sommare a 1")
        self.u_inf = einstein_u(self.T_inf, self.nb)
        self.h_inf = self.u_inf + K_B * self.T_inf
        if mode == "einstein":
            self.species = ("Ar", "N2", "H2O", "CO2", "H2")[:self.nb]
            self.y0 = np.concatenate([[1.0, 0.0, 1.0], comp])
        elif mode in ("nasa", "coupled"):
            import cantera as ct
            self.gas = ct.Solution("gri30.yaml")
            names = self.gas.species_names
            self.idx = [names.index(s.upper()) for s in ("Ar", "N2", "H2O", "CO2", "H2")[:self.nb]]
            self.species = tuple(names)
            x = np.zeros(self.gas.n_species); x[self.idx] = comp
            self.y0 = np.concatenate([[1.0, 0.0, 1.0], x])
            self.chem = mode == "coupled"
            self._hw_inf = None
        else:
            raise ValueError("mode deve essere 'einstein', 'nasa' o 'coupled'")

    # ------------------------------------------------------------------ equazioni
    def _transport(self, Nb, V, Pb):
        """Diffusivita' dell'acqua, conducibilita' di miscela e diffusivita' termica dalle 4 specie di base."""
        xb = (Nb + 1e-30) / (Nb + 1e-30).sum()
        dry = np.array([i for i in range(self.nb) if i != 2])
        Pint = np.empty(self.nb)
        Pint[2] = self.Pv
        Pint[dry] = (Pb - self.Pv) * xb[dry] / xb[dry].sum()
        Cint = Pint / (K_B * self.T_inf)
        Cb = Nb / V
        dby = self.Dij / (Cint[:, None] + Cint[None, :])
        A = xb[None, :] / (np.maximum(1 - xb, 1e-12)[:, None] * dby)
        np.fill_diagonal(A, 0.0)
        Di = 1.0 / A.sum(axis=1)
        lm = np.sum(xb * self.lam / (self.phi * xb[None, :]).sum(axis=1))
        return Di, lm, Cint, Cb

    def rhs(self, t, y):
        R, Rd = y[0] * self.R0, y[1] * C_L
        T = min(max(y[2] * self.T_inf, 150.0), 2.0e5)
        einstein = self.mode == "einstein"
        Nm = np.maximum(y[3:], 0.0) * self.N0 + (0.0 if einstein else 1e-30)
        Nb = Nm if einstein else Nm[self.idx]
        Ntot = Nm.sum()
        V = 4 / 3 * np.pi * R ** 3
        Vt = 4 * np.pi * R ** 2 * Rd
        Pb = Ntot * K_B * T / V
        Di, lm, Cint, Cb = self._transport(Nb, V, Pb)
        cvb = einstein_cv(T, self.nb)
        kappa = lm / np.sum((cvb + K_B) * Cb)
        absRd = max(abs(Rd), 1e-30)
        l_diff = min(np.sqrt(R * Di[2] / absRd), R / np.pi)
        l_th = min(np.sqrt(R * kappa / absRd), R / np.pi)
        dNw = self.beta * 4 * np.pi * R ** 2 * Di[2] * (Cint[2] - Cb[2]) / l_diff        # molecole/s
        Qt = 4 * np.pi * R ** 2 * (self.T_inf - T) * lm / l_th
        dN = np.zeros_like(Nm)
        if einstein:
            dN[2] = dNw
            uT = einstein_u(T, self.nb)
            h_flow = uT[2] + K_B * T if dNw < 0 else self.h_inf[2]
            dEx = (h_flow - uT[2]) * dNw
            if self.gx is not None:
                g = self.gx
                for i in self.gx_idx:
                    p_i = min(Nm[i] * K_B * T / V, g["pcap"])
                    l_i = min(np.sqrt(R * g["D"][i] / absRd), R / np.pi)
                    dN[i] = g["beta"] * 4 * np.pi * R ** 2 * g["D"][i] * (g["c_inf"][i] - g["kH"][i] * p_i) / l_i * NA
                    dEx += ((uT[i] + K_B * T if dN[i] < 0 else self.h_inf[i]) - uT[i]) * dN[i]
            dT = (Qt - Pb * Vt + dEx) / np.sum(Nm * cvb)
        else:
            g = self.gas
            if not np.isfinite(Pb) or Pb <= 0:
                raise FloatingPointError(f"pressione non valida a t = {t:g}")
            Te = min(T, self.tcap)                       # i polinomi NASA estrapolati sono non fisici oltre ~5000 K: cp costante oltre Te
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
            dT = (Qt - Pb * Vt + h_flow * dNw - np.dot(umol, dN)) / np.sum(Nm * (cp - K_B))
        dPb = K_B * (T * dN.sum() + Ntot * dT) / V - Pb * Vt / V
        ph1, ph2, ph3 = 1 - Rd / C_L, 1 - Rd / (3 * C_L), 1 + Rd / C_L
        Rdd = (ph3 * (Pb - self.forcing(t)) / (ph1 * RHO_L * R) + dPb / (ph1 * RHO_L * C_L) - 4 * NU_L * Rd / (ph1 * R ** 2)
               - 2 * SIGMA / (ph1 * RHO_L * R ** 2) - 1.5 * ph2 * Rd ** 2 / (ph1 * R))
        out = np.empty_like(y)
        out[0], out[1], out[2], out[3:] = Rd / self.R0, Rdd / C_L, dT / self.T_inf, dN / self.N0
        return out

    # ------------------------------------------------------------------ integrazione
    def solve(self, t_end=None, n_cycles=5, rtol=1e-8, max_step=None, method="LSODA"):
        """Integra fino a t_end (s) oppure per n_cycles periodi acustici. rtol = 1e-8 e' la tolleranza usata per tutti i risultati del manoscritto."""
        if t_end is None:
            if self.period is None:
                raise ValueError("t_end obbligatorio se il forzante non e' periodico")
            t_end = n_cycles * self.period
        n = len(self.y0)
        atol = np.full(n, 1e-14); atol[:3] = 1e-8; atol[3:] = 1e-16
        sol = solve_ivp(self.rhs, [0.0, t_end], self.y0, method=method, rtol=rtol, atol=atol,
                        max_step=max_step or (self.period / 100 if self.period else 1e-6))
        t, R, T = sol.t, sol.y[0] * self.R0, sol.y[2] * self.T_inf
        N = sol.y[3:] * self.N0
        P = N.sum(axis=0) * K_B * T / (4 / 3 * np.pi * R ** 3)
        return Result(t=t, R=R, T=T, N=N, P=P, Rdot=sol.y[1] * C_L, species=self.species, status=int(sol.status), mode=self.mode)


def acoustic_bubble(comp, R0, f_kHz, PA_atm, **kw):
    """Scorciatoia per un nucleo in campo acustico (P0 = 1 atm)."""
    return Bubble(comp, R0, f_kHz=f_kHz, PA_atm=PA_atm, **kw)


def mix(y_co2, carrier="Ar"):
    """Composizione [Ar, N2, H2O, CO2] di un nucleo secco con frazione di CO2 y; il gas portante e' Ar o N2 e l'altro gas e' presente in traccia (1e-4)."""
    y = min(y_co2, 0.9999)
    major = max(1.0 - y - 1e-4, 0.0)
    return [major, 1e-4, 0.0, y] if carrier == "Ar" else [1e-4, major, 0.0, y]
