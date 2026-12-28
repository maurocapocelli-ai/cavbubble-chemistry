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

from .eos import EOS, base_species, gri_species
from .forcing import acoustic
from .properties import C_L, IDX, K_B, MASS, NAV_KMOL, NA, NU_L, RHO_L, SIGMA, vapour_pressure

# WP10: liquido di Tait per l'equazione di Gilmore (acqua): p + B = (P_ref + B) (rho/rho_ref)^n
TAIT_N, TAIT_B, P_REF = 7.15, 3.046e8, 101325.0
MU_L = NU_L * RHO_L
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
    mass: np.ndarray = None      # kg/molecola per specie (WP1)
    b: np.ndarray = None         # m3/molecola, b_i di vdW (sempre presente, anche per eos='ideal': serve al diagnostico n*b)
    eos: str = "ideal"
    n_vfloor: int = 0            # numero di valutazioni con V - B limitato dal pavimento (0 = mai)
    liq: str = 'km'              # WP10: 'km' | 'gilmore' | 'gilmore_full'
    tait: tuple = (TAIT_N, TAIT_B)

    def V(self):
        return 4 / 3 * np.pi * self.R ** 3

    def rho_gas(self):
        """Densita' di massa del gas (kg/m3) = sum N_i m_i / V."""
        return (self.mass @ self.N) / self.V()

    def packing(self):
        """n * b_mix = sum N_i b_i / V (1 = tutto il volume e' volume escluso di vdW)."""
        return (self.b @ self.N) / self.V()

    def mach(self):
        """Numero di Mach della parete rispetto alla velocita' del suono del liquido (validita' di Keller-Miksis: < 1)."""
        return np.abs(self.Rdot) / C_L

    def c_wall(self):
        """WP10: velocita' del suono nel liquido a parete (Tait, alla pressione di liquido p_L = P_b - 2 sigma/R - 4 mu Rdot/R); per 'km' e' C_L costante."""
        if self.liq == 'km':
            return np.full_like(self.R, C_L)
        n, B = self.tait
        pL = self.P - 2 * SIGMA / self.R - 4 * MU_L * self.Rdot / self.R
        c0 = np.sqrt(n * (P_REF + B) / RHO_L)
        return c0 * (np.maximum(pL + B, 1e-3 * B) / (P_REF + B)) ** ((n - 1) / (2 * n))

    def mach_wall(self):
        """WP10: Mach di parete |Rdot|/c(p_L) (per 'km' = |Rdot|/C_L, come mach())."""
        return np.abs(self.Rdot) / self.c_wall()

    def profile(self):
        """Matrice (n, 8) [t, R, T, P, N_Ar, N_N2, N_H2O, N_CO2] nel formato usato dal post-processing chimico."""
        if self.N.shape[0] not in (4, 5):
            raise ValueError("profile() richiede la modalita' 'einstein' (4 o 5 specie)")
        return np.column_stack([self.t, self.R, self.T, self.P, self.N.T])


class Bubble:
    def __init__(self, comp, R0, forcing=None, f_kHz=None, PA_atm=None, P0=101325.0, P_init=None, T_liquid=300.0, Pv=None,
                 beta=1.0, mode="einstein", tcap=5000.0, period=None, gas_exchange=None, eos="ideal", mech="gri30", eos_params=None, liq="km", tait=(TAIT_N, TAIT_B)):
        """comp: frazioni molari iniziali [Ar, N2, H2O, CO2] (somma 1); R0 in m.
        forcing: funzione P_inf(t) (Pa), oppure f_kHz e PA_atm per l'onda acustica con pressione statica P0.
        P_init: pressione del liquido alla quale il nucleo e' in equilibrio (default P0); N0 = (P_init + 2 sigma/R0) V0/(k T_liquid).
        gas_exchange: None oppure dict(c_inf, kH, D, pcap, beta) per lo scambio dei gas disciolti (solo modalita' 'einstein'):
          c_inf (mol/m3), kH (mol/m3/Pa) e D (m2/s) per le specie (Ar, N2, H2O, CO2[, H2]) (il valore per H2O e' ignorato), pcap (Pa) limite della
          pressione parziale usata nella legge di Henry all'interfaccia, beta moltiplicatore del flusso."""
        self.mode, self.tcap, self.beta = mode, tcap, float(beta)
        self.mech, self.n_vfloor = mech, 0
        if liq not in ('km', 'gilmore', 'gilmore_full'):
            raise ValueError("liq deve essere 'km', 'gilmore' o 'gilmore_full'")
        self.liq, self.tait = liq, tuple(tait)
        if eos != "ideal" and gas_exchange is not None:
            raise ValueError("lo scambio dei gas disciolti e' implementato solo con eos='ideal'")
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
        if abs(comp.sum() - 1) > 1e-6:
            raise ValueError("le frazioni di comp devono sommare a 1")
        self.u_inf = einstein_u(self.T_inf, self.nb)
        self.h_inf = self.u_inf + K_B * self.T_inf
        if mode == "einstein":
            self.species = ("Ar", "N2", "H2O", "CO2", "H2")[:self.nb]
            self.y0 = np.concatenate([[1.0, 0.0, 1.0], comp])
            xfull = comp
            a_i, b_i = base_species(("AR", "N2", "H2O", "CO2", "H2")[:self.nb])
            self.mass_vec = MASS[:self.nb].copy()
        elif mode in ("nasa", "coupled"):
            import cantera as ct
            self.gas = ct.Solution(mech + ".yaml")
            names = self.gas.species_names
            self.idx = [names.index(s.upper()) for s in ("Ar", "N2", "H2O", "CO2", "H2")[:self.nb]]
            self.species = tuple(names)
            x = np.zeros(self.gas.n_species); x[self.idx] = comp
            self.y0 = np.concatenate([[1.0, 0.0, 1.0], x])
            self.chem = mode == "coupled"
            self._hw_inf = None
            xfull = x
            _, a_i, b_i, self.ab_info = gri_species(mech)
            self.mass_vec = np.asarray(self.gas.molecular_weights) / NAV_KMOL
        else:
            raise ValueError("mode deve essere 'einstein', 'nasa' o 'coupled'")
        if eos_params is not None:                 # a, b espliciti (per esempio zeri per i test)
            a_i, b_i = np.broadcast_to(np.asarray(eos_params["a"], float), np.shape(a_i)).copy(), np.broadcast_to(np.asarray(eos_params["b"], float), np.shape(b_i)).copy()
        self.eos = EOS(eos, a_i, b_i)
        self.N0 = self.eos.N_from_pressure(Pb0, V0, self.T_inf, xfull / xfull.sum(), K_B)     # eos ideale: Pb0 V0 /(k T), come nel codice originale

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
        eo = self.eos
        if eo.ideal:
            Pb, Vf, Sa = Ntot * K_B * T / V, V, 0.0
        else:
            B, Sa = float(eo.b @ Nm), float(eo.sqa @ Nm)
            Vf = V - B
            if Vf < 1e-4 * V:                      # pavimento numerico: il volume escluso non puo' superare il 99.99% di V (contato in n_vfloor)
                Vf = 1e-4 * V
                self.n_vfloor += 1
            Pb = Ntot * K_B * T / Vf - Sa * Sa / (V * V)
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
            if eo.kind == "vdw":                     # U = sum N u(T) - S^2/V  ->  termine di attrazione (vedi report)
                dEx += 2.0 * Sa * float(eo.sqa @ dN) / V - Sa * Sa * Vt / (V * V)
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
            num = Qt - Pb * Vt + h_flow * dNw - np.dot(umol, dN)
            if eo.kind == "vdw":
                num += 2.0 * Sa * float(eo.sqa @ dN) / V - Sa * Sa * Vt / (V * V)
            dT = num / np.sum(Nm * (cp - K_B))
        if eo.ideal:
            dPb = K_B * (T * dN.sum() + Ntot * dT) / V - Pb * Vt / V
        else:
            dPb = (K_B * (T * dN.sum() + Ntot * dT) / Vf - Ntot * K_B * T * (Vt - float(eo.b @ dN)) / (Vf * Vf)
                   - 2.0 * Sa * float(eo.sqa @ dN) / (V * V) + 2.0 * Sa * Sa * Vt / V ** 3)
        self._dPb = dPb                                  # per i test di coerenza
        if self.liq == "km":
            ph1, ph2, ph3 = 1 - Rd / C_L, 1 - Rd / (3 * C_L), 1 + Rd / C_L
            Rdd = (ph3 * (Pb - self.forcing(t)) / (ph1 * RHO_L * R) + dPb / (ph1 * RHO_L * C_L) - 4 * NU_L * Rd / (ph1 * R ** 2)
                   - 2 * SIGMA / (ph1 * RHO_L * R ** 2) - 1.5 * ph2 * Rd ** 2 / (ph1 * R))
        else:
            Rdd = self._gilmore(t, R, Rd, Pb, dPb)
        out = np.empty_like(y)
        out[0], out[1], out[2], out[3:] = Rd / self.R0, Rdd / C_L, dT / self.T_inf, dN / self.N0
        return out

    def _gilmore(self, t, R, Rd, Pb, dPb):
        """Equazione di Gilmore (Gilmore 1952; Keller-Kolodner) con entalpia di Tait:
          (1 - Rd/C) R Rdd + 3/2 (1 - Rd/(3C)) Rd^2 = (1 + Rd/C) H + (R/C)(1 - Rd/C) dH/dt,
          H = h(p_L) - h(P_inf(t)),  h(p) = n/(n-1) (P_ref+B)/rho_ref [((p+B)/(P_ref+B))^((n-1)/n) - 1],  C = c0 ((p_L+B)/(P_ref+B))^((n-1)/(2n)),
          p_L = P_b - 2 sigma/R - 4 mu Rd/R, rho(p) = rho_ref ((p+B)/(P_ref+B))^(1/n), c0^2 = n (P_ref+B)/rho_ref.
        'gilmore'      : dH/dt = (1/rho(p_L)) dP_b/dt (stessi termini trascurati del Keller-Miksis del codice: d(sigma, viscosita', P_inf)/dt non inclusi).
        'gilmore_full' : dH/dt completo: (1/rho(p_L)) dp_L/dt - (1/rho(P_inf)) dP_inf/dt, con d(4 mu Rd/R)/dt trattato in modo implicito in Rdd."""
        n, B = self.tait
        a = (n - 1) / n
        K = P_REF + B
        Pinf = self.forcing(t)
        pL = Pb - 2 * SIGMA / R - 4 * MU_L * Rd / R
        xL = max(pL + B, 1e-3 * B) / K
        xI = max(Pinf + B, 1e-3 * B) / K
        H = n / (n - 1) * K / RHO_L * (xL ** a - xI ** a)
        C = np.sqrt(n * K / RHO_L) * xL ** (a / 2)
        rho_w = RHO_L * xL ** (1 / n)
        lhs_extra = 0.0
        if self.liq == "gilmore":
            dH = dPb / rho_w
        else:
            dH = (dPb + 2 * SIGMA * Rd / R ** 2 + 4 * MU_L * Rd ** 2 / R ** 2) / rho_w
            h = 1e-5 * self.period if self.period else 1e-9
            dH -= (self.forcing(t + h) - self.forcing(t - h)) / (2 * h) / (RHO_L * xI ** (1 / n))
            lhs_extra = 4 * MU_L / (C * rho_w)
        return ((1 + Rd / C) * H + (R / C) * (1 - Rd / C) * dH - 1.5 * (1 - Rd / (3 * C)) * Rd ** 2) / ((1 - Rd / C) * (R + lhs_extra))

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
        V = 4 / 3 * np.pi * R ** 3
        eo = self.eos
        if eo.ideal:
            P = N.sum(axis=0) * K_B * T / V
        else:
            P = N.sum(axis=0) * K_B * T / np.maximum(V - eo.b @ N, 1e-4 * V) - (eo.sqa @ N) ** 2 / V ** 2
        return Result(t=t, R=R, T=T, N=N, P=P, Rdot=sol.y[1] * C_L, species=self.species, status=int(sol.status), mode=self.mode,
                      mass=self.mass_vec, b=eo.b_diag, eos=eo.kind, n_vfloor=self.n_vfloor, liq=self.liq, tait=self.tait)


def acoustic_bubble(comp, R0, f_kHz, PA_atm, **kw):
    """Scorciatoia per un nucleo in campo acustico (P0 = 1 atm)."""
    return Bubble(comp, R0, f_kHz=f_kHz, PA_atm=PA_atm, **kw)


def mix(y_co2, carrier="Ar"):
    """Composizione [Ar, N2, H2O, CO2] di un nucleo secco con frazione di CO2 y; il gas portante e' Ar o N2 e l'altro gas e' presente in traccia (1e-4)."""
    y = min(y_co2, 0.9999)
    major = max(1.0 - y - 1e-4, 0.0)
    return [major, 1e-4, 0.0, y] if carrier == "Ar" else [1e-4, major, 0.0, y]
