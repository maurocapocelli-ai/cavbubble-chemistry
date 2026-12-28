"""Proprieta' di trasporto del gas (Chapman-Enskog) valutate alla temperatura del liquido, e termodinamica di Einstein per le 4 specie di base."""
import numpy as np

from .properties import D_KIN, EPS_K, FI, K_B, MASS, THETA

_TH = THETA                    # (5, 4), zeri = modo assente
_MASK = _TH > 0


def einstein_u(T, nb=4):
    """Energia interna per molecola (J) delle 4 specie a temperatura T: kT [f/2 + sum x/(e^x - 1)], x = theta/T."""
    x = np.where(_MASK[:nb], _TH[:nb] / T, 1.0)
    vib = np.where(_MASK[:nb], x / np.expm1(x), 0.0).sum(axis=1)
    return K_B * T * (FI[:nb] / 2 + vib)


def einstein_cv(T, nb=4):
    """Calore specifico a volume costante per molecola (J/K) delle 4 specie."""
    x = np.where(_MASK[:nb], _TH[:nb] / T, 1.0)
    vib = np.where(_MASK[:nb], x * x * np.exp(x) / np.expm1(x) ** 2, 0.0).sum(axis=1)
    return K_B * (FI[:nb] / 2 + vib)


def transport_tables(T_inf, nb=4):
    """Viscosita' eta_i, conducibilita' lambda_i (Eucken modificata), prodotto densita'*diffusivita' binario (nD)_ij e matrice di Wilke Phi_ij."""
    n = nb
    EPS, DK, M, F = EPS_K[:nb], D_KIN[:nb], MASS[:nb], FI[:nb]
    Tr = T_inf / EPS
    om22 = -34.90317 + 0.83841 * Tr ** -0.73653 + 35.6314 * Tr ** -0.00109
    eta = (5 / 16) * np.sqrt(np.pi * M * K_B * T_inf) / (np.pi * DK ** 2 * om22)
    lam = (15 / 4) * (K_B / M) * eta * ((4 / 15) * (F / 2) + 3 / 5)
    Dij = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            Tr2 = T_inf / np.sqrt(EPS[i] * EPS[j])
            om11 = -34.8998 + 0.69463 * Tr2 ** -0.825232 + 35.63592 * Tr2 ** -0.00146
            tau = 2 * M[i] * M[j] / (M[i] + M[j])
            d_eff = 0.5 * (DK[i] + DK[j])
            Dij[i, j] = (3 / 8) * np.sqrt(np.pi * K_B * T_inf / tau) / (np.pi * d_eff ** 2 * om11)
    m3 = M[:, None] / M[None, :]
    phi = (1 + (eta[:, None] / eta[None, :]) ** 0.5 * m3 ** -0.25) ** 2 / np.sqrt(8 * (1 + m3))
    return eta, lam, Dij, phi


class TransportAtT:
    """WP11: stesse formule di `transport_tables`, vettorializzate e valutabili a ogni temperatura T (K) (Chapman-Enskog: eta ~ sqrt(T)/Omega22(T*),
    Eucken modificata, (nD)_ij ~ sqrt(T)/Omega11(T*), cioe' D ~ T^1.5/P a P fissa; Wilke con il rapporto eta_i/eta_j alla stessa T).
    Restituisce (eta, lam, nD_ij, phi) con le stesse convenzioni di `transport_tables`. Usata solo con transport_T != 'ambient'."""

    def __init__(self, nb=4):
        self.EPS, self.DK, self.M, self.F = EPS_K[:nb], D_KIN[:nb], MASS[:nb], FI[:nb]
        self.sq_eps = np.sqrt(self.EPS[:, None] * self.EPS[None, :])
        self.tau = 2 * self.M[:, None] * self.M[None, :] / (self.M[:, None] + self.M[None, :])
        self.d_eff2 = (0.5 * (self.DK[:, None] + self.DK[None, :])) ** 2
        self.m3 = self.M[:, None] / self.M[None, :]
        self.phi_den = np.sqrt(8 * (1 + self.m3))
        self.lam_fac = (15 / 4) * (K_B / self.M) * ((4 / 15) * (self.F / 2) + 3 / 5)

    def __call__(self, T):
        Tr = T / self.EPS
        om22 = -34.90317 + 0.83841 * Tr ** -0.73653 + 35.6314 * Tr ** -0.00109
        eta = (5 / 16) * np.sqrt(np.pi * self.M * K_B * T) / (np.pi * self.DK ** 2 * om22)
        lam = self.lam_fac * eta
        Tr2 = T / self.sq_eps
        om11 = -34.8998 + 0.69463 * Tr2 ** -0.825232 + 35.63592 * Tr2 ** -0.00146
        Dij = (3 / 8) * np.sqrt(np.pi * K_B * T / self.tau) / (np.pi * self.d_eff2 * om11)
        phi = (1 + (eta[:, None] / eta[None, :]) ** 0.5 * self.m3 ** -0.25) ** 2 / self.phi_den
        return eta, lam, Dij, phi
