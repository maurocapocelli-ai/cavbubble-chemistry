"""Pressione del liquido P_inf(t): acustica (sinusoidale) e idrodinamica (profilo venturi parametrico)."""
import numpy as np
from scipy.interpolate import PchipInterpolator

from .properties import RHO_L


def acoustic(P0_Pa, PA_atm, f_kHz):
    """P_inf(t) = P0 - PA sin(2 pi f t). Restituisce (funzione, periodo)."""
    w = 2 * np.pi * f_kHz * 1e3
    PA = PA_atm * 101325.0
    return (lambda t: P0_Pa - PA * np.sin(w * t)), 1.0 / (f_kHz * 1e3)


def hydrodynamic_profile(P_in, P_throat, P_down=101325.0, u_th=29.12, tau_ms=1.6, t_conv_ms=0.3, t_th_ms=0.1,
                         uFl=2.55, f_turb_kHz=4.55, t_tail_ms=0.5, dt=2e-6, p_min=-5e4):
    """Profilo di pressione lungo la traiettoria di una bolla in un dispositivo tipo venturi:
    convergente (P_in -> P_throat con raccordo coseno), gola (P_throat), diffusore (recupero lineare della pressione media
    da P_throat a P_down in tau, velocita' dalla legge di Bernoulli) con fluttuazione turbolenta di velocita' uFl sin(w t).
    La pressione e' limitata inferiormente a p_min (limite di tensione). Restituisce (funzione, t_fine, tabella (t, P))."""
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
            P[a] = P_throat + 0.5 * RHO_L * (u_th ** 2 - (u + uFl * np.sin(w * r)) ** 2)
            if r >= tau:
                P[a] = P_down + 0.5 * RHO_L * (u ** 2 - (u + uFl * np.sin(w * r)) ** 2)
    P = np.maximum(P, p_min)
    interp = PchipInterpolator(ts, P)           # interpolazione cubica monotona (come pchip del codice MATLAB)
    return (lambda t: float(interp(t))), float(ts[-1]), np.column_stack([ts, P])


def hydrodynamic_code(P_throat=4200.0, P_down=101325.0, tau=1.6e-3, u_th=29.12, uFl=2.55, f_turb_kHz=4.55):
    """Forzante idrodinamico del codice originale (cavparam = 2): recupero lineare della pressione media da P_throat a P_down in tau e velocita' di
    Bernoulli con fluttuazione turbolenta uFl sin(w t); il nucleo e' in equilibrio alla tensione di vapore (usare P_init = P_v).
    Restituisce (funzione, t_fine = tau)."""
    w = 2 * np.pi * f_turb_kHz * 1e3

    def forcing(t):
        Pm = P_throat + (P_down - P_throat) * t / tau
        u = np.sqrt((P_throat + 0.5 * RHO_L * u_th ** 2 - Pm) / (0.5 * RHO_L))
        return P_throat + 0.5 * RHO_L * u_th ** 2 - 0.5 * RHO_L * (u + uFl * np.sin(w * t)) ** 2
    return forcing, tau
