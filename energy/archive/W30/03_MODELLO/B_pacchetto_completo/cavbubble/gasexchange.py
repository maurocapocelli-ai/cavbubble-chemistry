"""Composizione di regime del nucleo per scambio dei gas disciolti (diffusione attraverso lo strato di parete, legge di Henry all'interfaccia).

A raggio ambiente R0 fisso la bolla non e' in equilibrio di massa totale: si cerca la composizione y (frazioni dei gas secchi) per cui il flusso netto
di ciascuna specie, nell'ultimo ciclo, e' proporzionale a y_i (la composizione non cambia piu', mentre il contenuto totale cresce o cala).
Equazione: dy_i/dn = (DN_i - y_i sum DN)/N_secco, con DN_i la variazione per ciclo; punto fisso trovato con Newton (jacobiano alle differenze finite)."""
import numpy as np

from .dynamics import Bubble
from .properties import henry_solubility

SP = ("Ar", "N2", "H2O", "CO2", "H2")
# diffusivita' in acqua a 298 K (m2/s) (approssimate); scalate con T/eta
_D298 = {"Ar": 2.0e-9, "N2": 1.9e-9, "CO2": 1.9e-9, "H2": 4.5e-9, "H2O": 0.0}


def _eta_water(T):
    return 2.414e-5 * 10 ** (247.8 / (T - 140.0))


def exchange_parameters(gas_fractions, T_liquid, P_gas=1.1e5, nb=5, pcap=1e7, beta=1.0):
    """c_inf = kH x P_gas per ogni gas; kH da henry_solubility (mol/(L atm) -> mol/m3/Pa)."""
    c, kH, D = np.zeros(nb), np.zeros(nb), np.zeros(nb)
    for i, s in enumerate(SP[:nb]):
        if s == "H2O":
            continue
        kH[i] = henry_solubility(s, T_liquid) * 1000.0 / 101325.0
        c[i] = kH[i] * gas_fractions.get(s, 0.0) * P_gas
        D[i] = _D298[s] * (T_liquid / 298.15) * (_eta_water(298.15) / _eta_water(T_liquid))
    return dict(c_inf=c, kH=kH, D=D, pcap=pcap, beta=beta)


def _cycle_exchange(y, gx, R0, f_kHz, PA, P0, T, n_cycles, rtol=1e-6, avg_cycles=1):
    """DN_i (molecole per ciclo, gas secchi) e N secco all'inizio dell'ultimo ciclo, per la composizione secca y (len nb, y[2] = 0)."""
    b = Bubble(list(y), R0, f_kHz=f_kHz, PA_atm=PA, P0=P0, T_liquid=T, gas_exchange=gx)
    r = b.solve(n_cycles=n_cycles, rtol=rtol)
    per = 1.0 / (f_kHz * 1e3)
    t0 = r.t[-1] - avg_cycles * per
    N0 = np.array([np.interp(t0, r.t, r.N[i]) for i in range(r.N.shape[0])])
    DN = (r.N[:, -1] - N0) / avg_cycles
    dry = [i for i in range(len(y)) if i != 2]
    return DN[dry], N0[dry].sum(), dict(Tmax=float(r.T.max()), status=r.status)


def steady_composition(gas_fractions, T_liquid, R0, f_kHz, PA_atm, P0=1.1e5, pcap=1e7, beta=1.0, y_init=None, n_cycles=16, gtol=2e-6, max_iter=6, rtol=1e-7, avg_cycles=8,
                       verbose=False):
    """Composizione secca di regime [Ar, N2, H2O=0, CO2, H2] (len 5). gas_fractions: frazioni molari del gas sopra il liquido (dict). Restituisce (y, info)."""
    nb = 5
    gx = exchange_parameters(gas_fractions, T_liquid, P0, nb, pcap, beta)
    sp = [i for i in range(nb) if i != 2 and gas_fractions.get(SP[i], 0.0) > 0]          # specie presenti nel gas sopra il liquido
    if y_init is None:
        w = np.array([gas_fractions.get(SP[i], 0.0) for i in sp])
        ys = w / w.sum()
    else:
        ys = np.array([y_init[i] for i in sp])
        ys = ys / ys.sum()

    def full(v):
        y = np.zeros(nb)
        y[sp] = v
        return y

    dry = [i for i in range(nb) if i != 2]
    pos = [dry.index(i) for i in sp]

    def G(v):
        DN, Nd, inf = _cycle_exchange(full(v), gx, R0, f_kHz, PA_atm, P0, T_liquid, n_cycles, rtol, avg_cycles)
        return (DN[pos] - v * DN.sum()) / Nd, inf, DN, Nd

    ys = np.clip(ys, 1e-9, None)
    ys /= ys.sum()
    hist = []
    it = 0
    for it in range(max_iter):
        g0, inf, DN, Nd = G(ys)
        hist.append((ys.copy(), g0.copy(), float(DN.sum() / Nd)))
        if verbose:
            print(it, np.round(ys, 5), "G=", np.round(g0, 9), "dN_tot/N per ciclo=%.2e" % (DN.sum() / Nd), "Tmax=%.0f" % inf["Tmax"], flush=True)
        if np.max(np.abs(g0)) < gtol:
            break
        n = len(sp)
        free = n - 1
        J = np.zeros((free, free))
        for k in range(free):
            e = ys.copy()
            h = max(0.02 * ys[k], 1e-4)
            e[k] += h
            e[-1] -= h
            gk = G(e)[0]
            J[:, k] = (gk[:free] - g0[:free]) / h
        try:
            dy = np.linalg.solve(J, -g0[:free])
        except np.linalg.LinAlgError:
            break
        step = 1.0
        new = ys.copy(); new[:free] += step * dy; new[-1] = 1 - new[:free].sum()
        while (new < 1e-9).any() and step > 1e-3:
            step *= 0.5
            new = ys.copy(); new[:free] += step * dy; new[-1] = 1 - new[:free].sum()
        new = np.clip(new, 1e-9, None)
        ys = new / new.sum()
    return full(ys), dict(iterations=it + 1, history=hist, gx=gx, species=[SP[i] for i in sp])
