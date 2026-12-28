"""WP22: limite diluito (bolla debolmente forzata, PA = 0.3 atm, nessun collasso inerziale, T ~ T_liquido): saturazione del vapore p_w/Pv alla fine di cicli successivi per alpha crescente (HKS, HKS + diffusione) e per beta.
Atteso: alpha -> grande: p_w/Pv -> 1 (equilibrio alla parete); alpha -> 0: nessuno scambio (p_w/Pv resta ~ 0). Scrive log/test_dilute22.txt"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cavbubble_evap as cb  # noqa: E402

out = []


def log(s):
    print(s, flush=True)
    out.append(s)


comp = cb.mix(0.2)
Pv = cb.vapour_pressure(300.0)
log(f"PA = 0.3 atm, 26.5 kHz, R0 4.5 um, 300 K, Pv = {Pv:.1f} Pa; p_w/Pv = x_w Pb / Pv a fine di 1, 3 e 6 cicli (T_gas ~ T_liquido, quindi l'equilibrio HK e' p_w = Pv)")
for lab, kw in (("beta 0", dict(beta=0.0)), ("beta 1", dict(beta=1.0)), ("beta 1000", dict(beta=1000.0)),
                ("HKS a=1e-4", dict(vapour="hks", alpha_m=1e-4)), ("HKS a=1e-2", dict(vapour="hks", alpha_m=1e-2)), ("HKS a=0.04", dict(vapour="hks", alpha_m=0.04)),
                ("HKS a=1", dict(vapour="hks", alpha_m=1.0)), ("HKS a=100", dict(vapour="hks", alpha_m=100.0)),
                ("HKS+diff a=1", dict(vapour="hksd", alpha_m=1.0)), ("HKS+diff a=1e6", dict(vapour="hksd", alpha_m=1e6))):
    res = cb.Bubble(comp, 4.5e-6, f_kHz=26.5, PA_atm=0.3, T_liquid=300.0, **kw).solve(n_cycles=6)
    per = 1 / 26.5e3
    cells = []
    for k in (1, 3, 6):
        i = int(np.searchsorted(res.t, k * per)) - 1
        pw = res.N[2, i] / res.N[:, i].sum() * res.P[i]
        cells.append(f"{pw / Pv:7.3f}")
    # media sul quinto ciclo e valore massimo di p_w/Pv
    m = (res.t >= 5 * per) & (res.t <= 6 * per)
    pwt = res.N[2, m] / res.N[:, m].sum(axis=0) * res.P[m]
    log(f"  {lab:16s}: p_w/Pv a 1/3/6 cicli: {' '.join(cells)}   (6o ciclo: min {pwt.min() / Pv:.3f}, max {pwt.max() / Pv:.3f}); Tmax {res.T.max():.1f} K")
(HERE.parent / "log" / "test_dilute22.txt").write_text("\n".join(out), encoding="utf-8")
