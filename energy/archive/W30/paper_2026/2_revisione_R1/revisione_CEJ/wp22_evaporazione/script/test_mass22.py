"""WP22: chiusura di massa dell'acqua con il flusso HKS (sostituisce la sezione 4 di test_evap22.py, il cui campionamento dell'integrale era troppo grossolano al collasso).
Il sistema e' esteso con l'accumulatore Q = integral(dN_w/dt dt), integrato con rtol 1e-10; si confronta Q con N_w(fine) - N_w(0) e si verifica che i gas secchi non cambino.
Poi: bilancio del vapore netto alla parete a lungo termine (un ciclo periodico: evaporato - condensato = 0 su cicli ripetuti). Scrive log/test_mass22.txt"""
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cavbubble_evap as cb  # noqa: E402

out = []


def log(*a):
    print(*a, flush=True)
    out.append(" ".join(str(x) for x in a))


comp = cb.mix(0.2)
for label, kw in (("hks alpha 0.04", dict(vapour="hks", alpha_m=0.04)), ("hks alpha 0.3, vdW", dict(vapour="hks", alpha_m=0.3, eos="vdw")), ("hks alpha 1", dict(vapour="hks", alpha_m=1.0)),
                  ("hksd alpha 0.3", dict(vapour="hksd", alpha_m=0.3)), ("beta 1 (originale)", dict(beta=1.0))):
    bb = cb.Bubble(comp, 4.5e-6, f_kHz=26.5, PA_atm=1.2, T_liquid=300.0, **kw)
    n = len(bb.y0)

    def f(t, Y):
        d = bb.rhs(t, Y[:n])
        return np.append(d, d[5] * bb.N0)

    atol = np.full(n + 1, 1e-14); atol[:3] = 1e-8; atol[3:n] = 1e-16; atol[n] = 1e-2
    sol = solve_ivp(f, [0.0, 3 * bb.period], np.append(bb.y0, 0.0), method="LSODA", rtol=1e-10, atol=atol, max_step=bb.period / 100)
    Y = sol.y
    dNw = (Y[5, -1] - Y[5, 0]) * bb.N0
    Q = Y[n, -1]
    dry = max(abs(Y[3 + j, -1] - Y[3 + j, 0]) / max(Y[3 + j, 0], 1e-30) for j in (0, 1, 3))
    log(f"  {label:22s}: N_w(fine) - N_w(0) = {dNw:.6e}; integrale del flusso = {Q:.6e}; scarto relativo {abs(Q / dNw - 1):.1e}; gas secchi: variazione relativa max {dry:.1e}; N_w/N0 massimo {Y[5].max():.3e}")
    # periodicita': variazione netta di N_w sull'ultimo ciclo rispetto al flusso lordo (condensato + evaporato) dello stesso ciclo
    t = sol.t
    m = t >= 2 * bb.period
    dn = Y[5, m][-1] - Y[5, m][0]
    log(f"      ultimo ciclo: variazione netta di N_w {dn * bb.N0:.3e} molecole su {Y[5, m].max() * bb.N0:.3e} presenti al massimo (cicli successivi periodici se piccola)")
(HERE.parent / "log").mkdir(exist_ok=True)
(HERE.parent / "log" / "test_mass22.txt").write_text("\n".join(out), encoding="utf-8")
