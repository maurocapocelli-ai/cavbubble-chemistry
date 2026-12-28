"""WP11: diagnostici di stabilita' e di ordine di grandezza (caso di riferimento Ar y=0.2, 26.5 kHz, 1.2 atm, R0 4.5 um, 300 K, eos ideale; e Henglein y=0.2 beta=1).
(1) coefficienti a T = Tmax rispetto ad ambient: lambda, D_H2O-Ar, kappa; (2) spessori di strato l_th, l_diff rispetto al limite R/pi nella finestra calda (T > 1000 K): frazione dei punti con il limite attivo;
(3) controllo di convergenza: rtol 1e-8 contro 1e-9 per Tmax/Pmax/Rmin; max_step. Scrive data/diag.json e stampa."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from cavbubble_T import Bubble, mix  # noqa: E402
from cavbubble_T.properties import K_B  # noqa: E402
from cavbubble_T.transport import einstein_cv  # noqa: E402
from wp11_common import DATA, PA_H  # noqa: E402

CASES = {"ref_Ar_y0.2": dict(comp=mix(0.2, "Ar"), R0=4.5e-6, f=26.5, PA=1.2, TL=300.0), "hen_y0.2_b1": dict(comp=mix(0.2, "Ar"), R0=5e-6, f=300, PA=PA_H, TL=293.15)}


def layers(b, r):
    """l_th, l_diff, R/pi, lambda, D(H2O) lungo la soluzione r (b = Bubble usata)."""
    out = []
    for i in range(len(r.t)):
        R, Rd, T = r.R[i], r.Rdot[i], r.T[i]
        Nb = np.maximum(r.N[:, i], 0.0)
        V = 4 / 3 * np.pi * R ** 3
        Di, lm, Cint, Cb = b._transport(Nb, V, r.P[i], T)
        kappa = lm / np.sum((einstein_cv(T, b.nb) + K_B) * Cb)
        a = max(abs(Rd), 1e-30)
        out.append((T, lm, Di[2], kappa, np.sqrt(R * kappa / a), np.sqrt(R * Di[2] / a), R / np.pi))
    return np.array(out)


def job(a):
    case, tm, rtol = a
    c = CASES[case]
    b = Bubble(c["comp"], c["R0"], f_kHz=c["f"], PA_atm=c["PA"], T_liquid=c["TL"], eos="ideal", transport_T=tm)
    r = b.solve(n_cycles=5, rtol=rtol)
    d = dict(case=case, tmode=tm, rtol=rtol, Tmax=float(r.T.max()), Pmax=float(r.P.max()), Rmin_um=float(r.R.min() * 1e6), npts=int(len(r.t)), status=int(r.status))
    if rtol == 1e-8:
        L = layers(b, r)
        hot = L[:, 0] > 1000.0
        ih = int(np.argmax(L[:, 0]))
        d.update(n_hot=int(hot.sum()), frac_lth_capped=float(np.mean(L[hot, 4] >= L[hot, 6] * 0.999)), frac_ldiff_capped=float(np.mean(L[hot, 5] >= L[hot, 6] * 0.999)),
                 at_Tmax=dict(T=float(L[ih, 0]), lam=float(L[ih, 1]), D_H2O=float(L[ih, 2]), kappa=float(L[ih, 3]), lth_over_cap=float(L[ih, 4] / L[ih, 6]), ldiff_over_cap=float(L[ih, 5] / L[ih, 6])),
                 lam_ambient=float(b.lam[0]), median_lth_over_cap_hot=float(np.median(L[hot, 4] / L[hot, 6])), median_ldiff_over_cap_hot=float(np.median(L[hot, 5] / L[hot, 6])))
    return d


if __name__ == "__main__":
    jobs = [(c, tm, rt) for c in CASES for tm in ("ambient", "gas", "mean") for rt in (1e-8, 1e-9)]
    with ProcessPoolExecutor(max_workers=2) as ex:
        res = list(ex.map(job, jobs))
    (DATA / "diag.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    for r in res:
        print(json.dumps(r))
