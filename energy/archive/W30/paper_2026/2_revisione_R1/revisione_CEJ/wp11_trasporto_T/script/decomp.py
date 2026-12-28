"""WP11: scomposizione dell'effetto: T di valutazione applicata solo alla conducibilita' (lam, eta, phi) oppure solo alla diffusivita' del vapore (D_ij), con T_e = T(t) ('gas') o (T+T_inf)/2 ('mean').
Sottoclasse di Bubble (non modifica il pacchetto): override di _transport. Verifica interna: parts='both' coincide con transport_T standard (differenza massima 0).
Casi: riferimento Ar y = 0.2 (26.5 kHz, 1.2 atm, R0 4.5 um, 300 K) e Henglein y = 0.2 beta = 1 (300 kHz, 3.22 bar, R0 5 um, 293.15 K); eos ideale e vdW. Solo dinamica (Tmax, Pmax, Rmin, vapore a Rmin).
Uso: python decomp.py  -> data/decomp.jsonl"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from cavbubble_T import Bubble, mix  # noqa: E402
from cavbubble_T.properties import K_B  # noqa: E402
from cavbubble_T.transport import transport_tables  # noqa: E402
from wp11_common import DATA, PA_H, dyn_summary  # noqa: E402


class BubbleSplit(Bubble):
    parts = "both"          # 'both' | 'lam' | 'D'

    def _transport(self, Nb, V, Pb, T=None):
        Te = T if self.transport_T == "gas" else 0.5 * (T + self.T_inf)
        eta_g, lam_g, D_g, phi_g = self._trT(Te)
        eta_a, lam_a, D_a, phi_a = self.eta, self.lam, self.Dij, self.phi
        use_lam = self.parts in ("both", "lam")
        use_D = self.parts in ("both", "D")
        lam, phi = (lam_g, phi_g) if use_lam else (lam_a, phi_a)
        Dij, TeD = (D_g, Te) if use_D else (D_a, self.T_inf)
        xb = (Nb + 1e-30) / (Nb + 1e-30).sum()
        dry = np.array([i for i in range(self.nb) if i != 2])
        Pint = np.empty(self.nb)
        Pint[2] = self.Pv
        Pint[dry] = (Pb - self.Pv) * xb[dry] / xb[dry].sum()
        Cint = Pint / (K_B * self.T_inf)
        Cb = Nb / V
        Ce = Pint / (K_B * TeD)
        dby = Dij / (Ce[:, None] + Ce[None, :])
        A = xb[None, :] / (np.maximum(1 - xb, 1e-12)[:, None] * dby)
        np.fill_diagonal(A, 0.0)
        Di = 1.0 / A.sum(axis=1)
        lm = np.sum(xb * lam / (phi * xb[None, :]).sum(axis=1))
        return Di, lm, Cint, Cb


CASES = {"ref_Ar_y0.2": dict(comp=mix(0.2, "Ar"), R0=4.5e-6, f=26.5, PA=1.2, TL=300.0),
         "hen_y0.2_b1": dict(comp=mix(0.2, "Ar"), R0=5e-6, f=300, PA=PA_H, TL=293.15)}


def job(a):
    case, eos, tm, parts = a
    c = CASES[case]
    b = BubbleSplit(c["comp"], c["R0"], f_kHz=c["f"], PA_atm=c["PA"], T_liquid=c["TL"], eos=eos, transport_T=tm)
    b.parts = parts
    r = b.solve(n_cycles=5, rtol=1e-8)
    return dict(case=case, eos=eos, tmode=tm, parts=parts, **dyn_summary(r))


if __name__ == "__main__":
    jobs = [(c, e, tm, p) for c in CASES for e in ("ideal", "vdw") for tm in ("gas", "mean") for p in ("both", "lam", "D")]
    with ProcessPoolExecutor(max_workers=2) as ex, open(DATA / "decomp.jsonl", "w", encoding="utf-8") as fh:
        for r in ex.map(job, jobs):
            fh.write(json.dumps(r) + "\n")
            fh.flush()
            print(r["case"], r["eos"], r["tmode"], r["parts"], round(r["Tmax"]), round(r["Pmax_Pa"] / 1e9, 3), round(r["Rmin_um"], 4), round(r["yH2O_Rmin"], 4), flush=True)
