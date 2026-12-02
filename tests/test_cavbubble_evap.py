"""Tests of cavbubble_evap.py (non-equilibrium water exchange).

Run (from the repository root): python tests/test_cavbubble_evap.py        (about 1-2 min)   or   pytest tests/test_cavbubble_evap.py

What is checked
  1. vapour='beta' (default) reproduces cavbubble.py bit for bit (reference bubble, ideal and van der Waals gas, beta = 1 and 0.3).
  2. alpha_m = 0 (Hertz-Knudsen and series closure) is identical to beta = 0.
  3. Series closure with a very large alpha_m tends to the original model (same beta).
  4. The flux is zero at the Hertz-Knudsen equilibrium and has the right sign on both sides; a dry nucleus takes up water.
  5. Water-mass closure: the time integral of the flux equals the change of the water content; the dry gases do not change.
  6. The Schrage option equals the Hertz-Knudsen flux with alpha_eff = 2 alpha/(2 - alpha)."""
import sys
import unittest
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import cavbubble as co  # noqa: E402
import cavbubble_evap as cb  # noqa: E402

KW = dict(f_kHz=26.5, PA_atm=1.2, T_liquid=300.0)
R0 = 4.5e-6
KEYS = ("t", "R", "T", "N", "P", "Rdot")


def same(ra, rb):
    return all(np.array_equal(getattr(ra, k), getattr(rb, k)) for k in KEYS)


class TestEvap(unittest.TestCase):
    comp = cb.mix(0.2)

    def run_ev(self, n_cycles=5, **kw):
        return cb.Bubble(self.comp, R0, **KW, **kw).solve(n_cycles=n_cycles)

    def test_beta_identical_to_release(self):
        for eos in ("ideal", "vdw"):
            for beta in (1.0, 0.3):
                ra = co.Bubble(self.comp, R0, **KW, eos=eos, beta=beta).solve(n_cycles=5)
                rb = cb.Bubble(self.comp, R0, **KW, eos=eos, beta=beta).solve(n_cycles=5)
                self.assertTrue(same(ra, rb), (eos, beta))

    def test_alpha_zero_is_beta_zero(self):
        r0 = self.run_ev(beta=0.0)
        self.assertTrue(same(r0, self.run_ev(vapour="hks", alpha_m=0.0)))
        self.assertTrue(same(r0, self.run_ev(vapour="hksd", alpha_m=0.0)))

    def test_series_closure_large_alpha(self):
        ra = self.run_ev(beta=1.0)
        rb = self.run_ev(vapour="hksd", alpha_m=1e9, beta=1.0)
        self.assertLess(abs(rb.T.max() / ra.T.max() - 1), 1e-6)

    def test_flux_zero_at_equilibrium_and_sign(self):
        bb = cb.Bubble(self.comp, R0, **KW, vapour="hks", alpha_m=0.3)
        Pb, V, R, T = 1.0e5, 1.0e-16, R0, bb.T_inf                      # gas at the liquid temperature
        dry = 3.0e-15
        w_eq = dry * bb.Pv / (Pb - bb.Pv)                                 # water amount with p_w = Pv
        nm = lambda w: np.array([dry / 3, dry / 3, w, dry / 3])
        f = lambda w: bb._evap_flux(R, T, V, Pb, nm(w), 2e-9, 0.0, 0.0, 1e-7)
        self.assertLess(abs(f(w_eq)), 1e-9 * abs(f(0.0)))
        self.assertGreater(f(0.5 * w_eq), 0.0)                            # undersaturated: evaporation
        self.assertLess(f(2.0 * w_eq), 0.0)                               # supersaturated: condensation
        self.assertGreater(f(0.0), 0.0)                                   # dry nucleus takes up water

    def test_mass_closure(self):
        for kw in (dict(vapour="hks", alpha_m=0.3), dict(vapour="hksd", alpha_m=0.3), dict(vapour="hks", alpha_m=0.3, eos="vdw")):
            bb = cb.Bubble(self.comp, R0, **KW, **kw)
            n = len(bb.y0)

            def f(t, Y):
                d = bb.rhs(t, Y[:n])
                return np.append(d, d[5] * bb.N0)          # accumulator of dNw/dt (y[5] is N_w/N0)

            atol = np.full(n + 1, 1e-14)
            atol[:3] = 1e-8
            atol[3:n] = 1e-16
            atol[n] = 1e-2
            sol = solve_ivp(f, [0.0, 2 * bb.period], np.append(bb.y0, 0.0), method="LSODA", rtol=1e-10, atol=atol, max_step=bb.period / 100)
            Y = sol.y
            dNw = (Y[5, -1] - Y[5, 0]) * bb.N0
            self.assertLess(abs(Y[n, -1] / dNw - 1), 1e-5, kw)
            for j in (0, 1, 3):
                self.assertLess(abs(Y[3 + j, -1] - Y[3 + j, 0]) / max(Y[3 + j, 0], 1e-30), 1e-6, (kw, j))

    def test_schrage_option(self):
        ra = self.run_ev(vapour="hks", alpha_m=0.5, evap_opts=dict(schrage=True))
        rb = self.run_ev(vapour="hks", alpha_m=2 * 0.5 / (2 - 0.5))
        self.assertTrue(same(ra, rb))


if __name__ == "__main__":
    unittest.main(verbosity=2)
