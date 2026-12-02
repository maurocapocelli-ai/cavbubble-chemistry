"""Tests of cavbubble.py.

Run (from the repository root; no installation needed):
    python tests/test_cavbubble.py            quick set, about 2 min
    python tests/test_cavbubble.py --full     adds the cs/pr reference bubbles, the rebound chemistry, the a = b = 0 limit and the high-T mechanism (about 5 min)
    pytest tests                              the same functions (quick set; CAVBUBBLE_FULL=1 for the full set); pytest is optional

What is checked
  1. Regression, bit for bit: the trajectories (t, R, T, N, P, Rdot) of the three reference bubbles of Table 3 with eos='ideal' and eos='vdw' are
     identical to the stored arrays of tests/reference_trajectories.npz, which were produced by the code of the article before the 'cs' and 'pr'
     equations were added. Bitwise equality holds for the same platform and library versions (see README: tested versions); on another machine set
     CAVBUBBLE_RTOL=1e-6 to compare with a relative tolerance instead.
  2. Reference values (tests/reference_values.json): peak values, minimum radius, density and the post-collapse yields of CO, H2, OH.
  3. Table 3 of the article (values in cavbubble.TAB3).
  4. Dilute limit: with constants scaled by 1e-6 every real-gas equation recovers the ideal gas.
  5. Energy consistency (adiabatic compression without exchanges: dU = W) and dP/dt against a finite difference, for all equations of state.
  6. Properties of the Carnahan-Starling and Peng-Robinson implementations (series, derivatives, thermodynamic identity, continuity of alpha).
  7. Critical constants against Cantera's data file, unphysical-collapse flags, Bernoulli-consistent profile, error messages."""
import json
import os
import re
import sys
import time
import unittest
from functools import lru_cache
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import cavbubble as cb  # noqa: E402

FULL = "--full" in sys.argv or os.environ.get("CAVBUBBLE_FULL") == "1"
RTOL_ENV = os.environ.get("CAVBUBBLE_RTOL")          # None: exact equality of the trajectories
REF = json.loads((HERE / "reference_values.json").read_text(encoding="utf-8"))
TRAJ = np.load(HERE / "reference_trajectories.npz")
CASES = {"Ar_y0.2": cb.mix(0.2, "Ar"), "N2_y0.2": cb.mix(0.2, "N2"), "CO2rich_y0.9": [0.05, 0.05, 0.0, 0.9]}
LABEL = {"Ar_y0.2": "Ar, y = 0.2", "N2_y0.2": "N2, y = 0.2", "CO2rich_y0.9": "CO2-rich, y = 0.9"}
KW = dict(f_kHz=26.5, PA_atm=1.2, T_liquid=300.0)


class Skip(unittest.SkipTest):          # recognised as a skip by pytest too
    pass


def need_full():
    if not FULL:
        raise Skip("full set only (--full or CAVBUBBLE_FULL=1)")


def rel(a, b):
    return abs(a / b - 1.0)


_RUNS = {}


def _solve(key):
    case, eos = key
    return key, cb.Bubble(CASES[case], 4.5e-6, eos=eos, **KW).solve(n_cycles=5)


def prefetch(keys):
    """Solve the missing (case, eos) runs in parallel worker processes (CAVBUBBLE_WORKERS, default 4; 1 = serial). The results are identical to a serial run."""
    keys = [k for k in keys if k not in _RUNS]
    n = min(int(os.environ.get("CAVBUBBLE_WORKERS", "4")), len(keys))
    if n > 1:
        try:
            from concurrent.futures import ProcessPoolExecutor
            with ProcessPoolExecutor(max_workers=n) as ex:
                _RUNS.update(dict(ex.map(_solve, keys)))
        except Exception as err:  # noqa: BLE001  (e.g. no multiprocessing available: fall back to serial runs)
            print("parallel prefetch failed, running serially:", type(err).__name__, err, flush=True)


def run(case, eos):
    if (case, eos) not in _RUNS:
        _RUNS[(case, eos)] = _solve((case, eos))[1]
    return _RUNS[(case, eos)]


@lru_cache(maxsize=None)
def chem(case, eos, mode, dens="P"):
    return cb.post_collapse(run(case, eos).profile(), mode, density_from=dens)


# ------------------------------------------------------------------------------------------------------------ 1. regression
def test_regression_trajectories_ideal_and_vdw():
    """Bit-for-bit equality of t, R, T, N, P, Rdot of the 3 reference bubbles, ideal gas and van der Waals gas."""
    prefetch([(c, e) for c in CASES for e in ("ideal", "vdw")])
    for case in CASES:
        for eos in ("ideal", "vdw"):
            r = run(case, eos)
            assert r.status == 0 and r.n_vfloor == 0, (case, eos)
            for k in ("t", "R", "T", "N", "P", "Rdot"):
                a, b = getattr(r, k), TRAJ[f"{case}__{eos}__{k}"]
                assert a.shape == b.shape, (case, eos, k, a.shape, b.shape)
                if RTOL_ENV is None:
                    assert np.array_equal(a, b), (case, eos, k, "not bit-identical; max |diff| = %.3e" % np.max(np.abs(a - b)))
                else:
                    assert np.allclose(a, b, rtol=float(RTOL_ENV), atol=1e-300), (case, eos, k)


def test_reference_values_ideal_and_vdw():
    for eos, tol in (("ideal", 1e-9), ("vdw", 1e-6)):
        for case, ref in REF[eos].items():
            r = run(case, eos)
            ic = int(np.argmin(r.R))
            assert rel(r.T.max(), ref["Tmax_K"]) < tol and rel(r.P.max(), ref["Pmax_Pa"]) < tol and rel(r.R.min(), ref["Rmin_m"]) < tol, (eos, case)
            if eos == "vdw":
                assert rel(r.rho_gas()[ic], ref["rho_Rmin"]) < tol and rel(r.packing().max(), ref["packing_max_all"]) < tol, case
            suffix = "" if eos == "ideal" else "_P"
            for sp in ("CO", "H2", "OH"):
                assert rel(chem(case, eos, "frozen")["mol_" + sp], ref[f"{sp}_frozen{suffix}"]) < tol, (eos, case, sp)


def test_chemistry_rebound_and_density_from_V():
    need_full()
    for eos, tol in (("ideal", 1e-9), ("vdw", 1e-6)):
        for case, ref in REF[eos].items():
            for mode in ("frozen", "rebound"):
                for dens in ("P",) if eos == "ideal" else ("P", "V"):
                    suffix = "" if eos == "ideal" else f"_{dens}"
                    for sp in ("CO", "H2", "OH"):
                        assert rel(chem(case, eos, mode, dens)["mol_" + sp], ref[f"{sp}_{mode}{suffix}"]) < tol, (eos, case, mode, dens, sp)
    a, b = cb.post_collapse(run("Ar_y0.2", "ideal").profile(), "replay"), chem("Ar_y0.2", "ideal", "rebound")      # 'replay' is an alias
    assert a["mol_CO"] == b["mol_CO"] and a["mode"] == "rebound"


def test_cs_and_pr_reference_bubbles():
    need_full()
    prefetch([(c, e) for c in CASES for e in ("cs", "pr")])
    for eos in ("cs", "pr"):
        for case, ref in REF[eos].items():
            r = run(case, eos)
            cf = cb.collapse_flags(r)
            assert rel(r.T.max(), ref["Tmax_K"]) < 1e-6 and rel(r.P.max(), ref["Pmax_Pa"]) < 1e-6 and rel(r.R.min(), ref["Rmin_m"]) < 1e-6, (eos, case)
            assert rel(cf["rho_min_kgm3"], ref["rho_Rmin"]) < 1e-6 and rel(cf["eosfrac_max"], ref["eosfrac_max"]) < 1e-6, (eos, case)
            assert cf["nonphysical"] == ref["nonphysical"] and cf["beyond_validity"] == ref["beyond_validity"], (eos, case)
            assert r.status == 0 and r.n_vfloor == 0 and cf["mach_max"] < 1.0
            for sp in ("CO", "H2", "OH"):
                assert rel(chem(case, eos, "frozen", "V")["mol_" + sp], ref[f"{sp}_frozen_V"]) < 1e-6, (eos, case, sp)


# ------------------------------------------------------------------------------------------------------------ 2. Table 3
def test_table3_of_the_article():
    for case, label in LABEL.items():
        for eos in ("ideal", "vdw"):
            T3, P3, rho3 = cb.TAB3[label][eos]
            r, cf = run(case, eos), cb.collapse_flags(run(case, eos))
            assert abs(r.T.max() - T3) < 1.0 and abs(r.P.max() / 1e9 - P3) < 0.0101 and abs(cf["rho_min_kgm3"] - rho3) < 1.5, (case, eos)


# ------------------------------------------------------------------------------------------------------------ 3. limits and consistency
def test_dilute_limit_recovers_ideal_gas():
    """Constants scaled by 1e-6: cs, vdw, pr and hardcore give the ideal-gas peak temperature and pressure (a weakly driven bubble, no collapse)."""
    comp = cb.mix(0.2)
    kw = dict(f_kHz=26.5, PA_atm=0.3)
    base = cb.Bubble(comp, 4.5e-6, **kw).solve(n_cycles=2)
    a4, b4 = cb.base_species(("AR", "N2", "H2O", "CO2"))
    eps = 1e-6
    for eos in ("hardcore", "vdw", "cs", "pr"):
        opts = dict(eos_opts=dict(a_scale=eps, b_scale=eps)) if eos == "pr" else dict(eos_params=dict(a=a4 * eps, b=b4 * eps))
        r = cb.Bubble(comp, 4.5e-6, eos=eos, **kw, **opts).solve(n_cycles=2)
        # T_max to 1e-6; P_max and R_max to 3e-5 (different code path: the adaptive integrator takes different steps, rtol = 1e-8)
        assert rel(r.T.max(), base.T.max()) < 1e-6 and rel(r.P.max(), base.P.max()) < 3e-5 and rel(r.R.max(), base.R.max()) < 3e-5, eos


def test_zero_constants_recover_ideal_gas_collapse():
    """a = b = 0 in a strongly collapsing bubble: T_max to 1e-6, P_max and R_min to 1e-5 (different code path, equivalent equations)."""
    need_full()
    base = run("Ar_y0.2", "ideal")
    for eos in ("vdw", "hardcore", "cs"):
        r = cb.Bubble(CASES["Ar_y0.2"], 4.5e-6, eos=eos, eos_params=dict(a=0.0, b=0.0), **KW).solve(n_cycles=5)
        assert rel(r.T.max(), base.T.max()) < 1e-6 and rel(r.P.max(), base.P.max()) < 1e-5 and rel(r.R.min(), base.R.min()) < 1e-5, eos


def _dp_test(mode, eos, state, nb):
    """dP/dt of the right-hand side against a finite difference along the flow of the ODE, with vapour exchange active."""
    b_ = cb.Bubble([0.5, 1e-4, 0.1, 0.4 - 1e-4], 4.5e-6, f_kHz=26.5, PA_atm=1.2, mode=mode, eos=eos, beta=1.0)
    y = b_.y0.copy()
    R, Rd, T = state
    y[0], y[1], y[2] = R / b_.R0, Rd / cb.C_L, T / b_.T_inf
    b_.N0 = nb * 4 / 3 * np.pi * R ** 3 / float(b_.eos.b_diag @ (b_.y0[3:] / b_.y0[3:].sum()))      # van der Waals n*b = nb
    eo = b_.eos

    def P_of(yy):
        N = yy[3:] * b_.N0 + (0 if mode == "einstein" else 1e-30)
        V = 4 / 3 * np.pi * (yy[0] * b_.R0) ** 3
        T_ = yy[2] * b_.T_inf
        if eo.kind in ("cs", "pr"):
            return float(eo.pressure(N, V, T_))
        return N.sum() * cb.K_B * T_ / (V - eo.b @ N) - (eo.sqa @ N) ** 2 / V ** 2
    d = b_.rhs(0.0, y)
    big = y > 1e-6 * y.max()
    h = 1e-7 / np.max(np.abs(d[big] / y[big]))
    return b_._dPb, (P_of(y + h * d) - P_of(y - h * d)) / (2 * h)


def test_dPdt_against_finite_difference():
    states = ((0.3, (1.5e-6, -80.0, 3000.0)), (0.8, (0.8e-6, 5.0, 4500.0)), (0.5, (1.0e-6, -30.0, 6500.0)))
    for mode in ("einstein", "coupled"):
        for eos in ("hardcore", "vdw", "cs", "pr"):
            if mode == "coupled" and eos == "hardcore":
                continue
            for nb, st in states:
                dP, num = _dp_test(mode, eos, st, nb)
                assert abs(dP / num - 1.0) < 1e-4, (mode, eos, st, dP, num)


def _adiabatic_defect(eos, Rf):
    """(Delta U - W)/Delta U in a prescribed adiabatic compression 4.5 um -> Rf in 2 us without heat or mass exchange (U = sum N u(T) + U_res)."""
    from scipy.integrate import solve_ivp
    bb = cb.Bubble([0.6 - 1e-4, 1e-4, 0.0, 0.4], 4.5e-6, f_kHz=26.5, PA_atm=1.2, eos=eos, beta=0.0)
    bb.lam = bb.lam * 1e-24                                                       # conduction off
    R0, tau = 4.5e-6, 2e-6
    Rt = lambda t: Rf + (R0 - Rf) * 0.5 * (1 + np.cos(np.pi * min(t, tau) / tau))
    Rdt = lambda t: -(R0 - Rf) * 0.5 * np.pi / tau * np.sin(np.pi * min(t, tau) / tau) if t < tau else 0.0
    yN = bb.y0[3:]
    Nv = yN * bb.N0
    eo = bb.eos

    def P_gas(T, V):
        if eo.ideal:
            return Nv.sum() * cb.K_B * T / V
        if eo.kind in ("cs", "pr"):
            return float(eo.pressure(Nv, V, T))
        return Nv.sum() * cb.K_B * T / (V - eo.b @ Nv) - (eo.sqa @ Nv) ** 2 / V ** 2

    def f(t, Y):
        y = np.concatenate([[Rt(t) / bb.R0, Rdt(t) / cb.C_L, Y[0]], yN])
        V, Vt = 4 / 3 * np.pi * Rt(t) ** 3, 4 * np.pi * Rt(t) ** 2 * Rdt(t)
        return [bb.rhs(t, y)[2], -P_gas(Y[0] * bb.T_inf, V) * Vt / bb.T_inf]       # temperature and work done on the gas (in units of T_inf)

    sol = solve_ivp(f, [0, tau], [1.0, 0.0], t_eval=[0, tau], rtol=1e-11, atol=1e-13, method="LSODA")
    Tf, W = sol.y[0, -1] * bb.T_inf, sol.y[1, -1] * bb.T_inf
    U = lambda T, V: float((Nv * cb.einstein_u(T)).sum() + eo.U_res(Nv, V, T))
    dU = U(Tf, 4 / 3 * np.pi * Rf ** 3) - U(bb.T_inf, 4 / 3 * np.pi * R0 ** 3)
    return (dU - W) / dU


def test_energy_consistency_adiabatic_compression():
    for eos in ("ideal", "hardcore", "vdw", "cs", "pr"):
        d = _adiabatic_defect(eos, 0.9e-6)
        assert abs(d) < 1e-5, (eos, d)
    if FULL:
        for eos in ("cs", "pr"):
            d = _adiabatic_defect(eos, 0.55e-6)          # n*b(vdW) > 1: beyond the range of 'hardcore' and 'vdw', allowed by cs and pr
            assert abs(d) < 1e-5, (eos, d)


# ------------------------------------------------------------------------------------------------------------ 4. cs and pr
def test_carnahan_starling_functions():
    assert abs(cb.z_cs(1e-3) - (1 + 4e-3 + 10e-6 + 18e-9)) < 1e-10              # virial series 1 + 4 eta + 10 eta^2 + 18 eta^3 (+ 28 eta^4)
    eta, h = np.array([1e-3, 0.1, 0.3, 0.45]), 1e-6
    fd = (cb.z_cs(eta + h) - cb.z_cs(eta - h)) / (2 * h)
    assert np.max(np.abs(fd / cb.dz_cs(eta) - 1)) < 1e-7
    x = 0.3
    assert abs(cb._ell(x)[1] / ((cb._ell(x + 1e-6)[0] - cb._ell(x - 1e-6)[0]) / 2e-6) - 1) < 1e-6
    assert abs(float(cb._ell(1e-12)[0]) - 1.0) < 1e-9


def test_peng_robinson_alpha_extension_and_thermodynamics():
    a4, b4 = cb.base_species(("AR", "N2", "H2O", "CO2"))
    names = ("AR", "N2", "H2O", "CO2")
    pr = cb.EOS("pr", a4, b4, names=names)
    # (i) s and ds/dT continuous at the cut-off, s decreases monotonically up to 15000 K and stays positive
    T0 = pr.Tc * cb.PR_TRC
    sa, da, _ = pr._s(T0 * (1 - 1e-9))
    sb, db, _ = pr._s(T0 * (1 + 1e-9))
    assert np.max(np.abs(sb / sa - 1)) < 1e-7 and np.max(np.abs(db / da - 1)) < 1e-6
    Ts = np.array([300.0, 1000.0, 3000.0, 5000.0, 10000.0, 15000.0])
    s = np.array([pr._s(T)[0] for T in Ts])
    assert np.all(s > 0) and np.all(np.diff(s, axis=0) < 0)
    # (ii) derivatives of s by finite difference
    for T in (500.0, 3000.0, 8000.0):
        h = 1e-4 * T
        assert np.max(np.abs((pr._s(T + h)[0] - pr._s(T - h)[0]) / (2 * h) / pr._s(T)[1] - 1)) < 1e-6
        assert np.max(np.abs((pr._s(T + h)[1] - pr._s(T - h)[1]) / (2 * h) / pr._s(T)[2] - 1)) < 1e-5
    # (iii) (dU/dV)_T = T (dP/dT)_V - P and Cv_res = dU/dT, on dense states
    V = 4 / 3 * np.pi * 1.0e-18
    P_ = lambda N, V_, T_: float(pr.pr_state(N, V_, T_)["P"])
    for phi, T in ((0.3, 300.0), (0.8, 3000.0), (1.5, 6000.0)):
        N = np.array([0.55, 0.05, 0.1, 0.3])
        N = N / (b4 @ N) * phi * V
        hT, hV = 1e-5 * T, 1e-5 * V
        ident = T * (P_(N, V, T + hT) - P_(N, V, T - hT)) / (2 * hT) - P_(N, V, T)
        dUdV = (pr.U_res(N, V + hV, T) - pr.U_res(N, V - hV, T)) / (2 * hV)
        assert abs(dUdV / ident - 1) < 1e-6, (phi, T)
        cv = (pr.U_res(N, V, T + hT) - pr.U_res(N, V, T - hT)) / (2 * hT)
        st = pr.pr_state(N, V, T)
        assert abs(T * float(st["A2"]) * float(st["ell"]) / V / cv - 1) < 1e-6, (phi, T)


def test_pr_without_attraction_equals_hardcore_and_cs_limits():
    a4, b4 = cb.base_species(("AR", "N2", "H2O", "CO2"))
    names = ("AR", "N2", "H2O", "CO2")
    N, V, T = np.array([0.55, 0.05, 0.1, 0.3]) * 1e8, 4 / 3 * np.pi * 1e-18, 3000.0
    N = N / (b4 @ N) * 0.4 * V
    pr0 = cb.EOS("pr", a4, b4, names=names, opts=dict(a_scale=0.0))
    pr0.b = b4.copy()                                                              # hard-core covolume of vdW
    hc = cb.EOS("hardcore", a4, b4)
    assert rel(float(pr0.pressure(N, V, T)), N.sum() * cb.K_B * T / (V - hc.b @ N)) < 1e-12
    cs = cb.EOS("cs", a4 * 0, b4)                                                  # CS without attraction vs ideal at small eta: Z - 1 = 4 eta
    Ns = N * 1e-4
    eta = float(cs.excl(Ns, V))
    assert abs(rel(float(cs.pressure(Ns, V, T)), Ns.sum() * cb.K_B * T / V) - 4 * eta) < 20 * eta ** 2


# ------------------------------------------------------------------------------------------------------------ 5. constants, flags, profile, errors
def _critical_from_cantera():
    import cantera as ct
    for d in ct.get_data_directories():
        p = Path(d) / "critical-properties.yaml"
        if p.exists():
            out, name = {}, None
            for line in p.read_text(encoding="utf-8").splitlines():
                m = re.match(r"- name: (\S+)", line)
                if m:
                    name = m.group(1)
                m = re.match(r"\s+critical-temperature: ([\d.eE+-]+)", line)
                if m and name:
                    out.setdefault(name, {})["Tc"] = float(m.group(1))
                m = re.match(r"\s+critical-pressure: ([\d.eE+-]+)", line)
                if m and name:
                    out.setdefault(name, {})["Pc"] = float(m.group(1))
            return out
    raise Skip("critical-properties.yaml not found in the Cantera data directories")


def test_critical_constants():
    cant = _critical_from_cantera()
    for n, (Tc, Pc, src) in cb.CRIT.items():
        if src.startswith("Cantera"):
            assert abs(cant[n]["Tc"] - Tc) < 1e-9 and abs(cant[n]["Pc"] / Pc - 1) < 1e-12, n
    expected = {"AR": (0.1355, 0.0320, 1248), "N2": (0.1370, 0.0387, 724), "H2O": (0.5535, 0.0305, 591), "CO2": (0.3652, 0.0428, 1029), "H2": (0.0245, 0.0265, 76)}
    mw = {"AR": 39.948, "N2": 28.0134, "H2O": 18.015, "CO2": 44.01, "H2": 2.016}
    for n, (a_ref, b_ref, rho_ref) in expected.items():
        a, b = cb.vdw_from_critical(*cb.CRIT[n][:2])
        assert abs(a * cb.NA ** 2 / a_ref - 1) < 2e-3 and abs(b * cb.NA * 1e3 / b_ref - 1) < 2e-3, n          # Pa m6/mol2 and L/mol
        assert abs(mw[n] * 1e-3 / (b * cb.NA) / rho_ref - 1) < 5e-3, n                                         # 1/b in kg/m3
    names, a, b, info = cb.gri_species("gri30")
    assert len(names) == 53 and info["n_direct"] == 13 and info["n_estimated"] == 40
    assert abs(info["kappa_a"] - 1.09) < 0.01 and abs(info["kappa_b"] - 0.72) < 0.01
    assert 0.17 < info["scatter_a"] < 0.26 and 0.17 < info["scatter_b"] < 0.26


def test_unphysical_collapse_flags():
    for case in CASES:
        ci, cv = cb.collapse_flags(run(case, "ideal")), cb.collapse_flags(run(case, "vdw"))
        assert ci["nonphysical"] and ci["flag_rho"] and ci["flag_excl"], case          # ideal gas: density above the liquid, n*b >= 1
        assert not cv["nonphysical"] and cv["dense_warning"] and 0.5 < cv["packing_max"] < 1.0, case
        assert cv["mach_max"] < 1.0 and not cv["flag_mach"], case
    for case, v in (("Ar_y0.2", 1.66), ("N2_y0.2", 4.49), ("CO2rich_y0.9", 8.27)):
        assert abs(cb.collapse_flags(run(case, "ideal"))["packing_max"] - v) < 0.02
    r = run("Ar_y0.2", "vdw")
    fake = cb.Result(t=r.t, R=r.R, T=r.T, N=r.N, P=r.P, Rdot=r.Rdot * 3.0, species=r.species, status=0, mass=r.mass, b=r.b, eos="vdw")
    assert cb.collapse_flags(fake)["flag_mach"]                                  # Mach > 1 if the wall speed is tripled
    fake.Rdot, fake.b = r.Rdot, r.b * 2.0
    assert cb.collapse_flags(fake)["flag_excl"]                                  # n*b >= 1 if b is doubled


def test_cs_pr_flags_use_their_own_limits():
    need_full()
    cs, pr = cb.collapse_flags(run("CO2rich_y0.9", "cs")), cb.collapse_flags(run("CO2rich_y0.9", "pr"))
    assert cs["flag_rho"] and cs["nonphysical"] and pr["flag_rho"] and pr["nonphysical"]       # density above the liquid with cs and pr
    assert cs["eosfrac_max"] < cb.ETA_CP and pr["eosfrac_max"] < 1.0
    assert not cb.collapse_flags(run("Ar_y0.2", "cs"))["nonphysical"] and not cb.collapse_flags(run("Ar_y0.2", "pr"))["nonphysical"]


def test_highT_mechanism_and_coupled_run():
    need_full()
    a, b = chem("Ar_y0.2", "ideal", "frozen"), cb.post_collapse(run("Ar_y0.2", "ideal").profile(), "frozen", mech="gri30_highT")
    assert rel(b["mol_CO"], a["mol_CO"]) < 1e-2 and rel(b["mol_H2"], a["mol_H2"]) < 1e-2
    r = cb.Bubble(CASES["Ar_y0.2"], 4.5e-6, mode="coupled", eos="vdw", mech="gri30_highT", tcap=6000.0, **KW).solve(t_end=2.2e-5)
    assert r.status == 0 and np.isfinite(r.P).all() and r.T.max() > 3000.0


def test_bernoulli_consistent_profile():
    Pv = cb.vapour_pressure(300.0)
    st = {P: cb.bernoulli_state(P) for P in (cb.P_ATM, 3e5, 5e5)}
    assert st[cb.P_ATM]["clamped"] and st[3e5]["clamped"] and not st[5e5]["clamped"]          # 5 bar: no cavitation at the throat
    assert abs(st[5e5]["P_th"] - 76.0e3) < 100 and abs(st[5e5]["u_eff"] - 29.12) < 1e-9
    assert abs(st[cb.P_ATM]["u_eff"] - 14.0) < 0.05 and abs(st[3e5]["u_eff"] - 24.3) < 0.05   # sqrt(2 (P_in - Pv)/rho)
    assert st[3e5]["P_th"] == Pv
    f, t_end = cb.coherent_profile(3e5)
    P = np.array([f(t) for t in np.linspace(0, t_end, 3001)])
    assert abs(P[0] - 3e5) < 1 and P.min() >= Pv - 1e-6 and abs(f(0.35e-3) - Pv) < 1e-6      # inlet, floor, throat
    assert abs(cb.hydrodynamic_profile(P_in=3e5, P_throat=Pv)[0](0.0) - 3e5) < 1               # legacy profile still available


def test_explicit_error_messages():
    def raises(exc, match, *a, **k):
        try:
            cb.Bubble(*a, **k)
        except exc as e:
            assert re.search(match, str(e)), str(e)
        else:
            raise AssertionError("no exception: " + match)
    ok = dict(f_kHz=26.5, PA_atm=1.2)
    raises(ValueError, "eos must be", cb.mix(0.2), 4.5e-6, eos="lennard", **ok)
    raises(ValueError, "R0 must be a positive", cb.mix(0.2), -1e-6, **ok)
    raises(ValueError, "R0 must be a positive", cb.mix(0.2), 0.0, **ok)
    raises(ValueError, "4 mole fractions", [0.5, 0.5], 4.5e-6, **ok)
    raises(ValueError, "give forcing", cb.mix(0.2), 4.5e-6)
    raises(ValueError, "mode must be", cb.mix(0.2), 4.5e-6, mode="x", **ok)
    raises(ValueError, "no initial number of molecules", cb.mix(0.2), 4.5e-10, eos="cs", **ok)          # 0.45 nm nucleus at 3e8 Pa: no solution
    try:
        cb.post_collapse(np.zeros((10, 57)))                  # profile of a 53-species run: not accepted
    except ValueError as e:
        assert "mode='einstein'" in str(e)
    else:
        raise AssertionError("post_collapse accepted a profile that is not (n, 8)")
    try:
        cb.post_collapse(run("Ar_y0.2", "ideal").profile(), "adiabatic")
    except ValueError as e:
        assert "mode must be" in str(e)
    else:
        raise AssertionError("post_collapse accepted an unknown mode")


TESTS = [v for k, v in list(globals().items()) if k.startswith("test_") and callable(v)]          # in order of definition

if __name__ == "__main__":
    failed = skipped = 0
    t_all = time.time()
    for fn in TESTS:
        t0 = time.time()
        try:
            fn()
            print(f"PASS  {fn.__name__:52s} {time.time() - t0:6.1f} s", flush=True)
        except Skip as e:
            skipped += 1
            print(f"SKIP  {fn.__name__:52s} {e}", flush=True)
        except Exception as e:  # noqa: BLE001
            failed += 1
            print(f"FAIL  {fn.__name__:52s} {type(e).__name__}: {e}", flush=True)
    print(f"\n{len(TESTS) - failed - skipped} passed, {failed} failed, {skipped} skipped in {time.time() - t_all:.0f} s ({'full' if FULL else 'quick'} set)")
    sys.exit(1 if failed else 0)
