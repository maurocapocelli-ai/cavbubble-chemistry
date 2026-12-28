"""WP10 verifiche dell'implementazione di Gilmore (metodo Bubble._gilmore) e del KM del codice.
 (V1) Rayleigh: cavita' vuota (P_b = 0, sigma = mu = 0), P_inf costante: KM e Gilmore contro la formula di Rayleigh Rd^2 = (2 P/3rho)(R0^3/R^3 - 1); limite c -> infinito e Mach finito.
 (V2) Energia: bolla di gas politropico (gamma = 1.4... 5/3), sigma = mu = 0, P_inf costante, rilasciata da fermo a Rmax: l'energia E_inc = 2 pi rho R^3 Rd^2 + P_inf V + Pg V/(gamma-1)
      deve non crescere; la perdita (radiazione acustica) a Mach -> 0 tende a 0 e cresce col Mach; KM e Gilmore a confronto.
 (V3) Mach -> 0 sul modello completo (Ar y = 0.2, 26.5 kHz, R0 4.5 um): scarto massimo di R(t)/R0 tra KM e Gilmore per PA piccola; scansione in PA (stesso codice completo).
Uso: python checks_gilmore.py v1 v2 v3"""
import sys, time, csv
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "codice"))
import cavbubble.dynamics as dyn
from cavbubble import Bubble, mix
OUT = HERE.parent / "data"; OUT.mkdir(exist_ok=True)
RHO, C = dyn.RHO_L, dyn.C_L


def stub(liq, Pinf):
    b = Bubble.__new__(Bubble)
    b.liq, b.tait, b.period = liq, (dyn.TAIT_N, dyn.TAIT_B), None
    b.forcing = lambda t: Pinf
    return b


def km_rdd(R, Rd, Pb, dPb, Pinf):
    ph1, ph2, ph3 = 1 - Rd / C, 1 - Rd / (3 * C), 1 + Rd / C
    return (ph3 * (Pb - Pinf) / (ph1 * RHO * R) + dPb / (ph1 * RHO * C) - 1.5 * ph2 * Rd ** 2 / (ph1 * R))


def run_poly(R0, Rmax, P0inf, gamma, liq, Pg0=None, Pg_ref=None):
    """Bolla politropica: Pg = Pg0 (Rmax/R)^(3 gamma) (Pg0 alla Rmax); rilasciata da ferma a R = Rmax; evento: secondo massimo."""
    dyn.SIGMA, dyn.MU_L = 0.0, 0.0
    b = stub(liq, P0inf)
    Pg0 = Pg0 if Pg0 is not None else 1.0

    def f(t, y):
        R, Rd = y
        Pb = Pg0 * (Rmax / R) ** (3 * gamma)
        dPb = -3 * gamma * Pb * Rd / R
        Rdd = km_rdd(R, Rd, Pb, dPb, P0inf) if liq == "km" else b._gilmore(t, R, Rd, Pb, dPb)
        return [Rd, Rdd]
    state = {"reb": False}

    def ev(t, y):
        if y[1] > 0 and y[0] < 0.9 * Rmax:
            state["reb"] = True
        return y[1] if state["reb"] else 1.0
    ev.direction, ev.terminal = -1, True
    sol = solve_ivp(f, [0, 2e-3], [Rmax, 0.0], method="LSODA", rtol=1e-11, atol=[1e-16, 1e-9], events=ev, max_step=2e-8)
    R, Rd = sol.y
    Pb = Pg0 * (Rmax / R) ** (3 * gamma)
    return sol.t, R, Rd, Pb


def v1():
    rows = []
    P = 1.01325e5
    R0 = 50e-6
    for cs, lab in ((1e3, "c_x1000"), (1.0, "c_x1")):
        # cavita' vuota, P_inf = P costante, da R0 a riposo: Rd(R)
        for liq in ("rayleigh", "km", "gilmore"):
            def f(t, y):
                R, Rd = y
                if liq == "km":
                    ph1, ph2, ph3 = 1 - Rd / (C * cs), 1 - Rd / (3 * C * cs), 1 + Rd / (C * cs)
                    Rdd = (ph3 * (0 - P) / (ph1 * RHO * R) - 1.5 * ph2 * Rd ** 2 / (ph1 * R))
                elif liq == "gilmore":
                    dyn_c = (dyn.TAIT_N, dyn.TAIT_B)
                    b = stub("gilmore", P)
                    Rdd = b._gilmore(t, R, Rd, 0.0, 0.0)
                else:
                    Rdd = -P / (RHO * R) - 1.5 * Rd ** 2 / R
                return [Rd, Rdd]
            dyn.SIGMA, dyn.MU_L = 0.0, 0.0
            if liq == "gilmore" and cs != 1.0:
                continue                      # per Gilmore non si scala c: solo c reale (la prova c -> inf e' fatta con KM)
            ev = lambda t, y: y[0] - 0.02 * R0
            ev.terminal = True
            sol = solve_ivp(f, [0, 1e-3], [R0, 0.0], method="LSODA", rtol=1e-11, atol=[1e-16, 1e-9], events=ev, max_step=2e-8)
            R, Rd = sol.y
            for frac in (0.5, 0.2, 0.1, 0.05, 0.02):
                i = int(np.argmin(np.abs(R / R0 - frac)))
                ray = np.sqrt(2 * P / (3 * RHO) * ((R0 / R[i]) ** 3 - 1))
                rows.append(dict(model=liq, c_scale=cs if liq == "km" else 1.0, R_over_R0=float(R[i] / R0), Rd_ms=float(-Rd[i]), Rd_rayleigh_ms=float(ray), ratio=float(-Rd[i] / ray), mach_CL=float(-Rd[i] / C)))
    with open(OUT / "check_v1_rayleigh.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    for r in rows:
        print("V1", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})


def v2():
    rows = []
    P = 1.01325e5
    gamma = 1.4
    for Rmax, Pg0 in [(30e-6, 1.0), (30e-6, 30.0), (30e-6, 300.0), (30e-6, 3e3), (30e-6, 3e4), (30e-6, 1e5)]:
        # Pg0 = pressione del gas alla Rmax: piu' piccola -> collasso piu' violento (stesso Rmax)
        out = {}
        for liq in ("km", "gilmore"):
            t, R, Rd, Pb = run_poly(None, Rmax, P, gamma, liq, Pg0=Pg0)
            V = 4 / 3 * np.pi * R ** 3
            E = 2 * np.pi * RHO * R ** 3 * Rd ** 2 + P * V + Pb * V / (gamma - 1)
            E0 = E[0]
            c = dyn.C_L if liq == "km" else None
            mach = np.abs(Rd).max() / C
            Rmax2 = R[-1] if len(R) > 2 else np.nan
            out[liq] = dict(Rmin_um=R.min() * 1e6, mach_CL=mach, Rmax2_over_Rmax=Rmax2 / Rmax, E_end_over_E0=E[-1] / E0, E_max_over_E0=E.max() / E0, t_end_us=t[-1] * 1e6)
        rows.append(dict(Pg0_Pa=Pg0, **{f"{liq}_{k}": v for liq, d in out.items() for k, v in d.items()}))
    with open(OUT / "check_v2_energy.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    for r in rows:
        print("V2", {k: float('%.5g' % v) for k, v in r.items()})


def v3():
    rows = []
    for eos in ("ideal",):
        for PA in (0.02, 0.05, 0.2, 0.5, 0.8, 1.0, 1.2, 1.5):
            res = {}
            for liq in ("km", "gilmore"):
                t0 = time.time()
                b = Bubble(mix(0.2, "Ar"), 4.5e-6, f_kHz=26.5, PA_atm=PA, eos=eos, liq=liq)
                res[liq] = b.solve(n_cycles=3, max_step=1.0 / 26.5e3 / 400)
                res[liq].sec = time.time() - t0
            a, g = res["km"], res["gilmore"]
            tg = np.linspace(0.3 / 26.5e3, 3 / 26.5e3, 6000)
            Ra, Rg = CubicSpline(a.t, a.R)(tg), CubicSpline(g.t, g.R)(tg)
            iw = list(a.species).index("H2O")
            rows.append(dict(eos=eos, PA_atm=PA, mach_km=float(a.mach().max()), mach_gil_CL=float(g.mach().max()), mach_gil_wall=float(g.mach_wall().max()),
                             maxdiff_R_over_R0=float(np.max(np.abs(Ra - Rg)) / 4.5e-6), maxdiff_R_over_Rmax=float(np.max(np.abs(Ra - Rg)) / a.R.max()),
                             Rmax_over_R0_km=float(a.R.max() / 4.5e-6), Rmax_over_R0_gil=float(g.R.max() / 4.5e-6), Tmax_km=float(a.T.max()), Tmax_gil=float(g.T.max()),
                             Pmax_km_Pa=float(a.P.max()), Pmax_gil_Pa=float(g.P.max()), Rmin_km_um=float(a.R.min() * 1e6), Rmin_gil_um=float(g.R.min() * 1e6), sec=a.sec + g.sec))
            print("V3", {k: float('%.5g' % v) if isinstance(v, float) else v for k, v in rows[-1].items()}, flush=True)
    with open(OUT / "check_v3_mach0.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    for a in sys.argv[1:]:
        {"v1": v1, "v2": v2, "v3": v3}[a]()
