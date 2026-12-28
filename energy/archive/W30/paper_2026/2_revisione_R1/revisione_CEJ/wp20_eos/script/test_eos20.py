"""WP20: verifiche delle equazioni di stato 'cs' e 'pr' (e riproduzione bit a bit di 'ideal' e 'vdw' della copia contro l'originale).
Uso: python test_eos20.py   (cantera-env, PYTHONIOENCODING=utf-8). Scrive log/test_eos20.txt e data/test_eos20.csv."""
import csv
import importlib.util
import io
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0, str(HERE))
import cavbubble_eos as cb  # noqa: E402

ORIG = HERE.parents[4] / "03_MODELLO" / "A_singolo_file_R1" / "cavbubble.py"      # originale, SOLO lettura
out = io.StringIO()
rows = []


def log(*a):
    print(*a, flush=True)
    print(*a, file=out)


def rec(test, item, value, note=""):
    rows.append(dict(test=test, item=item, value=value, note=note))


K_B, C_L = cb.K_B, cb.C_L
SP4 = ("AR", "N2", "H2O", "CO2")
a4, b4 = cb.base_species(SP4)

# ---------------------------------------------------------------------------------------------------------- 1. derivate e identita' termodinamiche
log("== 1. Coerenza interna delle EOS (CS, PR)")
eta = np.array([1e-3, 0.1, 0.3, 0.45])
h = 1e-6
fd = (cb.z_cs(eta + h) - cb.z_cs(eta - h)) / (2 * h)
log("dZ_CS/deta formula vs differenza finita: rel. max", float(np.max(np.abs(fd / cb.dz_cs(eta) - 1))))
rec("cs", "dZ/deta rel", float(np.max(np.abs(fd / cb.dz_cs(eta) - 1))))
e = 1e-3
log(f"Z_CS(eta={e}) = {cb.z_cs(e):.9f}  serie 1 + 4 eta + 10 eta^2 + 18 eta^3 = {1 + 4 * e + 10 * e ** 2 + 18 * e ** 3:.9f}")
l0, dl0 = cb._ell(np.array([1e-12, 1e-6, 1e-3, 0.3]))
log("ell(x) (x = 1e-12, 1e-6, 1e-3, 0.3):", l0, " ell'(x):", dl0)
xx = 0.3
log("ell' formula vs FD (x = 0.3):", float(cb._ell(xx)[1]), float((cb._ell(xx + 1e-6)[0] - cb._ell(xx - 1e-6)[0]) / 2e-6))

pr = cb.EOS("pr", a4, b4, names=SP4)
log("\nCostanti PR (Tc K, Pc MPa, omega, b PR [L/mol], b vdW [L/mol], a_c PR [Pa m6/mol2]):")
for i, n in enumerate(SP4):
    log(f"  {n:4s} Tc {pr.Tc[i]:7.2f} Pc {pr.Pc[i] / 1e6:7.3f} omega {pr.omega[i]:7.3f} kappa {pr.kappa[i]:.4f} b_PR {pr.b[i] * cb.NA * 1e3:.4f} b_vdW {b4[i] * cb.NA * 1e3:.4f} "
        f"a_c {pr.sac[i] ** 2 * cb.NA ** 2:.4f}")
    rec("pr_const", n, f"Tc {pr.Tc[i]:.2f} Pc {pr.Pc[i]:.4g} omega {pr.omega[i]} b_PR {pr.b[i] * cb.NA * 1e3:.4f} L/mol a_c {pr.sac[i] ** 2 * cb.NA ** 2:.4f}")

# continuita' di s e s' a Trc, derivate seconde per differenza finita
T0 = pr.Tc * cb.PR_TRC
for dT in (-1.0, 1.0):
    pass
sa, da, d2a = pr._s(T0 * (1 - 1e-9))
sb, db, d2b = pr._s(T0 * (1 + 1e-9))
log("continuita' a Trc: max |s+/s- - 1| %.2e, max |s'+/s'- - 1| %.2e, salto della derivata seconda (relativo) %s" %
    (np.max(np.abs(sb / sa - 1)), np.max(np.abs(db / da - 1)), np.array2string(d2b / d2a - 1, precision=3)))
rec("pr_alpha", "continuita' s, s' a Trc", f"{np.max(np.abs(sb / sa - 1)):.2e}, {np.max(np.abs(db / da - 1)):.2e}")
for Tt in (500.0, 3000.0, 8000.0):
    s0, d0, dd0 = pr._s(Tt)
    hh = 1e-4 * Tt
    sp, dp_, _ = pr._s(Tt + hh)
    sm, dm, _ = pr._s(Tt - hh)
    log(f"  T = {Tt:6.0f} K: ds/dT rel err FD {np.max(np.abs((sp - sm) / (2 * hh) / d0 - 1)):.1e}; d2s/dT2 rel err FD {np.max(np.abs((dp_ - dm) / (2 * hh) / dd0 - 1)):.1e}")
al = np.array([[pr._s(Tt)[0][i] / pr.sac[i] for Tt in (300, 1000, 3000, 5000, 10000, 15000)] for i in range(4)])
log("sqrt(alpha) per specie a T = 300, 1000, 3000, 5000, 10000, 15000 K (estensione monotona):")
for i, n in enumerate(SP4):
    log(f"  {n:4s} {np.array2string(al[i], precision=3)}")
praw = cb.EOS("pr", a4, b4, names=SP4, opts=dict(alpha="soave"))
alr = np.array([[praw._s(Tt)[0][i] / praw.sac[i] for Tt in (300, 1000, 3000, 5000, 10000, 15000)] for i in range(4)])
log("sqrt(alpha) di Soave puro (non fisico ad alta T):")
for i, n in enumerate(SP4):
    log(f"  {n:4s} {np.array2string(alr[i], precision=3)}")

# identita' (dU/dV)_T = T (dP/dT)_V - P, derivate di U_res, per PR
rng = np.random.default_rng(1)
V = 4 / 3 * np.pi * (1.0e-6) ** 3
for phi_t, Tt in ((0.3, 300.0), (0.8, 3000.0), (1.5, 6000.0)):
    N = np.array([0.55, 0.05, 0.1, 0.3])
    N = N / (b4 @ N) * phi_t * V                                  # phi_vdw = phi_t
    st = pr.pr_state(N, V, Tt)
    hT, hV = 1e-5 * Tt, 1e-5 * V
    Pf = lambda NN, VV, TT: float(pr.pr_state(NN, VV, TT)["P"])
    dPdT = (Pf(N, V, Tt + hT) - Pf(N, V, Tt - hT)) / (2 * hT)
    dUdV = (pr.U_res(N, V + hV, Tt) - pr.U_res(N, V - hV, Tt)) / (2 * hV)
    ident = Tt * dPdT - Pf(N, V, Tt)
    CvF = (pr.U_res(N, V, Tt + hT) - pr.U_res(N, V, Tt - hT)) / (2 * hT)
    Cvf = Tt * float(st["A2"]) * float(st["ell"]) / V
    dN = rng.normal(size=4) * N * 0.3
    Vt = 0.7 * V / 1e-9
    # termine di sorgente: -dU/dt a T costante lungo (dN, Vt)
    eps = 1e-6 / max(1.0, 1.0)
    hh = 1e-6 / np.max(np.abs(np.append(dN / N, Vt / V)))
    fdE = -(pr.U_res(N + hh * dN, V + hh * Vt, Tt) - pr.U_res(N - hh * dN, V - hh * Vt, Tt)) / (2 * hh)
    b_ = cb.Bubble([0.5, 0.2, 0.1, 0.2], 4.5e-6, f_kHz=26.5, PA_atm=1.2, eos="pr")
    form = b_._pr_energy_source(st, dN, V, Tt, Vt)
    log(f"PR phi_vdW {phi_t} T {Tt:.0f} K (B_PR/V {float(st['B'] / V):.2f}): dU/dV {dUdV:.5e} vs T dP/dT - P {ident:.5e} (rel {abs(dUdV / ident - 1):.1e}); "
        f"dU/dT formula {Cvf:.5e} vs FD {CvF:.5e} (rel {abs(Cvf / CvF - 1):.1e}); sorgente energia formula {form:.5e} vs FD {fdE:.5e} (rel {abs(form / fdE - 1):.1e})")
    rec("pr_thermo", f"phi {phi_t} T {Tt}", f"dU/dV rel {abs(dUdV / ident - 1):.1e}; Cv_res rel {abs(Cvf / CvF - 1):.1e}; sorgente rel {abs(form / fdE - 1):.1e}")

# ---------------------------------------------------------------------------------------------------------- 2. dPb analitico contro differenze finite
log("\n== 2. dPb/dt analitico contro differenza finita lungo il flusso dell'ODE (scambio di vapore attivo)")


def dp_test(mode, eos, state, nb=0.3, opts=None):
    b_ = cb.Bubble([0.5, 1e-4, 0.1, 0.4 - 1e-4], 4.5e-6, f_kHz=26.5, PA_atm=1.2, mode=mode, eos=eos, beta=1.0, eos_opts=opts)
    y = b_.y0.copy()
    R, Rd, T = state
    y[0], y[1], y[2] = R / b_.R0, Rd / C_L, T / b_.T_inf
    Vs = 4 / 3 * np.pi * R ** 3
    b_.N0 = nb * Vs / float(b_.eos.b_diag @ (b_.y0[3:] / b_.y0[3:].sum()))                 # n b (vdW) = nb
    eo = b_.eos

    def P_of(yy):
        N = yy[3:] * b_.N0 + (0 if mode == "einstein" else 1e-30)
        V_ = 4 / 3 * np.pi * (yy[0] * b_.R0) ** 3
        Tn = yy[2] * b_.T_inf
        if eo.kind in ("cs", "pr"):
            return float(eo.pressure(N, V_, Tn))
        return N.sum() * K_B * Tn / (V_ - eo.b @ N) - (eo.sqa @ N) ** 2 / V_ ** 2

    d = b_.rhs(0.0, y)
    dP = b_._dPb
    big = y > 1e-6 * y.max()
    h_ = 1e-7 / np.max(np.abs(d[big] / y[big]))
    num = (P_of(y + h_ * d) - P_of(y - h_ * d)) / (2 * h_)
    return dP, num


worst = {}
for mode in ("einstein", "coupled"):
    for eos in ("vdw", "cs", "pr"):
        for nb, st in ((0.3, (1.5e-6, -80.0, 3000.0)), (0.8, (0.8e-6, 5.0, 4500.0)), (0.5, (1.0e-6, -30.0, 6500.0))):
            dP, num = dp_test(mode, eos, st, nb)
            rel = abs(dP / num - 1)
            worst[(mode, eos)] = max(worst.get((mode, eos), 0), rel)
            log(f"dPb {mode:8s} {eos:5s} n*b {nb} T {st[2]:.0f} K: formula {dP:.6e}  FD {num:.6e}  rel {rel:.2e}")
for k, v in worst.items():
    rec("dPb_fd", f"{k[0]} {k[1]}", f"{v:.2e}")
dP, num = dp_test("einstein", "pr", (1.0e-6, -30.0, 6500.0), 0.5, opts=dict(alpha="soave"))
log(f"dPb einstein pr (alpha Soave puro) T 6500 K: rel {abs(dP / num - 1):.2e}")
dP, num = dp_test("einstein", "pr", (1.0e-6, -30.0, 6500.0), 0.5, opts=dict(a_scale=0.0))
log(f"dPb einstein pr (A = 0) T 6500 K: rel {abs(dP / num - 1):.2e}")

# ---------------------------------------------------------------------------------------------------------- 3. consistenza energetica (adiabatica, senza scambi)
log("\n== 3. Consistenza energetica: compressione adiabatica senza scambi ((dU - W)/dU)")


def adiabatic(eos, Rf, mode="einstein", comp=None, opts=None):
    comp = comp or [0.6 - 1e-4, 1e-4, 0.0, 0.4]
    bb = cb.Bubble(comp, 4.5e-6, f_kHz=26.5, PA_atm=1.2, mode=mode, eos=eos, beta=0.0, eos_opts=opts)
    bb.lam = bb.lam * 1e-24                              # conduzione spenta
    R0, tau = 4.5e-6, 2e-6
    Rt = lambda t: Rf + (R0 - Rf) * 0.5 * (1 + np.cos(np.pi * min(t, tau) / tau))
    Rdt = lambda t: -(R0 - Rf) * 0.5 * np.pi / tau * np.sin(np.pi * min(t, tau) / tau) if t < tau else 0.0
    yN = bb.y0[3:]
    eo = bb.eos
    Nv = yN * bb.N0

    def Pgas(Tn, V_):
        if eo.ideal:
            return Nv.sum() * K_B * Tn / V_
        if eo.kind in ("cs", "pr"):
            return float(eo.pressure(Nv, V_, Tn))
        return Nv.sum() * K_B * Tn / (V_ - eo.b @ Nv) - (eo.sqa @ Nv) ** 2 / V_ ** 2

    def f(t, Y):
        y = np.concatenate([[Rt(t) / bb.R0, Rdt(t) / C_L, Y[0]], yN])
        V_ = 4 / 3 * np.pi * Rt(t) ** 3
        Vt = 4 * np.pi * Rt(t) ** 2 * Rdt(t)
        return [bb.rhs(t, y)[2], -Pgas(Y[0] * bb.T_inf, V_) * Vt / bb.T_inf]       # dW/dt (lavoro sul gas) in unita' di T_inf per scalare

    sol = solve_ivp(f, [0, tau], [1.0, 0.0], t_eval=[0, tau], rtol=1e-11, atol=1e-13, method="LSODA")
    Tf = sol.y[0, -1] * bb.T_inf
    Vi, Vf_ = 4 / 3 * np.pi * R0 ** 3, 4 / 3 * np.pi * Rf ** 3

    def U(Tn, V_):
        return float((Nv * cb.einstein_u(Tn)).sum() + eo.U_res(Nv, V_, Tn))

    dU = U(Tf, Vf_) - U(bb.T_inf, Vi)
    W = sol.y[1, -1] * bb.T_inf
    phimax = float((eo.b_diag @ Nv) / Vf_)
    return Tf, dU, W, (dU - W) / dU, phimax


for Rf in (0.9e-6, 0.65e-6, 0.55e-6):
    for eos in ("ideal", "hardcore", "vdw", "cs", "pr"):
        if Rf < 0.6e-6 and eos in ("hardcore", "vdw"):
            continue                                   # phi vdW > 1: compressione impossibile per un covolume (wall), non e' un test valido
        Tf, dU, W, rel, phi = adiabatic(eos, Rf)
        log(f"adiabatica Rf {Rf * 1e6:.2f} um {eos:8s}: T finale {Tf:8.1f} K, dU {dU:.4e} J, W {W:.4e} J, (dU - W)/dU = {rel:.2e}   (phi vdW finale {phi:.2f})")
        rec("energia", f"Rf {Rf * 1e6:.2f} {eos}", f"{rel:.2e}", f"Tf {Tf:.1f} phi {phi:.2f}")
for opts, lab in ((dict(alpha="soave"), "PR Soave puro"), (dict(a_scale=0.0), "PR A = 0"), (dict(alpha="const"), "PR alpha = 1")):
    Tf, dU, W, rel, phi = adiabatic("pr", 0.55e-6, opts=opts)
    log(f"adiabatica Rf 0.55 um {lab:14s}: T finale {Tf:8.1f} K, (dU - W)/dU = {rel:.2e}")
    rec("energia", f"Rf 0.55 {lab}", f"{rel:.2e}")

# ---------------------------------------------------------------------------------------------------------- 4. limite diluito
log("\n== 4. Limite diluito: confronto con il gas ideale")
comp = cb.mix(0.2)


def run(**kw):
    PA = kw.pop("PA", 1.2)
    return cb.Bubble(comp, 4.5e-6, f_kHz=26.5, PA_atm=PA, **kw).solve(n_cycles=5)


r0 = run(eos="ideal")
log(f"ideale riferimento: Tmax {r0.T.max():.4f} K, Pmax {r0.P.max() / 1e9:.5f} GPa, Rmin {r0.R.min() * 1e6:.5f} um")
for eos in ("vdw", "cs", "pr"):
    for eps in (1e-3, 1e-6):
        if eos == "pr":
            r = run(eos=eos, eos_opts=dict(a_scale=eps, b_scale=eps))
        else:
            r = run(eos=eos, eos_params=dict(a=a4 * eps, b=b4 * eps))
        log(f"  {eos:4s} costanti x {eps:g}: Tmax rel {r.T.max() / r0.T.max() - 1:+.2e}, Pmax rel {r.P.max() / r0.P.max() - 1:+.2e}, Rmin rel {r.R.min() / r0.R.min() - 1:+.2e}")
        rec("diluito", f"{eos} costanti x {eps:g}", f"Tmax {r.T.max() / r0.T.max() - 1:+.2e}; Pmax {r.P.max() / r0.P.max() - 1:+.2e}")
rl0 = cb.Bubble(comp, 4.5e-6, f_kHz=26.5, PA_atm=0.3).solve(n_cycles=3)
for eos in ("vdw", "cs", "pr"):
    rl = cb.Bubble(comp, 4.5e-6, f_kHz=26.5, PA_atm=0.3, eos=eos).solve(n_cycles=3)
    log(f"  {eos:4s} PA = 0.3 atm (nessun collasso; costanti vere): Tmax rel {rl.T.max() / rl0.T.max() - 1:+.2e}, Pmax rel {rl.P.max() / rl0.P.max() - 1:+.2e}, "
        f"Rmax rel {rl.R.max() / rl0.R.max() - 1:+.2e}")
    rec("diluito", f"{eos} PA 0.3 atm", f"Tmax {rl.T.max() / rl0.T.max() - 1:+.2e}; Pmax {rl.P.max() / rl0.P.max() - 1:+.2e}")

# PR con A = 0 e covolume = covolume vdW  ==  'hardcore'
rh = run(eos="hardcore")
bsc = b4 / (0.07780 * cb.R_GAS * pr.Tc / pr.Pc / cb.NA)
log(f"rapporto b_vdW/b_PR per specie: {np.array2string(bsc, precision=4)}")
# il fattore e' diverso per specie: si usa direttamente la costruzione con b PR = b vdW
pr_h = cb.Bubble(comp, 4.5e-6, f_kHz=26.5, PA_atm=1.2, eos="pr", eos_opts=dict(a_scale=0.0))
pr_h.eos.b = b4.copy()
pr_h.N0 = pr_h.eos.N_from_pressure(cb.P_ATM + 2 * cb.SIGMA / 4.5e-6, 4 / 3 * np.pi * (4.5e-6) ** 3, 300.0, np.array(comp) / np.sum(comp), K_B)
rph = pr_h.solve(n_cycles=5)
log(f"PR con A = 0 e b = b_vdW contro 'hardcore': Tmax {rph.T.max():.4f} vs {rh.T.max():.4f} (rel {rph.T.max() / rh.T.max() - 1:+.1e}), Pmax rel {rph.P.max() / rh.P.max() - 1:+.1e}, "
    f"Rmin rel {rph.R.min() / rh.R.min() - 1:+.1e}")
rec("pr_vs_hardcore", "A=0, b=b_vdW", f"Tmax {rph.T.max() / rh.T.max() - 1:+.1e}; Pmax {rph.P.max() / rh.P.max() - 1:+.1e}; Rmin {rph.R.min() / rh.R.min() - 1:+.1e}")
# CS con a = 0 contro hardcore a basso phi: stessa pressione a O(phi^2)
rc0 = run(eos="cs", eos_params=dict(a=a4 * 0, b=b4))
log(f"CS con a = 0 (solo repulsione) contro 'hardcore': Tmax {rc0.T.max():.1f} vs {rh.T.max():.1f}, Pmax {rc0.P.max() / 1e9:.3f} vs {rh.P.max() / 1e9:.3f} GPa, "
    f"Rmin {rc0.R.min() * 1e6:.3f} vs {rh.R.min() * 1e6:.3f} um (differiscono: Z_CS < 1/(1 - phi) per phi > 0)")
rec("cs_vs_hardcore", "a=0", f"Tmax {rc0.T.max():.1f} vs {rh.T.max():.1f}; Rmin {rc0.R.min() * 1e6:.3f} vs {rh.R.min() * 1e6:.3f}")

# ---------------------------------------------------------------------------------------------------------- 5. riproduzione bit a bit di ideal e vdw
log("\n== 5. Riproduzione bit a bit di 'ideal' e 'vdw' (copia contro originale, sola lettura)")
spec = importlib.util.spec_from_file_location("cavbubble_orig", ORIG)
co = importlib.util.module_from_spec(spec)
spec.loader.exec_module(co)
alleq = True
for name, comp_ in co.REF_CASES.items():
    for eos in ("ideal", "vdw"):
        ra = co.Bubble(comp_, 4.5e-6, f_kHz=26.5, PA_atm=1.2, T_liquid=300.0, eos=eos).solve(n_cycles=5)
        rb = cb.Bubble(comp_, 4.5e-6, f_kHz=26.5, PA_atm=1.2, T_liquid=300.0, eos=eos).solve(n_cycles=5)
        eq = all(np.array_equal(getattr(ra, k), getattr(rb, k)) for k in ("t", "R", "T", "N", "P", "Rdot")) and ra.n_vfloor == rb.n_vfloor and ra.status == rb.status
        mx = max(float(np.max(np.abs(getattr(ra, k) - getattr(rb, k)))) for k in ("t", "R", "T", "N", "P", "Rdot")) if ra.t.shape == rb.t.shape else float("nan")
        pc_eq = True
        for mode in ("frozen", "rebound"):
            for dens in ("P", "V"):
                xa = co.post_collapse(ra.profile(), mode, density_from=dens)
                xb = cb.post_collapse(rb.profile(), mode, density_from=dens)
                pc_eq &= all((xa[k] == xb[k]) or (isinstance(xa[k], float) and np.isnan(xa[k]) and np.isnan(xb[k])) for k in xa)
        cfa, cfb = co.collapse_flags(ra), cb.collapse_flags(rb)
        fl_eq = all(cfa[k] == cfb[k] for k in cfa)
        log(f"  {name:18s} {eos:6s}: dinamica identica {eq} (diff max {mx:.1e}), chimica frozen/rebound (P e V) identica {pc_eq}, collapse_flags identici {fl_eq}")
        alleq &= bool(eq and pc_eq and fl_eq)
rec("bit_a_bit", "ideal e vdw, 3 casi, einstein + chimica", str(alleq))
# modo nasa (53 specie), un ciclo
for eos in ("ideal", "vdw"):
    ra = co.Bubble(comp, 4.5e-6, f_kHz=26.5, PA_atm=1.2, mode="nasa", eos=eos).solve(n_cycles=1)
    rb = cb.Bubble(comp, 4.5e-6, f_kHz=26.5, PA_atm=1.2, mode="nasa", eos=eos).solve(n_cycles=1)
    eq = all(np.array_equal(getattr(ra, k), getattr(rb, k)) for k in ("t", "R", "T", "N", "P", "Rdot"))
    log(f"  modo 'nasa' 1 ciclo {eos:6s}: identico {eq}")
    alleq &= bool(eq)
    rec("bit_a_bit", f"nasa {eos}", str(eq))
log("TUTTO IDENTICO:", alleq)

# ---------------------------------------------------------------------------------------------------------- 6. stabilita' numerica
log("\n== 6. Stabilita' numerica: rtol 1e-8 contro 1e-10 (Ar y = 0.2, caso di riferimento; confronto sui picchi)")
for eos in ("ideal", "vdw", "cs", "pr"):
    t0 = time.time()
    ra = cb.Bubble(comp, 4.5e-6, f_kHz=26.5, PA_atm=1.2, eos=eos).solve(n_cycles=5, rtol=1e-8)
    rb = cb.Bubble(comp, 4.5e-6, f_kHz=26.5, PA_atm=1.2, eos=eos).solve(n_cycles=5, rtol=1e-10)
    log(f"  {eos:5s}: Tmax {ra.T.max():.3f} vs {rb.T.max():.3f} (rel {ra.T.max() / rb.T.max() - 1:+.1e}); Pmax rel {ra.P.max() / rb.P.max() - 1:+.1e}; "
        f"Rmin rel {ra.R.min() / rb.R.min() - 1:+.1e}; Rmax rel {ra.R.max() / rb.R.max() - 1:+.1e}  [{time.time() - t0:.0f} s]")
    rec("rtol", eos, f"Tmax {ra.T.max() / rb.T.max() - 1:+.1e}; Pmax {ra.P.max() / rb.P.max() - 1:+.1e}; Rmin {ra.R.min() / rb.R.min() - 1:+.1e}")

(BASE / "log").mkdir(exist_ok=True)
(BASE / "log" / "test_eos20.txt").write_text(out.getvalue(), encoding="utf-8")
with open(BASE / "data" / "test_eos20.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=["test", "item", "value", "note"])
    w.writeheader()
    w.writerows(rows)
