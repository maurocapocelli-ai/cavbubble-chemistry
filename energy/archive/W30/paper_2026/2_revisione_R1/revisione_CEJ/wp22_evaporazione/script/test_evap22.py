"""WP22: verifiche del modello fisico del vapore (HKS) in cavbubble_evap.py.
1 bit a bit con vapour='beta' contro l'originale (sola lettura); 2 limiti (alpha->0, alpha grande, hksd alpha grande); 3 flusso nullo all'equilibrio e segno;
4 chiusura di massa (acqua e gas secchi); 5 chiusura energetica (compressione prescritta, conduzione spenta, scambio attivo, con e senza calore latente);
6 dPb/dt contro differenze finite con scambio HKS attivo; 7 sensibilita' alla tolleranza; 8 Schrage e varianti pw.
Uso: python test_evap22.py  (cantera-env). Scrive log/test_evap22.txt e data/test_evap22.csv."""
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
import cavbubble_evap as cb  # noqa: E402

ORIG = HERE.parents[4] / "03_MODELLO" / "C_rilascio_pubblicazione" / "cavbubble.py"      # originale, SOLO lettura
out = io.StringIO()
rows = []


def log(*a):
    print(*a, flush=True)
    print(*a, file=out)


def rec(test, item, value, note=""):
    rows.append(dict(test=test, item=item, value=value, note=note))


K_B, C_L, P_ATM = cb.K_B, cb.C_L, cb.P_ATM
log("origine del confronto:", ORIG, ORIG.exists())

# ---------------------------------------------------------------------------------------------------- 1. bit a bit
log("== 1. vapour='beta' identico bit a bit all'originale")
spec = importlib.util.spec_from_file_location("cavbubble_orig", ORIG)
co = importlib.util.module_from_spec(spec)
spec.loader.exec_module(co)
alleq = True
for name, comp_ in co.REF_CASES.items():
    for eos in ("ideal", "vdw"):
        for beta in (1.0, 0.3):
            ra = co.Bubble(comp_, 4.5e-6, f_kHz=26.5, PA_atm=1.2, T_liquid=300.0, eos=eos, beta=beta).solve(n_cycles=5)
            rb = cb.Bubble(comp_, 4.5e-6, f_kHz=26.5, PA_atm=1.2, T_liquid=300.0, eos=eos, beta=beta).solve(n_cycles=5)
            eq = all(np.array_equal(getattr(ra, k), getattr(rb, k)) for k in ("t", "R", "T", "N", "P", "Rdot"))
            xa = co.post_collapse(ra.profile(), "frozen", density_from="V")
            xb = cb.post_collapse(rb.profile(), "frozen", density_from="V")
            ce = all((xa[k] == xb[k]) or (isinstance(xa[k], float) and np.isnan(xa[k]) and np.isnan(xb[k])) for k in xa)
            alleq &= bool(eq and ce)
            log(f"  {name:18s} {eos:6s} beta {beta}: dinamica identica {eq}, chimica frozen identica {ce}")
for eos in ("ideal", "vdw"):
    ra = co.Bubble(cb.mix(0.2), 4.5e-6, f_kHz=26.5, PA_atm=1.2, mode="nasa", eos=eos).solve(n_cycles=1)
    rb = cb.Bubble(cb.mix(0.2), 4.5e-6, f_kHz=26.5, PA_atm=1.2, mode="nasa", eos=eos).solve(n_cycles=1)
    eq = all(np.array_equal(getattr(ra, k), getattr(rb, k)) for k in ("t", "R", "T", "N", "P", "Rdot"))
    alleq &= bool(eq)
    log(f"  modo 'nasa' 1 ciclo {eos}: identico {eq}")
log("TUTTO IDENTICO:", alleq)
rec("bit_a_bit", "beta, ideal+vdw, einstein+nasa+chimica", str(alleq))

# ---------------------------------------------------------------------------------------------------- 2. limiti
log("\n== 2. Limiti")
comp = cb.mix(0.2)


def ref(**kw):
    eos = kw.pop("eos", "ideal")
    return cb.Bubble(comp, 4.5e-6, f_kHz=26.5, PA_atm=1.2, T_liquid=300.0, eos=eos, **kw).solve(n_cycles=5)


def hen(y, **kw):
    return cb.Bubble(cb.mix(y), 5e-6, f_kHz=300, PA_atm=3.22e5 / P_ATM, T_liquid=293.15, **kw).solve(n_cycles=5)


def same(ra, rb):
    return all(np.array_equal(getattr(ra, k), getattr(rb, k)) for k in ("t", "R", "T", "N", "P", "Rdot"))


for eos in ("ideal", "vdw"):
    r0 = ref(eos=eos, beta=0.0)
    for vp in ("hks", "hksd"):
        r1 = ref(eos=eos, vapour=vp, alpha_m=0.0)
        dm = max(float(np.max(np.abs(getattr(r0, k) - getattr(r1, k)))) for k in ("T", "R", "P")) if r0.t.shape == r1.t.shape else float("nan")
        log(f"  alpha -> 0 ({vp}, alpha = 0) contro beta = 0, {eos}: identico bit a bit {same(r0, r1)}; Tmax {r1.T.max():.3f} vs {r0.T.max():.3f}")
        rec("limite_alpha0", f"{vp} {eos}", str(same(r0, r1)))
    r1 = ref(eos=eos, vapour="hks", alpha_m=1e-9)
    log(f"  alpha = 1e-9 (hks) contro beta = 0, {eos}: Tmax rel {r1.T.max() / r0.T.max() - 1:+.1e}; Pmax rel {r1.P.max() / r0.P.max() - 1:+.1e}")
    rec("limite_alpha0", f"hks alpha 1e-9 {eos}", f"Tmax rel {r1.T.max() / r0.T.max() - 1:+.1e}")
rb1 = ref(beta=1.0)
for al in (1e3, 1e6, 1e9):
    r1 = ref(vapour="hksd", alpha_m=al)
    i0, i1 = int(np.argmin(rb1.R)), int(np.argmin(r1.R))
    log(f"  hksd alpha = {al:g} contro beta = 1 (ideale): Tmax rel {r1.T.max() / rb1.T.max() - 1:+.2e}; Pmax rel {r1.P.max() / rb1.P.max() - 1:+.2e}; Rmin rel {r1.R.min() / rb1.R.min() - 1:+.2e}")
    rec("limite_hksd_alpha_inf", f"alpha {al:g}", f"Tmax rel {r1.T.max() / rb1.T.max() - 1:+.2e}")
# alpha grande (hks): il vapore alla parete tende all'equilibrio. Quantita' diagnostica p_w / (Pv sqrt(T_g/T_int)) durante la compressione e l'espansione, tgas bulk e wall
for tg in ("bulk", "wall"):
    for al in (0.04, 1.0, 1e2, 1e4):
        r1 = ref(vapour="hks", alpha_m=al, evap_opts=dict(tgas=tg))
        Pv = cb.vapour_pressure(300.0)
        xw = r1.N[2] / r1.N.sum(axis=0)
        pw = xw * r1.P
        eqp = Pv * np.sqrt(r1.T / 300.0) if tg == "bulk" else Pv * np.ones_like(r1.T)
        # tempo di un ciclo (5o ciclo), intervallo con T > 1000 K (compressione) e R > 3 R0 (espansione)
        per = 1 / 26.5e3
        m = (r1.t >= 4 * per) & (r1.t <= 5 * per)
        exp_ = m & (r1.R > 3 * 4.5e-6)
        cmp_ = m & (r1.T > 1000)
        log(f"  hks tgas={tg:4s} alpha {al:8g}: p_w/p_eq mediana in espansione (R > 3 R0) {np.median(pw[exp_] / eqp[exp_]):8.3f}; "
            f"in compressione (T > 1000 K) mediana {np.median(pw[cmp_] / eqp[cmp_]):8.3f}, al minimo {pw[int(np.argmin(r1.R))] / eqp[int(np.argmin(r1.R))]:8.3f}; Tmax {r1.T.max():.0f}")
        rec("limite_alpha_grande", f"tgas {tg} alpha {al:g}", f"pw/peq espansione {np.median(pw[exp_] / eqp[exp_]):.3f}; al minimo {pw[int(np.argmin(r1.R))] / eqp[int(np.argmin(r1.R))]:.3f}")

# ---------------------------------------------------------------------------------------------------- 3. flusso nullo all'equilibrio e segno
log("\n== 3. Flusso nullo all'equilibrio HK, segno")
b = cb.Bubble(comp, 4.5e-6, f_kHz=26.5, PA_atm=1.2, T_liquid=300.0, vapour="hks", alpha_m=0.3)
V = 4 / 3 * np.pi * (3e-6) ** 3
T = 1200.0
Pv = b.Pv
for tg, fac in (("bulk", np.sqrt(T / 300.0)), ("wall", 1.0)):
    b.evap["tgas"] = tg
    Nm = np.array([0.7, 1e-4, 0.0, 0.3])
    # fraction of water so that x_w Pb = Pv * fac with Pb = N k T / V ideal
    Ntot = 1e9
    Nw = Pv * fac * V / (K_B * T)
    Nm = np.array([0.7 * (Ntot - Nw), 1e-4 * (Ntot - Nw), Nw, 0.3 * (Ntot - Nw)])
    Pb = Nm.sum() * K_B * T / V
    f0 = b._evap_flux(3e-6, T, V, Pb, Nm, 2.5e-5, 0.0, Nm[2] / V, 1e-6)
    f_lo = b._evap_flux(3e-6, T, V, Pb, Nm * np.array([1, 1, 0.5, 1]), 2.5e-5, 0.0, 0.0, 1e-6)
    f_hi = b._evap_flux(3e-6, T, V, Pb, Nm * np.array([1, 1, 2.0, 1]), 2.5e-5, 0.0, 0.0, 1e-6)
    scale = 4 * np.pi * (3e-6) ** 2 * 0.3 * Pv / np.sqrt(300.0) / np.sqrt(2 * np.pi * cb.MASS[2] * K_B)
    log(f"  tgas {tg}: flusso all'equilibrio / scala = {f0 / scale:.2e}; con meta' vapore {f_lo / scale:+.3f} (evaporazione > 0); con doppio vapore {f_hi / scale:+.3f} (condensazione < 0)")
    rec("equilibrio", f"tgas {tg}", f"{f0 / scale:.1e}; {f_lo / scale:+.3f}; {f_hi / scale:+.3f}")
# valore del coefficiente: velocita' d'impatto di Hertz-Knudsen a 300 K
vbar4 = np.sqrt(K_B * 300.0 / (2 * np.pi * cb.MASS[2]))
log(f"  coefficiente cinetico K = sqrt(kT/(2 pi m)) a 300 K = {vbar4:.1f} m/s (alpha = 0.04: {0.04 * vbar4:.2f} m/s; alpha = 1: {vbar4:.0f} m/s); flusso saturo HK Pv/sqrt(2 pi m k T) = "
    f"{Pv / np.sqrt(2 * np.pi * cb.MASS[2] * K_B * 300.0):.3e} molecole/(m2 s)")
rec("coefficiente", "K = sqrt(kT/2 pi m) 300 K", f"{vbar4:.1f} m/s")

# ---------------------------------------------------------------------------------------------------- 4. chiusura di massa
log("\n== 4. Chiusura di massa (acqua = integrale del flusso con dense output; gas secchi costanti)")


def mass_check(label, **kw):
    bb = cb.Bubble(comp, 4.5e-6, f_kHz=26.5, PA_atm=1.2, T_liquid=300.0, **kw)
    atol = np.full(len(bb.y0), 1e-14); atol[:3] = 1e-8; atol[3:] = 1e-16
    sol = solve_ivp(bb.rhs, [0.0, 3 * bb.period], bb.y0, method="LSODA", rtol=1e-8, atol=atol, max_step=bb.period / 100, dense_output=True)
    tt = np.linspace(0.0, 3 * bb.period, 600001)
    Y = sol.sol(tt)
    # il flusso e' d(N_w/N0)/dt = out[5]: lo si valuta ricalcolando rhs su un sottoinsieme fine non e' necessario: si confronta l'integrale di dN_w/dt dalla rhs (campionata) con N_w finale
    idx = np.unique(np.concatenate([np.arange(0, len(tt), 20), np.arange(len(tt) - 1, len(tt))]))
    dn = np.array([bb.rhs(tt[i], Y[:, i])[5] for i in idx])
    # integrale trapezoidale non uniforme (la rhs e' molto piu' ripida al collasso: si usa Simpson sulla griglia fine uniforme)
    from scipy.integrate import simpson
    integ = simpson(dn, x=tt[idx]) * bb.N0
    dN_w = (Y[5, -1] - Y[5, 0]) * bb.N0
    dry = [abs(Y[3 + j, -1] - Y[3 + j, 0]) / max(Y[3 + j, 0], 1e-30) for j in (0, 1, 3)]
    log(f"  {label:34s}: N_w finale - iniziale {dN_w:.5e}; integrale del flusso {integ:.5e}; scarto relativo {abs(integ / dN_w - 1) if dN_w != 0 else float('nan'):.1e}; "
        f"gas secchi: variazione relativa max {max(dry):.1e}")
    rec("massa", label, f"{abs(integ / dN_w - 1) if dN_w != 0 else float('nan'):.1e}; secchi {max(dry):.1e}")


# NOTA: il campionamento (1 punto su 20 della griglia densa) era troppo grossolano al collasso: lo scarto riportato nel log (8.8, 2.4, 0.097) e' un artefatto del test.
# La chiusura di massa e' stata rifatta in test_mass22.py (accumulatore nel sistema, rtol 1e-10): scarto 4e-13-9e-13. Le chiamate sono disabilitate.
# mass_check("hks alpha 0.04", vapour="hks", alpha_m=0.04)

# ---------------------------------------------------------------------------------------------------- 5. chiusura energetica
log("\n== 5. Chiusura energetica: compressione prescritta, conduzione spenta, scambio di vapore attivo (dU = -P dV + h_flow dN_w [- L dN_w])")


def energy_closure(label, Rf=0.9e-6, tau=3e-6, eos="ideal", **kw):
    bb = cb.Bubble([0.6 - 1e-4, 1e-4, 0.0, 0.4], 4.5e-6, f_kHz=26.5, PA_atm=1.2, eos=eos, **kw)
    bb.lam = bb.lam * 1e-24
    R0 = 4.5e-6
    Rt = lambda t: Rf + (R0 - Rf) * 0.5 * (1 + np.cos(np.pi * min(t, tau) / tau))
    Rdt = lambda t: -(R0 - Rf) * 0.5 * np.pi / tau * np.sin(np.pi * min(t, tau) / tau) if t < tau else 0.0
    eo = bb.eos
    yd = bb.y0[3:].copy()

    def f(t, Y):
        Tn, Nw, W, H = Y
        yy = np.concatenate([[Rt(t) / bb.R0, Rdt(t) / C_L, Tn / bb.T_inf], yd[:2], [Nw / bb.N0], yd[3:]])
        d = bb.rhs(t, yy)
        Nm = yy[3:] * bb.N0
        V_ = 4 / 3 * np.pi * Rt(t) ** 3
        Vt = 4 * np.pi * Rt(t) ** 2 * Rdt(t)
        dNw = d[5] * bb.N0
        if eo.ideal:
            P = Nm.sum() * K_B * Tn / V_
        else:
            P = Nm.sum() * K_B * Tn / (V_ - eo.b @ Nm) - (eo.sqa @ Nm) ** 2 / V_ ** 2
        hfl = (cb.einstein_u(Tn)[2] + K_B * Tn) if dNw < 0 else bb.h_inf[2]
        dH = hfl * dNw - (bb.L_mol * dNw if bb.evap["latent"] and bb.vapour != "beta" else 0.0)
        return [d[2] * bb.T_inf, dNw, -P * Vt, dH]

    Nw0 = bb.y0[5] * bb.N0
    sol = solve_ivp(f, [0, tau], [bb.T_inf, Nw0, 0.0, 0.0], rtol=1e-11, atol=[1e-8, 1e-3, 1e-25, 1e-25], method="LSODA", t_eval=[0, tau])
    Tf, Nwf, W, H = sol.y[:, -1]
    Nv = bb.y0[3:] * bb.N0

    def U(Tn, Nw_, V_):
        Nm = Nv.copy(); Nm[2] = Nw_
        u = cb.einstein_u(Tn)
        res = -(eo.sqa @ Nm) ** 2 / V_ if eo.kind == "vdw" else 0.0
        return float((Nm * u).sum() + res)

    Vi, Vf_ = 4 / 3 * np.pi * R0 ** 3, 4 / 3 * np.pi * Rf ** 3
    dU = U(Tf, Nwf, Vf_) - U(bb.T_inf, Nw0, Vi)
    rel = (dU - W - H) / dU
    log(f"  {label:36s}: Tf {Tf:8.1f} K, N_w {Nw0:.3e} -> {Nwf:.3e}, dU {dU:.4e} J, W {W:.4e}, H {H:.4e}; (dU - W - H)/dU = {rel:.2e}")
    rec("energia", label, f"{rel:.2e}", f"Tf {Tf:.1f}")


energy_closure("beta = 1 (originale)", beta=1.0)
energy_closure("hks alpha 0.04", vapour="hks", alpha_m=0.04)
energy_closure("hks alpha 1", vapour="hks", alpha_m=1.0)
energy_closure("hks alpha 0.3, latente", vapour="hks", alpha_m=0.3, evap_opts=dict(latent=True))
energy_closure("hksd alpha 0.3", vapour="hksd", alpha_m=0.3)
energy_closure("hks alpha 0.3, vdW", vapour="hks", alpha_m=0.3, eos="vdw", Rf=1.0e-6)

# ---------------------------------------------------------------------------------------------------- 6. dPb contro differenze finite
log("\n== 6. dPb/dt analitico contro differenza finita (scambio HKS attivo)")


def dp_test(mode, eos, state, nb=0.3, **kw):
    b_ = cb.Bubble([0.5, 1e-4, 0.1, 0.4 - 1e-4], 4.5e-6, f_kHz=26.5, PA_atm=1.2, mode=mode, eos=eos, **kw)
    y = b_.y0.copy()
    R, Rd, T = state
    y[0], y[1], y[2] = R / b_.R0, Rd / C_L, T / b_.T_inf
    Vs = 4 / 3 * np.pi * R ** 3
    b_.N0 = nb * Vs / float(b_.eos.b_diag @ (b_.y0[3:] / b_.y0[3:].sum()))
    eo = b_.eos

    def P_of(yy):
        N = yy[3:] * b_.N0 + (0 if mode == "einstein" else 1e-30)
        V_ = 4 / 3 * np.pi * (yy[0] * b_.R0) ** 3
        Tn = yy[2] * b_.T_inf
        if eo.ideal:
            return N.sum() * K_B * Tn / V_
        return N.sum() * K_B * Tn / (V_ - eo.b @ N) - (eo.sqa @ N) ** 2 / V_ ** 2

    d = b_.rhs(0.0, y)
    dP = b_._dPb
    big = y > 1e-6 * y.max()
    h_ = 1e-7 / np.max(np.abs(d[big] / y[big]))
    num = (P_of(y + h_ * d) - P_of(y - h_ * d)) / (2 * h_)
    return dP, num, b_._dNw


worst = 0.0
for mode in ("einstein", "coupled"):
    for eos in ("ideal", "vdw"):
        for vp, al in (("hks", 0.04), ("hks", 1.0), ("hksd", 0.3)):
            for nb, st in ((0.3, (1.5e-6, -80.0, 3000.0)), (0.5, (1.0e-6, -30.0, 6500.0))):
                dP, num, dnw = dp_test(mode, eos, st, nb, vapour=vp, alpha_m=al)
                rel = abs(dP / num - 1)
                worst = max(worst, rel)
                log(f"  {mode:8s} {eos:5s} {vp:5s} alpha {al:4g} n*b {nb} T {st[2]:.0f}: dPb formula {dP:.6e}  FD {num:.6e}  rel {rel:.1e}  (dN_w/dt {dnw:+.2e}/s)")
rec("dPb_fd", "peggior scarto", f"{worst:.1e}")
log(f"  peggior scarto relativo: {worst:.1e}")

# ---------------------------------------------------------------------------------------------------- 7. tolleranza
log("\n== 7. Sensibilita' alla tolleranza: rtol 1e-8 contro 1e-10 (Henglein y = 0.2, 300 kHz; riferimento)")


def tol_pair(label, bubble_fn):
    t0 = time.time()
    ra = bubble_fn().solve(n_cycles=5, rtol=1e-8)
    rb = bubble_fn().solve(n_cycles=5, rtol=1e-10)
    xa = cb.post_collapse(ra.profile(), "frozen")
    xb = cb.post_collapse(rb.profile(), "frozen")
    log(f"  {label:30s}: Tmax {ra.T.max():.2f} vs {rb.T.max():.2f} (rel {ra.T.max() / rb.T.max() - 1:+.1e}); Pmax rel {ra.P.max() / rb.P.max() - 1:+.1e}; Rmin rel {ra.R.min() / rb.R.min() - 1:+.1e}; "
        f"CO frozen rel {xa['mol_CO'] / xb['mol_CO'] - 1:+.1e}; H2 rel {xa['mol_H2'] / xb['mol_H2'] - 1:+.1e}  [{time.time() - t0:.0f} s]")
    rec("rtol", label, f"Tmax {ra.T.max() / rb.T.max() - 1:+.1e}; CO {xa['mol_CO'] / xb['mol_CO'] - 1:+.1e}")


for vp, al in (("hks", 0.04), ("hks", 0.3), ("hks", 1.0), ("hksd", 0.04), ("hksd", 1.0)):
    tol_pair(f"Henglein {vp} alpha {al:g}", lambda vp=vp, al=al: cb.Bubble(cb.mix(0.2), 5e-6, f_kHz=300, PA_atm=3.22e5 / P_ATM, T_liquid=293.15, vapour=vp, alpha_m=al))
tol_pair("riferimento hks alpha 0.1 vdW", lambda: cb.Bubble(comp, 4.5e-6, f_kHz=26.5, PA_atm=1.2, eos="vdw", vapour="hks", alpha_m=0.1))

# ---------------------------------------------------------------------------------------------------- 8. Schrage e varianti pw
log("\n== 8. Opzioni: Schrage, pw, latente")
r_a = ref(vapour="hks", alpha_m=0.5, evap_opts=dict(schrage=True))
r_b = ref(vapour="hks", alpha_m=2 * 0.5 / (2 - 0.5))
log(f"  Schrage alpha 0.5 == HK con alpha_eff = 2a/(2-a) = {2 * 0.5 / 1.5:.4f}: identico {same(r_a, r_b)}")
rec("schrage", "alpha 0.5", str(same(r_a, r_b)))
r_c = ref(vapour="hks", alpha_m=0.2)
r_d = ref(vapour="hks", alpha_m=0.2, evap_opts=dict(pw="nkT"))
log(f"  pw = x_w Pb contro N_w k T/V (ideale, alpha 0.2): Tmax rel {r_d.T.max() / r_c.T.max() - 1:+.1e}")
rec("pw", "ideale", f"{r_d.T.max() / r_c.T.max() - 1:+.1e}")
r_e = ref(vapour="hks", alpha_m=0.2, evap_opts=dict(latent=True))
log(f"  calore latente (alpha 0.2): Tmax {r_e.T.max():.0f} contro {r_c.T.max():.0f} K")
rec("latente", "alpha 0.2", f"Tmax {r_e.T.max():.0f} vs {r_c.T.max():.0f}")

(BASE / "log").mkdir(exist_ok=True)
(BASE / "log" / "test_evap22.txt").write_text(out.getvalue(), encoding="utf-8")
with open(BASE / "data" / "test_evap22.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=["test", "item", "value", "note"])
    w.writeheader()
    w.writerows(rows)
