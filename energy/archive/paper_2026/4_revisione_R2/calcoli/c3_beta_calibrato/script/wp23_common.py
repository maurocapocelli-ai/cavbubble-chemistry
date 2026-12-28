"""R2 (commento 3): copia di W30 wp23_common.py con beta=job.get("beta", 1.0) nei tre Bubble(...); nessun altro cambiamento.
WP23 - coupled-kinetics cost floor: common functions.

Model: cavbubble.py (copy of 03_MODELLO/C_rilascio_pubblicazione/cavbubble.py, v1.0.0, unmodified), eos 'ideal' or 'vdw'.

Definitions (same as wp3/wp3b/wp12/wp17/wp20, script wp12_common.py, with the single-file code):
  * 8 acoustic cycles, T_liquid 300 K (293.15 K for Henglein and Merouani-Hamdaoui), P0 = 1 atm, beta = 1.
  * W_k = |sum 0.5 (Pinf_i + Pinf_{i+1}) dV - P0 (V_end - V_start)| over cycle k (k = 5, 6, 7, i.e. cycles 6-8); W = mean(W5, W6, W7); W_ratio = max/min.
    (-closed integral of Pinf dV; the P0 term corrects the closure of the cycle.)
  * Frozen and rebound floors from the einstein (chemistry-free) run, as in the paper:
      naive      : n = yield of the strongest collapse (global radius minimum) of the first five cycles, post_collapse(profile[:5 cycles]);
                   E = W / (n M)  [kWh/kg]
      per cycle  : E = (W5+W6+W7) / ((n5+n6+n7) M), n_k = yield of the deepest collapse of cycle k (k = 5, 6, 7, 0-indexed)
    van der Waals: chemistry started from the real density N/V ('V') or from the ideal-gas density at the profile pressure ('P').
  * COUPLED (mode='coupled': 53 species, GRI-Mech 3.0 kinetics inside the bubble energy balance and volume, NASA polynomials capped at tcap = 5000 K):
      (A) full run of 8 cycles; product inventory n_prod(t) = N_prod(t)/N_A; the yield of cycle k is the net change of the inventory over the cycle
          dn_k = n(t_{k+1}) - n(t_k) (t_k = k/f); the 'strongest collapse of the first five cycles' is the global radius minimum for t < 5/f and
          n_cpl = dn of its cycle. W is taken from the SAME coupled run (mean of cycles 6-8).  E_cpl = W_cpl / (n_cpl M)  [primary coupled floor, 'cpl_full'].
          Variants: W of the same cycle as the yield ('cpl_full_Wk'), best cycle of the first five (min_k W_k/(dn_k M)), steady value
          (cycles 6-8 inventory change: tends to 0 or negative because the closed bubble keeps its products).
      (B) fresh-gas restart ('cpl_fresh'): the coupled integration starts at the beginning of the cycle that contains the strongest collapse, from the state
          of the chemistry-free run (R, Rdot, T and the numbers of Ar, N2, H2O, CO2 at that time, no products) and runs for one cycle. It isolates the chemical
          effect (heat of reaction and change of the number of molecules) from the transient that the full run has when the strongest collapse is not in the first
          cycle. E = W / (n M) with W = mean(W5..7) of the chemistry-free run (same W as frozen and rebound) -> the ratio to frozen is the ratio of the yields.
Failure handling: a coupled run that does not reach the end (status != 0, exception) or that has T above 12000 K is recorded with its status; its floors are NaN (missing, never 0).
Python: C:/Users/mauro/miniconda3/envs/cantera-env/python.exe (numpy, scipy, cantera)."""
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import cavbubble as cb                                       # noqa: E402
from cavbubble import Bubble, mix, post_collapse, C_L, NA, M_CO2, M_H2, KWH, P_ATM   # noqa: E402

DATA = ROOT / "data"
TRAJ = DATA / "traj"
DATA.mkdir(exist_ok=True)
TRAJ.mkdir(exist_ok=True)
T_FAIL = 12000.0


def comp_ar_co2(y):
    return mix(y, "Ar")


AR_H2O = [0.9999, 1e-4, 0.0, 0.0]


def cycle_W(b, r, f_kHz, P0, ks=(5, 6, 7)):
    """W_k for the cycles ks (0-indexed): |int Pinf dV - P0 dV|, trapezoid on the solver output."""
    per = 1.0 / (f_kHz * 1e3)
    out = {}
    for k in ks:
        m = (r.t >= k * per) & (r.t <= (k + 1) * per)
        if m.sum() < 3:
            out[k] = float("nan")
            continue
        V = 4 / 3 * np.pi * r.R[m] ** 3
        Pi = b.forcing(r.t[m])
        out[k] = float(abs(np.sum(0.5 * (Pi[1:] + Pi[:-1]) * np.diff(V)) - P0 * (V[-1] - V[0])))
    return out


def solve_from(b, y0, t0, t_end, rtol):
    """Same integration as Bubble.solve (LSODA, atol, max_step = period/100) from an arbitrary state y0 at t0. Returns (sol, t, R, T, N, Rdot)."""
    from scipy.integrate import solve_ivp
    atol = np.full(len(y0), 1e-14); atol[:3] = 1e-8; atol[3:] = 1e-16
    sol = solve_ivp(b.rhs, [t0, t_end], y0, method="LSODA", rtol=rtol, atol=atol, max_step=b.period / 100)
    return sol


def einstein_part(job):
    """Chemistry-free run + frozen/rebound floors. Returns (row, res, bubble)."""
    eos = job["eos"]
    comp, R0, f, PA = job["comp"], job["R0_um"] * 1e-6, job["f_kHz"], job["PA_atm"]
    T, P0 = job.get("T", 300.0), job.get("P0", P_ATM)
    rtol = job.get("rtol", 1e-8)
    prod = job["product"]
    Mw = M_CO2 if prod == "CO" else M_H2
    dens = ("V", "P") if eos != "ideal" else ("P",)
    row = {}
    t0 = time.time()
    b = Bubble(comp, R0, f_kHz=f, PA_atm=PA, P0=P0, T_liquid=T, eos=eos, beta=job.get("beta", 1.0))
    r = b.solve(n_cycles=8, rtol=rtol)
    per = 1.0 / (f * 1e3)
    row["ein_status"] = int(r.status)
    row["ein_wall_s"] = time.time() - t0
    Ws = cycle_W(b, r, f, P0)
    W = float(np.mean(list(Ws.values())))
    row.update(W5=Ws[5], W6=Ws[6], W7=Ws[7], W_J=W, W_ratio=float(max(Ws.values()) / max(min(Ws.values()), 1e-30)),
               Tmax_K=float(r.T.max()), Rmax_um=float(r.R.max() * 1e6), Rmin_um=float(r.R.min() * 1e6),
               Mach_max=float(np.abs(r.Rdot).max() / C_L), phi_max=float(r.packing().max()), rho_max=float(r.rho_gas().max()))
    prof_all = r.profile()
    n5 = int(np.searchsorted(r.t, 5 * per))
    prof5 = prof_all[:n5]
    # strongest collapse of the first five cycles (with 100 ns of trajectory after it, as in post_collapse)
    try:
        i_star = cb.select_collapse(prof5)
        row["i_star_cycle"] = int(prof5[i_star, 0] // per)
        row["Tc_K"] = float(prof5[i_star, 2])
        row["Rmin_star_um"] = float(prof5[i_star, 1] * 1e6)
        row["Mach_star"] = float(np.abs(r.Rdot[: n5][max(0, i_star - 200): i_star + 200]).max() / C_L)
    except Exception as e:  # noqa: BLE001
        i_star = None
        row["err_select"] = str(e)[:60]
    for d in dens:
        for mode, tg in ((("frozen", "fz"),) if job.get("skip_rebound") else (("frozen", "fz"), ("rebound", "rb"))):
            nm = {}
            try:
                x = post_collapse(prof5, mode, density_from=d)
                nm["n"] = x["mol_" + prod]
            except Exception as e:  # noqa: BLE001
                nm["n"] = float("nan")
                row[f"err_{tg}_{d}"] = str(e)[:60].replace("\n", " ")
            row[f"n_{tg}_{d}"] = nm["n"]
            row[f"E_naive_{tg}_{d}"] = W / (nm["n"] * Mw * KWH) if nm["n"] and nm["n"] > 0 else float("nan")
            # per cycle (cycles 6-8)
            nk = []
            for k in (5, 6, 7):
                m = (r.t >= k * per) & (r.t <= (k + 1) * per)
                idx = np.where(m)[0]
                i = int(idx[np.argmin(r.R[idx])])
                try:
                    x = post_collapse(prof_all, mode, index=i, density_from=d)
                    nk.append(x["mol_" + prod])
                except Exception as e:  # noqa: BLE001
                    nk.append(float("nan"))
                    row[f"err_{tg}_{d}_c{k}"] = str(e)[:60].replace("\n", " ")
                row[f"n_{tg}_{d}_c{k}"] = nk[-1]
            s = np.nansum(nk) if not np.any(np.isnan(nk)) else float("nan")
            row[f"E_cyc_{tg}_{d}"] = (sum(Ws.values()) / (s * Mw * KWH)) if (s == s and s > 0) else float("nan")
    return row, r, b


def coupled_full(job, r_ein):
    """(A) full coupled run of 8 cycles."""
    eos = job["eos"]
    comp, R0, f, PA = job["comp"], job["R0_um"] * 1e-6, job["f_kHz"], job["PA_atm"]
    T, P0 = job.get("T", 300.0), job.get("P0", P_ATM)
    rtol = job.get("rtol", 1e-8)
    prod = job["product"]
    Mw = M_CO2 if prod == "CO" else M_H2
    mech, tcap = job.get("mech", "gri30"), job.get("tcap", 5000.0)
    per = 1.0 / (f * 1e3)
    row = {"cpl_mech": mech, "cpl_tcap": tcap}
    t0 = time.time()
    try:
        b = Bubble(comp, R0, f_kHz=f, PA_atm=PA, P0=P0, T_liquid=T, eos=eos, beta=job.get("beta", 1.0), mode="coupled", mech=mech, tcap=tcap)
        c = b.solve(n_cycles=8, rtol=rtol)
    except Exception as e:  # noqa: BLE001
        row.update(cpl_status="exception", cpl_msg=str(e)[:100].replace("\n", " "), cpl_wall_s=time.time() - t0)
        return row, None
    row["cpl_wall_s"] = time.time() - t0
    row["cpl_status"] = int(c.status)
    row["cpl_nsteps"] = int(len(c.t))
    row["cpl_t_reached_cycles"] = float(c.t[-1] / per)
    row["cpl_Tmax_K"] = float(c.T.max())
    row["cpl_cap_active"] = bool(c.T.max() > tcap)
    row["cpl_Mach_max"] = float(np.abs(c.Rdot).max() / C_L)
    row["cpl_Rmin_um"] = float(c.R.min() * 1e6)
    names = list(c.species)
    jP = names.index(prod)
    jO = {"CO": names.index("CO"), "H2": names.index("H2")}
    inv = c.N[jP] / NA
    row["cpl_ok"] = bool(c.status == 0 and c.T.max() <= T_FAIL and np.all(np.isfinite(c.N)))
    if c.status != 0:
        row["cpl_msg"] = "solve_ivp status %d" % c.status
    elif c.T.max() > T_FAIL:
        row["cpl_msg"] = "Tmax above 12000 K"
    # per-cycle bookkeeping
    nsamples = {}
    def at(tq):
        return float(np.interp(tq, c.t, inv))
    Wc = cycle_W(b, c, f, P0, ks=range(8))
    for k in range(8):
        if (k + 1) * per <= c.t[-1] * (1 + 1e-9):
            row[f"cpl_dn_c{k + 1}"] = at((k + 1) * per) - at(k * per)
        else:
            row[f"cpl_dn_c{k + 1}"] = float("nan")
        row[f"cpl_W_c{k + 1}"] = Wc[k]
        m = (c.t >= k * per) & (c.t <= (k + 1) * per)
        row[f"cpl_Rmin_c{k + 1}_um"] = float(c.R[m].min() * 1e6) if m.any() else float("nan")
        row[f"cpl_Tmax_c{k + 1}_K"] = float(c.T[m].max()) if m.any() else float("nan")
    row["cpl_inv_end_mol"] = float(inv[-1])
    row["cpl_inv_5cycles_mol"] = at(min(5 * per, c.t[-1]))
    if jP != jO["CO"]:
        pass
    row["cpl_other_CO_end"] = float(c.N[jO["CO"], -1] / NA)
    row["cpl_other_H2_end"] = float(c.N[jO["H2"], -1] / NA)
    # strongest collapse of the first five cycles: global radius minimum for t < 5 periods
    m5 = c.t < 5 * per
    i5 = int(np.argmin(np.where(m5, c.R, np.inf)))
    kc = int(c.t[i5] // per)
    row["cpl_i_star_cycle"] = kc + 1                       # 1-indexed in the output
    row["cpl_Tc_K"] = float(c.T[i5])
    row["cpl_Rmin_star_um"] = float(c.R[i5] * 1e6)
    row["cpl_n_star"] = row[f"cpl_dn_c{kc + 1}"]
    # window variant: from the radius maximum before the collapse to 100 ns after
    lo = c.t[i5] - 0.5 * per
    mm = (c.t >= max(lo, 0.0)) & (c.t <= c.t[i5])
    ib = int(np.where(mm)[0][np.argmax(c.R[mm])]) if mm.any() else 0
    row["cpl_n_star_window"] = at(min(c.t[i5] + 1e-7, c.t[-1])) - float(inv[ib])
    Wm = float(np.mean([Wc[5], Wc[6], Wc[7]]))
    row["cpl_W_J"] = Wm
    row["cpl_W_ratio"] = float(max(Wc[5], Wc[6], Wc[7]) / max(min(Wc[5], Wc[6], Wc[7]), 1e-30))
    n = row["cpl_n_star"]
    ok = row["cpl_ok"]
    row["E_cpl_full"] = Wm / (n * Mw * KWH) if (ok and n == n and n > 0) else float("nan")
    row["E_cpl_full_Wk"] = Wc[kc] / (n * Mw * KWH) if (ok and n == n and n > 0) else float("nan")
    nw = row["cpl_n_star_window"]
    row["E_cpl_full_window"] = Wm / (nw * Mw * KWH) if (ok and nw > 0) else float("nan")
    # best cycle among the first five
    best = float("nan")
    if ok:
        vals = [Wc[k] / (row[f"cpl_dn_c{k + 1}"] * Mw * KWH) for k in range(5) if row[f"cpl_dn_c{k + 1}"] > 0]
        best = min(vals) if vals else float("nan")
    row["E_cpl_best_cycle"] = best
    s = float(np.nansum([row[f"cpl_dn_c{k}"] for k in (6, 7, 8)]))
    row["cpl_dn_ss_sum"] = s
    row["E_cpl_steady"] = (sum([Wc[5], Wc[6], Wc[7]]) / (s * Mw * KWH)) if (ok and s > 0) else float("nan")
    if job.get("save_traj"):
        np.savez_compressed(TRAJ / (job["tag"].replace("|", "_") + ".npz"), t=c.t, R=c.R, T=c.T, prod=inv,
                            CO=c.N[jO["CO"]] / NA, H2=c.N[jO["H2"]] / NA, CO2=c.N[names.index("CO2")] / NA, per=per)
    return row, (b, c)


def coupled_fresh(job, r_ein, i_cycle):
    """(B) fresh-gas restart at the beginning of cycle `i_cycle` (0-indexed) of the strongest collapse, from the chemistry-free state."""
    eos = job["eos"]
    comp, R0, f, PA = job["comp"], job["R0_um"] * 1e-6, job["f_kHz"], job["PA_atm"]
    T, P0 = job.get("T", 300.0), job.get("P0", P_ATM)
    rtol = job.get("rtol", 1e-8)
    prod = job["product"]
    Mw = M_CO2 if prod == "CO" else M_H2
    mech, tcap = job.get("mech", "gri30"), job.get("tcap", 5000.0)
    per = 1.0 / (f * 1e3)
    row = {}
    t0 = time.time()
    try:
        b = Bubble(comp, R0, f_kHz=f, PA_atm=PA, P0=P0, T_liquid=T, eos=eos, beta=job.get("beta", 1.0), mode="coupled", mech=mech, tcap=tcap)
        tstart = i_cycle * per
        i0 = int(np.searchsorted(r_ein.t, tstart))
        ts = float(r_ein.t[i0])
        y0 = np.zeros(len(b.y0))
        y0[0], y0[1], y0[2] = r_ein.R[i0] / b.R0, r_ein.Rdot[i0] / C_L, r_ein.T[i0] / b.T_inf
        for a, nm in enumerate(("AR", "N2", "H2O", "CO2")):
            y0[3 + b.idx[a]] = r_ein.N[a, i0] / b.N0
        sol = solve_from(b, y0, ts, (i_cycle + 1) * per, rtol)
    except Exception as e:  # noqa: BLE001
        row.update(fr_status="exception", fr_msg=str(e)[:100].replace("\n", " "), fr_wall_s=time.time() - t0)
        return row
    row["fr_wall_s"] = time.time() - t0
    row["fr_status"] = int(sol.status)
    row["fr_cycle"] = i_cycle + 1
    Tm = float((sol.y[2] * b.T_inf).max())
    row["fr_Tmax_K"] = Tm
    row["fr_cap_active"] = bool(Tm > tcap)
    names = list(b.species)
    nprod = float(sol.y[3 + names.index(prod)][-1] * b.N0 / NA)
    row["fr_n"] = nprod
    row["fr_ok"] = bool(sol.status == 0 and Tm <= T_FAIL and np.isfinite(nprod))
    row["fr_n_CO"] = float(sol.y[3 + names.index("CO")][-1] * b.N0 / NA)
    row["fr_n_H2"] = float(sol.y[3 + names.index("H2")][-1] * b.N0 / NA)
    row["fr_t_reached"] = float((sol.t[-1] - ts) / per)
    return row


def run_job(job):
    """Full job: einstein part (frozen, rebound), coupled full run, fresh-gas restart. Returns a flat dict (JSON-serialisable)."""
    t0 = time.time()
    row = {k: job[k] for k in ("tag", "group", "label", "eos", "product", "R0_um", "f_kHz", "PA_atm")}
    row["y_CO2"] = job["comp"][3]
    row["T_liquid"] = job.get("T", 300.0)
    row["rtol"] = job.get("rtol", 1e-8)
    row["mech"] = job.get("mech", "gri30")
    try:
        er, r, b = einstein_part(job)
        row.update(er)
    except Exception as e:  # noqa: BLE001
        row["error"] = "einstein: " + str(e)[:100].replace("\n", " ")
        row["wall_s"] = time.time() - t0
        return row
    if job.get("do_full", True):
        cr, _ = coupled_full(job, r)
        row.update(cr)
    if job.get("do_fresh", True) and "i_star_cycle" in row:
        row.update(coupled_fresh(job, r, row["i_star_cycle"]))
        Mw = M_CO2 if job["product"] == "CO" else M_H2
        n = row.get("fr_n")
        row["E_cpl_fresh"] = row["W_J"] / (n * Mw * KWH) if (row.get("fr_ok") and n and n > 0) else float("nan")
        # per-cycle analogue of the headline floors: fresh-gas restart at each of cycles 6, 7, 8 (state of the chemistry-free run),
        # E = (W5+W6+W7) / ((n5+n6+n7) M)
        ns = []
        for k in (5, 6, 7):
            fr = coupled_fresh(job, r, k)
            row.update({f"frc{k}_" + kk[3:]: vv for kk, vv in fr.items()})
            ns.append(fr.get("fr_n") if fr.get("fr_ok") else None)
        if all(v is not None for v in ns) and sum(ns) > 0:
            row["E_cpl_fresh_cyc"] = (row["W5"] + row["W6"] + row["W7"]) / (sum(ns) * Mw * KWH)
        else:
            row["E_cpl_fresh_cyc"] = float("nan")
    row["wall_s"] = time.time() - t0
    return row


def jsonable(row):
    out = {}
    for k, v in row.items():
        if isinstance(v, (np.floating, np.integer)):
            v = v.item()
        if isinstance(v, float) and not np.isfinite(v):
            v = None if np.isnan(v) else ("inf" if v > 0 else "-inf")
        out[k] = v
    return out


def run_jobs(jobs, outfile, workers=6, log=print):
    """Run jobs in at most `workers` processes; append one JSON line per finished job; skip tags already present (restart)."""
    from concurrent.futures import ProcessPoolExecutor, as_completed
    outfile = Path(outfile)
    done = set()
    if outfile.exists():
        for line in open(outfile, encoding="utf-8"):
            try:
                done.add(json.loads(line)["tag"])
            except Exception:  # noqa: BLE001
                pass
    todo = [j for j in jobs if j["tag"] not in done]
    log(f"{outfile.name}: {len(jobs)} jobs, {len(done)} done, {len(todo)} to do, workers={workers}")
    with open(outfile, "a", encoding="utf-8") as fh, ProcessPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(run_job, j): j for j in todo}
        for i, fu in enumerate(as_completed(futs)):
            j = futs[fu]
            try:
                row = fu.result()
            except Exception as e:  # noqa: BLE001
                row = {"tag": j["tag"], "error": "worker: " + str(e)[:100]}
            fh.write(json.dumps(jsonable(row)) + "\n")
            fh.flush()
            log(f"  [{i + 1}/{len(todo)}] {row.get('tag')}  wall {row.get('wall_s', 0):.0f}s  full {row.get('cpl_wall_s', 0):.0f}s  err={row.get('error', '')}")
