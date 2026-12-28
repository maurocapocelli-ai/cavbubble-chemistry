"""WP10: copia di wp1_common.py con liq=km|gilmore|gilmore_full (pacchetto script/codice). Originale: Funzioni comuni WP1 (revisione CEJ): una run di dinamica con eos/mech scelti, diagnostici di collasso (Mach, densita', flag), chimica post-collasso.
Usa SOLO la copia modificata del pacchetto in wp1_fisica/codice/cavbubble."""
import sys
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "codice"))
from cavbubble import Bubble, mix, post_collapse  # noqa: E402
from cavbubble.chemistry import select_collapse  # noqa: E402
from cavbubble.properties import C_L, NA, RHO_L, acoustic_amplitude_from_intensity  # noqa: E402

OUT = HERE.parent / "data"
OUT.mkdir(exist_ok=True)
EOS_LIST = ("ideal", "hardcore", "vdw")
MECH_LIST = ("gri30", "gri30_highT")
T_HOT = 1000.0                 # un collasso e' 'caldo' se la temperatura massima nella finestra supera 1000 K
RHO_FLAG = RHO_L               # soglia densita' del gas = densita' del liquido (1000 kg/m3)


def collapses(res, R0, period):
    """Elenco dei collassi (tutti i minimi locali di R con prominenza >= 0.25 R0; 'main' = piu' profondo entro mezzo periodo acustico). Per ciascuno, nella finestra in cui R <= 4 R_min: T massima, P massima, Mach massimo,
    densita' massima, n*b massimo; al minimo: densita', frazione di vapore. Restituisce una lista di dict."""
    R, T, P, Rd = res.R, res.T, res.P, res.Rdot
    rho, pk, mach = res.rho_gas(), res.packing(), res.mach()
    iw = list(res.species).index("H2O")
    mins, _ = find_peaks(-R, prominence=0.25 * R0)          # tutti i minimi di R con prominenza >= 0.25 R0 (collassi e rimbalzi vigorosi)
    main = set()                                             # 'principali': il minimo piu' profondo entro +-mezzo periodo acustico
    for i in mins:
        near = [j for j in mins if abs(res.t[j] - res.t[i]) <= 0.5 * period]
        if i == min(near, key=lambda j: R[j]):
            main.add(int(i))
    out = []
    for i in mins:
        lo = i
        while lo > 0 and R[lo - 1] <= 4 * R[i]:
            lo -= 1
        hi = i
        while hi < len(R) - 1 and R[hi + 1] <= 4 * R[i]:
            hi += 1
        w = slice(lo, hi + 1)
        c = dict(t_s=float(res.t[i]), Rmin_um=float(R[i] * 1e6), T_at_min_K=float(T[i]), Tmax_K=float(T[w].max()), Pmax_Pa=float(P[w].max()),
                 mach_max=float(mach[w].max()), rho_min_kgm3=float(rho[i]), rho_max_kgm3=float(rho[w].max()), packing_max=float(pk[w].max()),
                 yH2O_min=float(res.N[iw, i] / res.N[:, i].sum()), idx=int(i))
        c["main"] = int(i) in main
        c["hot"] = bool(c["Tmax_K"] >= T_HOT)
        c["flag_mach"] = bool(c["mach_max"] > 1.0)
        c["flag_rho"] = bool(c["rho_max_kgm3"] > RHO_FLAG)
        c["flag_excl"] = bool(c["packing_max"] >= 1.0)          # volume escluso >= volume della bolla (densita' oltre 1/b)
        c["flag_nonphys"] = bool(c["flag_mach"] or c["flag_rho"] or c["flag_excl"])
        c["flag_dense"] = bool(c["packing_max"] > 0.5)           # avvertimento: regime in cui anche vdW e' poco affidabile
        out.append(c)
    return out


def run_dynamics(spec, eos="ideal", mode="einstein", mech="gri30", tcap=5000.0, b_scale=1.0, n_cycles=None, liq="km", tait=None):
    """spec: dict(comp, R0 (m), f_kHz, PA_atm, T_liquid, Pv, beta, n_cycles). Restituisce (Result, dict di sintesi, lista collassi)."""
    kw = {k: spec[k] for k in ("T_liquid", "Pv", "beta") if k in spec}
    ep = None
    b = Bubble(spec["comp"], spec["R0"], f_kHz=spec["f_kHz"], PA_atm=spec["PA_atm"], eos=eos, mode=mode, mech=mech, tcap=tcap, liq=liq, **({"tait": tait} if tait else {}), **kw)
    if b_scale != 1.0 and eos != "ideal":
        from cavbubble.eos import EOS
        b.eos = EOS(eos, b.eos.a_diag, b.eos.b_diag * b_scale)
        # ricalcola N0 con le nuove costanti (stessa pressione iniziale)
        P0 = 101325.0 + 2 * 0.072 / b.R0
        x = b.y0[3:] / b.y0[3:].sum()
        b.N0 = b.eos.N_from_pressure(P0, 4 / 3 * np.pi * b.R0 ** 3, b.T_inf, x, 1.38e-23)
    res = b.solve(n_cycles=n_cycles or spec.get("n_cycles", 5))
    R0 = res.R[0]
    iw = list(res.species).index("H2O")
    cl = collapses(res, R0, 1.0 / (spec['f_kHz'] * 1e3))
    ic = int(np.argmin(res.R))
    rho = res.rho_gas()
    summ = dict(liq=liq, eos=eos, mode=mode, mech=mech, tcap=tcap, b_scale=b_scale, status=res.status, n_vfloor=res.n_vfloor,
                Rmax_over_R0=float(res.R.max() / R0), Rmin_um=float(res.R.min() * 1e6), Tmax_K=float(res.T.max()), Pmax_GPa=float(res.P.max() / 1e9),
                mach_max=float(res.mach().max()), mach_wall_max=float(res.mach_wall().max()), tmin_phase=float((res.t[ic] % (1.0 / (spec['f_kHz'] * 1e3))) * spec['f_kHz'] * 1e3), tmin_cycle=int(res.t[ic] * spec['f_kHz'] * 1e3), rho_Rmin_kgm3=float(rho[ic]), rho_Rmin_over_rhoL=float(rho[ic] / RHO_L), rho_max_kgm3=float(rho.max()),
                packing_max=float(res.packing().max()), yH2O_Rmin=float(res.N[iw, ic] / res.N[:, ic].sum()), T_at_Rmin_K=float(res.T[ic]), P_at_Rmin_GPa=float(res.P[ic] / 1e9),
                n_collapses=len(cl), n_hot=sum(c["hot"] for c in cl))
    hot = [c for c in cl if c["hot"]]
    summ["n_hot_main"] = sum(c["main"] for c in hot)
    summ["n_hot_main_flag_nonphys"] = sum(c["main"] and c["flag_nonphys"] for c in hot)
    summ["n_hot_flag_nonphys"] = sum(c["flag_nonphys"] for c in hot)
    summ["n_hot_flag_mach"] = sum(c["flag_mach"] for c in hot)
    summ["n_hot_flag_rho"] = sum(c["flag_rho"] for c in hot)
    summ["n_hot_flag_excl"] = sum(c["flag_excl"] for c in hot)
    sel = [c for c in cl if c["idx"] == ic]
    summ["sel_flag_nonphys"] = bool(sel[0]["flag_nonphys"]) if sel else None
    summ["sel_flag_mach"] = bool(sel[0]["flag_mach"]) if sel else None
    summ["sel_flag_rho"] = bool(sel[0]["flag_rho"]) if sel else None
    summ["sel_flag_excl"] = bool(sel[0]["flag_excl"]) if sel else None
    summ["sel_flag_dense"] = bool(sel[0]["flag_dense"]) if sel else None
    summ["sel_mach_window"] = float(sel[0]["mach_max"]) if sel else None
    summ["sel_packing_window"] = float(sel[0]["packing_max"]) if sel else None
    summ["sel_rho_window_max"] = float(sel[0]["rho_max_kgm3"]) if sel else None
    return res, summ, cl


def first_collapse(res):
    """Primo collasso (come in merouani_first_collapse.py): primo minimo locale di R dopo il primo massimo locale con R > 1.001 R0; Tmax e Pmax fino al rimbalzo successivo."""
    t, R, T, P, N = res.t, res.R, res.T, res.P, res.N
    iw = list(res.species).index("H2O")
    im = next(i for i in range(1, len(R) - 1) if R[i] >= R[i - 1] and R[i] > R[i + 1] and R[i] > R[0] * 1.001)
    ic = next(i for i in range(im + 1, len(R) - 1) if R[i] <= R[i - 1] and R[i] < R[i + 1])
    ir = next((i for i in range(ic + 1, len(R) - 1) if R[i] >= R[i - 1] and R[i] > R[i + 1]), len(R) - 1)
    w = slice(0, ir + 1)
    rho = res.rho_gas()
    return dict(Rmax_R0=float(R[im] / R[0]), Tmax_K=float(T[w].max()), Pmax_atm=float(P[w].max() / 101325.0), yH2O=float(N[iw, ic] / N[:, ic].sum()),
                t_min_us=float(t[ic] * 1e6), Rmin_um=float(R[ic] * 1e6), rho_min_kgm3=float(rho[ic]), mach_max=float(res.mach()[w].max()), mach_wall_max=float(res.mach_wall()[w].max()), packing_max=float(res.packing()[w].max()))


def chem_rows(res, f_Hz, eos, mechs=MECH_LIST, modes=("frozen", "replay")):
    """Resa post-collasso per ogni combinazione mech x density_from x modo. density_from 'V' solo con eos non ideale (con ideale coincide con 'P')."""
    rows = []
    prof = res.profile()
    for mech in mechs:
        for dens in ("P", "V") if eos != "ideal" else ("P",):
            for mode in modes:
                row = dict(mech=mech, density_from=dens, treat=mode)
                try:
                    x = post_collapse(prof, mode, f_Hz=f_Hz, mech=mech, density_from=dens)
                    row.update(CO=x["mol_CO"], H2=x["mol_H2"], OH=x["mol_OH"], CO2_consumed=x["mol_CO2_consumed"], T_collapse_K=x["T_collapse_K"],
                               P_initial_Pa=x["P_initial_Pa"], P_profile_Pa=x["P_profile_Pa"], Nmol_initial=x["Nmol_initial"], extrap=x["thermo_temperature_extrapolated"])
                except Exception as e:  # noqa: BLE001
                    row["error"] = str(e)[:80]
                rows.append(row)
    return rows


# casi di riferimento (Tab. 3 del manoscritto): 26.5 kHz, 1.2 atm, R0 4.5 um, liquido a 300 K (tensione di vapore del modello originale)
REF_CASES = {"Ar_y0.2": mix(0.2, "Ar"), "N2_y0.2": mix(0.2, "N2"), "CO2rich_y0.9": [0.05, 0.05, 0.0, 0.9]}


def ref_spec(name):
    return dict(comp=REF_CASES[name], R0=4.5e-6, f_kHz=26.5, PA_atm=1.2, T_liquid=300.0, n_cycles=5)


HENGLEIN_Y = (0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5)


def henglein_spec(y):
    return dict(comp=mix(y, "Ar"), R0=5e-6, f_kHz=300, PA_atm=3.22e5 / 101325.0, T_liquid=293.15, n_cycles=5)


# Authier et al.: vedi paper_2026/MODELLO_CAVITAZIONE/campaigns/definitions.py (A1a,A1b: 20 kHz, 1.03 atm, R0 29.7 um; A2a,A2b: 300 kHz, 3.198 atm, R0 5 um); Tl = 300 K
AUTHIER = {"1a": ([0.9779, 1e-4, 0.022, 0.0], 20, 1.03, 29.7e-6, 7), "1b": ([0.9579, 1e-4, 0.022, 0.020], 20, 1.03, 29.7e-6, 7),
           "2a": ([0.9819, 1e-4, 0.018, 0.0], 300, 3.198, 5.0e-6, 6), "2b": ([0.9619, 1e-4, 0.018, 0.020], 300, 3.198, 5.0e-6, 6)}


def authier_spec(k):
    c, f, pa, R0, nc = AUTHIER[k]
    return dict(comp=c, R0=R0, f_kHz=f, PA_atm=pa, T_liquid=300.0, n_cycles=nc)


# Merouani et al. (2015) 1 W/cm2, Ar, 20 C (campagna V6: 140 kHz R0 5 um; altre frequenze come extra)
MEROUANI = {20: 7.5, 140: 5.0, 355: 3.2}


def merouani_spec(f):
    return dict(comp=[0.9999, 1e-4, 0.0, 0.0], R0=MEROUANI[f] * 1e-6, f_kHz=f, PA_atm=float(acoustic_amplitude_from_intensity(1.0)), T_liquid=293.15, n_cycles=5)
