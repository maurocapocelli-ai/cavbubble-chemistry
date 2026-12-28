"""WP11: una run (dinamica + chimica post-collasso) con eos in {ideal, vdw} e transport_T in {ambient, gas, mean}. Modello = cavbubble_T (copia di wp1_fisica/codice/cavbubble con l'opzione transport_T).
job: dict(kind in ref|hen|mer|floor, eos, tmode, + parametri del caso). Restituisce un dict serializzabile (una riga JSONL). Python: cantera-env."""
import json
import sys
import time
import traceback
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from cavbubble_T import Bubble, mix, post_collapse  # noqa: E402
from cavbubble_T.properties import acoustic_amplitude_from_intensity  # noqa: E402

DATA = HERE.parent / "data"
KWH, M_CO2, M_H2, P_ATM = 3.6e6, 44.0095e-3, 2.016e-3, 101325.0


def dens_list(eos):
    return ("P", "V") if eos != "ideal" else ("P",)


def dyn_summary(res):
    ic = int(np.argmin(res.R))
    iw = list(res.species).index("H2O")
    rho = res.rho_gas()
    return dict(status=res.status, Tmax=float(res.T.max()), Pmax_Pa=float(res.P.max()), Rmin_um=float(res.R.min() * 1e6), Rmax_over_R0=float(res.R.max() / res.R[0]),
                yH2O_Rmin=float(res.N[iw, ic] / res.N[:, ic].sum()), T_at_Rmin=float(res.T[ic]), P_at_Rmin=float(res.P[ic]), rho_Rmin=float(rho[ic]), packing_max=float(res.packing().max()),
                mach_max=float(res.mach().max()), N_H2O_Rmin=float(res.N[iw, ic]), N_tot_Rmin=float(res.N[:, ic].sum()))


def chem(prof, eos, f_Hz, index=None, modes=(("frozen", "fz"), ("replay", "rb"))):
    out = {}
    for d in dens_list(eos):
        for mode, tg in modes:
            try:
                x = post_collapse(prof, mode, f_Hz=f_Hz, density_from=d, index=index)
                out[f"{tg}_{d}"] = dict(CO=x["mol_CO"], H2=x["mol_H2"], OH=x["mol_OH"], Tc=x["T_collapse_K"], Rmin_um=x["R_min_m"] * 1e6)
            except Exception as e:  # noqa: BLE001
                out[f"{tg}_{d}"] = dict(error=str(e).strip()[:80].replace("\n", " "))
    return out


def first_collapse(res):
    """Come wp1_common.first_collapse: primo minimo locale di R dopo il primo massimo con R > 1.001 R0; Tmax e Pmax fino al rimbalzo successivo."""
    t, R, T, P, N = res.t, res.R, res.T, res.P, res.N
    iw = list(res.species).index("H2O")
    im = next(i for i in range(1, len(R) - 1) if R[i] >= R[i - 1] and R[i] > R[i + 1] and R[i] > R[0] * 1.001)
    ic = next(i for i in range(im + 1, len(R) - 1) if R[i] <= R[i - 1] and R[i] < R[i + 1])
    ir = next((i for i in range(ic + 1, len(R) - 1) if R[i] >= R[i - 1] and R[i] > R[i + 1]), len(R) - 1)
    w = slice(0, ir + 1)
    return dict(Rmax_R0=float(R[im] / R[0]), Tmax_K=float(T[w].max()), Pmax_atm=float(P[w].max() / P_ATM), yH2O=float(N[iw, ic] / N[:, ic].sum()), t_min_us=float(t[ic] * 1e6),
                Rmin_um=float(R[ic] * 1e6), T_at_min_K=float(T[ic]), mach_max=float(res.mach()[w].max()))


def run_job(job):
    t0 = time.time()
    out = dict(job=job, ok=True)
    try:
        kind, eos, tm = job["kind"], job["eos"], job["tmode"]
        f, PA, R0, TL = job["f_kHz"], job["PA_atm"], job["R0_um"] * 1e-6, job.get("T_liquid", 300.0)
        comp = job["comp"]
        kw = dict(f_kHz=f, PA_atm=PA, T_liquid=TL, beta=job.get("beta", 1.0), eos=eos, transport_T=tm)
        b = Bubble(comp, R0, **kw)
        res = b.solve(n_cycles=job.get("n_cycles", 5), rtol=1e-8)
        out["dyn"] = dyn_summary(res)
        prof = res.profile()
        if kind in ("ref", "hen"):
            out["chem"] = chem(prof, eos, f * 1e3)
        elif kind == "mer":
            out["first"] = first_collapse(res)
        elif kind == "floor":
            per = 1.0 / (f * 1e3)
            Ws, cyc = [], {}
            for k in (5, 6, 7):
                m = (res.t >= k * per) & (res.t <= (k + 1) * per)
                V = 4 / 3 * np.pi * res.R[m] ** 3
                Pi = b.forcing(res.t[m])
                Ws.append(float(abs(np.sum(0.5 * (Pi[1:] + Pi[:-1]) * np.diff(V)) - P_ATM * (V[-1] - V[0]))))
                idx = np.where(m)[0]
                i = int(idx[np.argmin(res.R[idx])])
                cyc[k] = dict(i=i, Rmin_um=float(res.R[i] * 1e6), Tc=float(res.T[i]), chem=chem(prof, eos, f * 1e3, index=i))
            out["W"] = Ws
            out["cyc"] = {str(k): v for k, v in cyc.items()}
    except Exception as e:  # noqa: BLE001
        out["ok"] = False
        out["error"] = (str(e) + traceback.format_exc()[-300:])[:500]
    out["cpu"] = time.time() - t0
    return out


# ---------------------------------------------------------------- casi
REF = {"Ar_y0.2": mix(0.2, "Ar"), "N2_y0.2": mix(0.2, "N2"), "CO2rich_y0.9": [0.05, 0.05, 0.0, 0.9]}
PA_H = 3.22e5 / P_ATM


def ref_job(name, eos, tm):
    return dict(kind="ref", case=name, eos=eos, tmode=tm, comp=REF[name], R0_um=4.5, f_kHz=26.5, PA_atm=1.2, T_liquid=300.0, n_cycles=5)


def hen_job(y, beta, eos, tm):
    return dict(kind="hen", case=f"y={y:g}|b={beta:g}", y=y, beta=beta, eos=eos, tmode=tm, comp=mix(y, "Ar"), R0_um=5.0, f_kHz=300, PA_atm=PA_H, T_liquid=293.15, n_cycles=5)


def mer_job(eos, tm):
    return dict(kind="mer", case="Merouani_140kHz", eos=eos, tmode=tm, comp=[0.9999, 1e-4, 0.0, 0.0], R0_um=5.0, f_kHz=140, PA_atm=float(acoustic_amplitude_from_intensity(1.0)), T_liquid=293.15,
                n_cycles=5)


def floor_job(eos, tm):
    return dict(kind="floor", case="floor_300kHz_2atm_R6_y0.1", eos=eos, tmode=tm, comp=[1 - 0.1 - 1e-4, 1e-4, 0.0, 0.1], R0_um=6.0, f_kHz=300, PA_atm=2.0, T_liquid=300.0, n_cycles=8)
