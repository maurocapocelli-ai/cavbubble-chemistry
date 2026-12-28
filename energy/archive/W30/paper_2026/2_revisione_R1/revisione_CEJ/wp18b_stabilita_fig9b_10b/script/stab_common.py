"""WP18b: caricamento dei casi (ideale + vdW V/P) per Fig. 9b e Fig. 10b con 14 raggi, e statistiche robuste.
Casi: ideale = pop_map.csv (WP3, 6 raggi) + data/new_*_ideal.csv (8 nuovi raggi, stessa funzione `simulate`; verifica in check_ideal.csv: scarto 0);
      vdW = WP12 (p1_fig10, p1_floor, seed_wp3b, cand_vdw: 6 raggi + R0 interi 2, 7, 9 a f della mappa del pavimento) + data/new_*_vdw.csv (stesso tag).
Definizioni identiche a wp12/analyze_fig10.py: Iac = 10 W/mL (PA/1.2)^2, nb = 3500 mL^-1 (nb,max = Iac/(W f) nel caso 'coerente'), E_fixed = eps_fixed/(n M), E_coh = max(eps_scaled, W)/(n M);
'attivo' = Tmax >= soglia, n(frozen naive) > 0, W > 0; cella valida con >= 3 nuclei attivi."""
import csv
import glob

import numpy as np

from wp18b_common import KWH, M_CO2, OUT, REV, finite_pos

POP = REV.parent.parent / "3_dati_e_script_analisi" / "data" / "pop_map.csv"
W12 = REV / "wp12_mappa_vdw" / "data"
IAC0, NB, PA0 = 10.0, 3500.0, 1.2
OLD_R = (3.0, 4.0, 5.0, 6.0, 8.0, 10.0)
ALL_R = (2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 7.0, 8.0, 9.0, 10.0, 12.0)
R12 = tuple(r for r in ALL_R if 3.0 <= r <= 10.0)            # 12 raggi nell'intervallo 3-10 um del manoscritto
F_ALL = (20.0, 26.5, 30.0, 40.0, 50.0, 60.0, 80.0, 100.0, 150.0, 200.0, 250.0, 300.0)
NAN = float("nan")
GAS_TAG = {"ArCO2_y0.2": "Ar", "N2CO2_y0.2": "N2", "CO2rich": "CO2rich"}
MODELS = ("ideal", "vdW_V", "vdW_P")


def _f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return NAN


def energies(f, PA, W, n):
    eps_fixed = IAC0 / (NB * f * 1e3)
    eps_scaled = IAC0 * (PA / PA0) ** 2 / (NB * f * 1e3)
    conv = 1.0 / (n * M_CO2 * KWH)
    return dict(E_fixed=eps_fixed * conv, E_coh=max(eps_scaled, W) * conv, E_floor=W * conv, capped_scaled=W > eps_scaled)


def load_cases():
    """lista di dict: model, gas, f, PA, R0, Tmax, Mach, W, n, phi, src"""
    out = []
    for r in csv.DictReader(open(POP, encoding="utf-8")):
        gas = {"M_Ar_y0.2": "Ar", "M_N2_y0.2": "N2", "M_CO2rich": "CO2rich"}[r["tag"]]
        out.append(dict(model="ideal", gas=gas, f=float(r["f_kHz"]), PA=float(r["PA_atm"]), R0=float(r["R0_um"]), Tmax=float(r["Tmax_K"]), Mach=float(r["max_Mach"]),
                        W=float(r["W_J"]), n=_f(r["CO_fz"]), phi=NAN, Tc=_f(r["Tc_K"]), src="pop_map"))
    for p in sorted(glob.glob(str(OUT / "new_*_ideal.csv"))):
        for r in csv.DictReader(open(p, encoding="utf-8")):
            if r["err"].startswith("ERR") or not r["W_J"]:
                continue
            out.append(dict(model="ideal", gas=GAS_TAG[r["gas"]], f=float(r["f_kHz"]), PA=float(r["PA_atm"]), R0=float(r["R0_um"]), Tmax=float(r["Tmax_K"]), Mach=float(r["max_Mach"]),
                            W=float(r["W_J"]), n=_f(r["CO_fz_P"]), phi=NAN, Tc=_f(r["Tc_naive_K"]), src=p.split("\\")[-1].split("/")[-1]))
    rows = {}
    files = [W12 / nm for nm in ("seed_wp3b.csv", "p1_floor.csv", "p1_fig10.csv", "cand_vdw.csv")] + [__import__("pathlib").Path(p) for p in sorted(glob.glob(str(OUT / "new_*_vdw.csv")))]
    for p in files:
        for r in csv.DictReader(open(p, encoding="utf-8")):
            if r["eos"] != "vdw" or r.get("err", "").startswith("ERR") or not r["W_J"]:
                continue
            k = (r["gas"], round(float(r["y_CO2"]), 3), float(r["f_kHz"]), float(r["PA_atm"]), float(r["R0_um"]))
            if k in rows:
                for kk, vv in r.items():
                    if vv != "" and vv is not None:
                        rows[k][kk] = vv
            else:
                rows[k] = dict(r)
            rows[k]["_src"] = p.name
    for (g, y, f, pa, R), v in rows.items():
        if g not in GAS_TAG or abs(y - 0.2) > 1e-6 and g != "CO2rich":
            continue
        for d in ("V", "P"):
            out.append(dict(model=f"vdW_{d}", gas=GAS_TAG[g], f=f, PA=pa, R0=R, Tmax=_f(v["Tmax_K"]), Mach=_f(v["max_Mach"]), W=_f(v["W_J"]), n=_f(v.get(f"CO_fz_{d}")),
                            phi=_f(v["packing_max"]), Tc=_f(v.get("Tc_naive_K")), src=v["_src"]))
    return out


def flag_active(cs, thr_ideal=3000.0, thr_vdw=3000.0, crit="Tmax"):
    """crit = 'Tmax' (criterio di WP12: Tmax su tutti gli 8 cicli) oppure 'Tc' (temperatura del collasso che porta la resa naive, primi 5 cicli: criterio coerente con la resa)."""
    for c in cs:
        thr = thr_ideal if c["model"] == "ideal" else thr_vdw
        c["active"] = bool(c[crit] >= thr and finite_pos(c["n"]) and finite_pos(c["W"]))
        if c["active"]:
            c.update(energies(c["f"], c["PA"], c["W"], c["n"]))
    return cs


def select(cs, model, gas, PA, f, radii=ALL_R, active=True):
    return [c for c in cs if c["model"] == model and c["gas"] == gas and abs(c["PA"] - PA) < 1e-9 and abs(c["f"] - f) < 1e-9 and c["R0"] in radii and (c["active"] or not active)]


def stats(vals):
    v = np.asarray(vals, dtype=float)
    if len(v) == 0:
        return dict(n=0)
    q25, med, q75 = np.percentile(v, [25, 50, 75])
    loo = [np.median(np.delete(v, i)) for i in range(len(v))] if len(v) >= 3 else [med]
    return dict(n=len(v), median=float(med), q25=float(q25), q75=float(q75), vmin=float(v.min()), vmax=float(v.max()), loo_lo=float(min(loo)), loo_hi=float(max(loo)),
                iqr_ratio=float(q75 / q25) if q25 > 0 else NAN, spread=float(v.max() / v.min()))
