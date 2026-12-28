"""WP20: analisi dei gruppi A, B, C, D, S. Scrive data/analysis_out.md (tabelle) e CSV riassuntivi in data/. Uso: python analyze_wp20.py"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
DATA = BASE / "data"
KWH, M_CO2, M_H2 = 3.6e6, 44.0095e-3, 2.016e-3
EOSL = ("ideal", "vdw", "cs", "pr")
EN = {"ideal": "ideale", "vdw": "vdW", "cs": "CS", "pr": "PR"}
NAN = float("nan")
out_lines = []


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    out_lines.append(s)


def load(g):
    p = DATA / f"{g}.jsonl"
    return [json.loads(l) for l in open(p, encoding="utf-8") if l.strip()] if p.exists() else []


def f(x):
    try:
        return float(x)
    except Exception:  # noqa: BLE001
        return NAN


def fmt(x, n=4):
    x = f(x)
    if not np.isfinite(x):
        return "-"
    return f"{x:.{n}g}"


def rel(x, ref):
    x, ref = f(x), f(ref)
    return NAN if not (np.isfinite(x) and np.isfinite(ref) and ref != 0) else x / ref - 1.0


def pct(x):
    return "-" if not np.isfinite(x) else f"{100 * x:+.0f}%"


def write_csv(path, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def flagtxt(r):
    t = [k for k, lab in (("flag_mach", "Mach"), ("flag_rho", "rho"), ("flag_excl", "excl")) if r.get(k)]
    if t:
        return "NON FISICO (" + ", ".join(t) + ")"
    return "oltre validita'" if r.get("beyond") else "ok"


def chem_key(r, mode, st):
    """CO/H2 per modo ('fz','rb') e stato ('V','P'); per ideale V = P."""
    d = "P" if r["eos"] == "ideal" else st
    co = f(r.get(f"CO_{mode}_{d}"))
    if f(r.get("y_CO2")) == 0.0:          # nucleo senza carbonio: il 'CO' di Cantera e' rumore numerico (<= 1e-38 mol)
        co = NAN
    return co, f(r.get(f"H2_{mode}_{d}"))


# ===================================================================================================== A
def analysis_A():
    A = load("A")
    P("## A. Tre bolle di riferimento (26.5 kHz, 1.2 atm, R0 = 4.5 um, 5 cicli)\n")
    cases = list(dict.fromkeys(r["label"] for r in A))
    rows = []
    for c in cases:
        P(f"### {c}\n")
        P("| EOS | Tmax K | Pmax GPa | Rmin um | rho/rho_L (min) | phi vdW max | eta max | phi PR max | Mach max | Rmax/R0 | vapore al min | flag | n_vfloor |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for e in EOSL:
            r = next(x for x in A if x["label"] == c and x["eos"] == e)
            P(f"| {EN[e]} | {r['Tmax_K']:.0f} | {r['Pmax_GPa']:.2f} | {r['Rmin_um']:.3f} | {r['rho_over_rhoL']:.2f} | {r['phi_vdw_max']:.2f} | {r['eta_max']:.2f} | {r['phi_pr_max']:.2f} | "
              f"{r['mach_win']:.2f} | {r['Rmax_over_R0']:.2f} | {r['yH2O_Rmin']:.3f} | {flagtxt(r)} | {r['n_vfloor']} |")
            rows.append({k: r.get(k) for k in ("label", "eos", "Tmax_K", "Pmax_GPa", "Rmin_um", "rho_over_rhoL", "phi_vdw_max", "eta_max", "phi_pr_max", "mach_win", "Rmax_over_R0", "nonphysical", "beyond", "n_vfloor")})
        P("")
        P("Rese (mol per collasso; chimica post-collasso, stati V e P; frozen = T e V del minimo per 100 ns, rebound = espansione successiva):\n")
        P("| EOS | CO frozen V | CO frozen P | CO rebound V | CO rebound P | H2 frozen V | H2 frozen P | H2 rebound V | H2 rebound P |\n|---|---|---|---|---|---|---|---|---|")
        for e in EOSL:
            r = next(x for x in A if x["label"] == c and x["eos"] == e)
            v = [chem_key(r, m, s) for m in ("fz", "rb") for s in ("V", "P")]
            P(f"| {EN[e]} | " + " | ".join(("%.2e" % v[k][0]) if e != "ideal" or k in (1, 3) else "(= P)" for k in range(4)) + " | "
              + " | ".join(("%.2e" % v[k][1]) if e != "ideal" or k in (1, 3) else "(= P)" for k in range(4)) + " |")
        P("")
        ref = {e: next(x for x in A if x["label"] == c and x["eos"] == e) for e in EOSL}
        P("Variazione relativa rispetto a ideale / a vdW (Tmax, Pmax, Rmin, rho; rese con stato V e P ciascuna EOS contro lo STESSO stato di ideale (P) e vdW):\n")
        P("| EOS | Tmax vs id / vs vdW | Pmax | Rmin | rho | CO frozen V (vs id P; vs vdW V) | CO frozen P | CO rebound V | CO rebound P |\n|---|---|---|---|---|---|---|---|---|")
        for e in ("cs", "pr", "vdw"):
            cells = []
            for k in ("Tmax_K", "Pmax_GPa", "Rmin_um", "rho_Rmin"):
                cells.append(f"{pct(rel(ref[e][k], ref['ideal'][k]))} / {pct(rel(ref[e][k], ref['vdw'][k]))}")
            for m, s in (("fz", "V"), ("fz", "P"), ("rb", "V"), ("rb", "P")):
                cells.append(f"{pct(rel(chem_key(ref[e], m, s)[0], chem_key(ref['ideal'], m, 'P')[0]))} / {pct(rel(chem_key(ref[e], m, s)[0], chem_key(ref['vdw'], m, s)[0]))}")
            P(f"| {EN[e]} | " + " | ".join(cells) + " |")
        P("")
    write_csv(DATA / "A_table.csv", rows)
    P("### A.bis. CS e PR cadono tra ideale e vdW? (valore della EOS compreso tra quelli di ideale e vdW, estremi inclusi)\n")
    P("| grandezza | CS tra ideale e vdW | PR tra ideale e vdW | dettaglio (Ar / N2 / CO2-rich) CS ; PR |\n|---|---|---|---|")
    for lab, key in (("Tmax", "Tmax_K"), ("Pmax", "Pmax_GPa"), ("Rmin", "Rmin_um"), ("rho al minimo", "rho_Rmin"), ("phi vdW max", "phi_vdw_max")):
        res_ = {}
        for e in ("cs", "pr"):
            flags = []
            for c in cases:
                v = {x: f(next(r for r in A if r["label"] == c and r["eos"] == x)[key]) for x in ("ideal", "vdw", e)}
                lo, hi = sorted((v["ideal"], v["vdw"]))
                flags.append(lo <= v[e] <= hi)
            res_[e] = flags
        P(f"| {lab} | {sum(res_['cs'])}/3 | {sum(res_['pr'])}/3 | {','.join('si' if x else 'no' for x in res_['cs'])} ; {','.join('si' if x else 'no' for x in res_['pr'])} |")
    P("")


# ===================================================================================================== B
def parab(y, v):
    """massimo di v(y) su griglia uniforme con vertice parabolico (sui 3 punti attorno al massimo)."""
    v = np.array(v, float)
    k = int(np.nanargmax(v))
    if 0 < k < len(v) - 1:
        a, b, c = v[k - 1], v[k], v[k + 1]
        den = a - 2 * b + c
        if den != 0:
            d = 0.5 * (a - c) / den
            return float(y[k] + d * (y[1] - y[0])), float(b - 0.25 * (a - c) * d)
    return float(y[k]), float(v[k])


def half_y(y, h2):
    h2 = np.array(h2, float)
    r = h2 / h2[0]
    for k in range(1, len(y)):
        if r[k] <= 0.5:
            return float(y[k - 1] + (0.5 - r[k - 1]) * (y[k] - y[k - 1]) / (r[k] - r[k - 1]))
    return NAN


def analysis_B():
    B = load("B")
    if not B:
        return
    P("## B. Scansione di Henglein (300 kHz, R0 = 5 um, 3.18 atm, 293.15 K, beta = 1, 5 cicli)\n")
    ys = sorted({r["y_CO2"] for r in B})
    res = []
    for e in EOSL:
        rr = sorted([r for r in B if r["eos"] == e], key=lambda r: r["y_CO2"])
        y = np.array([r["y_CO2"] for r in rr])
        for m, ml in (("fz", "frozen"), ("rb", "rebound")):
            for s in (("P",) if e == "ideal" else ("V", "P")):
                co = np.array([chem_key(r, m, s)[0] for r in rr])
                h2 = np.array([chem_key(r, m, s)[1] for r in rr])
                co_ = np.where(np.isfinite(co) & (y > 0), co, np.nan)
                ym, cm = parab(y, co_)
                res.append(dict(eos=e, mode=ml, state=s, y_CO_max=ym, CO_max=cm, H2_0=h2[0], CO_max_over_H2_0=cm / h2[0], y_H2_half=half_y(y, h2),
                                CO_over_H2_at_max=cm / float(np.interp(ym, y, h2)), grid_argmax=float(y[int(np.nanargmax(co_))])))
    write_csv(DATA / "B_summary.csv", res)
    P("| EOS | trattamento | stato | y del massimo di CO (vertice parabolico; massimo di griglia) | CO max (mol) | CO max / H2(y=0) | y a cui H2 e' dimezzato | CO/H2 al massimo | H2(y=0) mol |\n|---|---|---|---|---|---|---|---|---|")
    for r in res:
        P(f"| {EN[r['eos']]} | {r['mode']} | {r['state']} | {r['y_CO_max']:.3f}; {r['grid_argmax']:.3f} | {r['CO_max']:.2e} | {r['CO_max_over_H2_0']:.2f} | {r['y_H2_half']:.3f} | {r['CO_over_H2_at_max']:.2f} | {r['H2_0']:.2e} |")
    P("")
    P("Variazione rispetto all'ideale (stesso trattamento; per le EOS non ideali stato V e (P)):\n")
    P("| EOS | trattamento | d y(CO max) | d [CO max/H2(0)] | d y(H2/2) | d H2(y=0) |\n|---|---|---|---|---|---|")
    for e in ("vdw", "cs", "pr"):
        for ml in ("frozen", "rebound"):
            i0 = next(r for r in res if r["eos"] == "ideal" and r["mode"] == ml)
            cells = []
            for key in ("y_CO_max", "CO_max_over_H2_0", "y_H2_half", "H2_0"):
                v = next(r for r in res if r["eos"] == e and r["mode"] == ml and r["state"] == "V")[key]
                p = next(r for r in res if r["eos"] == e and r["mode"] == ml and r["state"] == "P")[key]
                cells.append(f"{pct(rel(v, i0[key]))} ({pct(rel(p, i0[key]))})")
            P(f"| {EN[e]} | {ml} | " + " | ".join(cells) + " |")
    P("")
    P("Tmax lungo la scansione e flag (numero di y su 33):\n")
    P("| EOS | Tmax y=0 | Tmax y=0.2 | Tmax y=0.5 | Tmax y=0.8 | collassi non fisici | oltre la validita' propria | phi vdW max | eta max | phi PR max | n_vfloor tot |\n|---|---|---|---|---|---|---|---|---|---|---|")
    for e in EOSL:
        rr = sorted([r for r in B if r["eos"] == e], key=lambda r: r["y_CO2"])
        g = lambda yv: next(r for r in rr if abs(r["y_CO2"] - yv) < 1e-9)["Tmax_K"]
        P(f"| {EN[e]} | {g(0.0):.0f} | {g(0.2):.0f} | {g(0.5):.0f} | {g(0.8):.0f} | {sum(bool(r['nonphysical']) for r in rr)}/{len(rr)} | {sum(bool(r['beyond']) for r in rr)}/{len(rr)} | "
          f"{max(r['phi_vdw_max'] for r in rr):.2f} | {max(r['eta_max'] for r in rr):.2f} | {max(r['phi_pr_max'] for r in rr):.2f} | {sum(r['n_vfloor'] for r in rr)} |")
    P("")
    # tabella per y scelti
    P("CO frozen (stato V; ideale: P) e rapporto CO/H2 per alcuni y:\n")
    sel = (0.0, 0.1, 0.2, 0.3, 0.5, 0.8)
    P("| y | " + " | ".join(f"{EN[e]} CO fz / CO rb / CO/H2 fz" for e in EOSL) + " |\n|" + "---|" * 5)
    for yv in sel:
        cells = []
        for e in EOSL:
            r = next(x for x in B if x["eos"] == e and abs(x["y_CO2"] - yv) < 1e-9)
            cf_, hf = chem_key(r, "fz", "V")
            cr_, hr = chem_key(r, "rb", "V")
            cells.append(f"{cf_:.2e} / {cr_:.2e} / {cf_ / hf if hf > 0 else NAN:.2f}")
        P(f"| {yv:g} | " + " | ".join(cells) + " |")
    P("")


# ===================================================================================================== C
def E_cyc(r, mode, d):
    Ws = [f(r.get(f"W{k}")) for k in (5, 6, 7)]
    ns = [f(r.get(f"CO_{mode}_{d}_c{k}")) for k in (5, 6, 7)]
    Tc = [f(r.get(f"Tc_{d}_c{k}")) for k in (5, 6, 7)]
    if not all(np.isfinite(Ws + ns)):
        return NAN
    n = sum(max(x, 0.0) for x in ns)
    Tm = max([t for t in Tc if np.isfinite(t)] or [0.0])
    if n <= 0 or Tm <= 400:
        return NAN
    return sum(Ws) / (n * M_CO2 * KWH)


def E_coh(r, d):
    W, n, Tm = f(r.get("W_J")), f(r.get(f"CO_nv_{d}")), f(r.get("Tmax_K"))
    if not (np.isfinite(W) and np.isfinite(n) and n > 0 and W > 0 and Tm >= 3000):
        return NAN
    eps = 10.0 * (r["PA_atm"] / 1.2) ** 2 / (3500.0 * r["f_kHz"] * 1e3)
    return max(eps, W) / (n * M_CO2 * KWH)


def analysis_C():
    C = load("C")
    if not C:
        return
    conds = list(dict.fromkeys((r["f_kHz"], r["PA_atm"], r["R0_um"]) for r in C))
    P(f"## C. Pavimento di costo W/(nM) (kWh per kg di CO2 convertita in CO), {len(conds)} condizioni, Ar-CO2 y = 0.2, 8 cicli, W e rese per ciclo (cicli 5-7)\n")
    recs = []
    for cnd in conds:
        rs = {e: next((r for r in C if (r["f_kHz"], r["PA_atm"], r["R0_um"]) == cnd and r["eos"] == e), None) for e in EOSL}
        rec = dict(f_kHz=cnd[0], PA_atm=cnd[1], R0_um=cnd[2], group=rs["ideal"]["label"] if rs["ideal"] else "")
        for e in EOSL:
            r = rs[e]
            if r is None:
                continue
            for m, ml in (("fz", "fz"), ("rb", "rb")):
                for s in (("P",) if e == "ideal" else ("V", "P")):
                    rec[f"E_{ml}_{s}_{e}"] = E_cyc(r, m, s)
            for s in (("P",) if e == "ideal" else ("V", "P")):
                rec[f"Ecoh_{s}_{e}"] = E_coh(r, s)
            for k in ("Tmax_K", "Pmax_GPa", "Rmin_um", "mach_win", "phi_vdw_max", "eta_max", "phi_pr_max", "W_ratio", "nonphysical", "beyond", "err"):
                rec[f"{k}_{e}"] = r.get(k)
        recs.append(rec)
    write_csv(DATA / "C_conditions.csv", recs)
    P("### C.1 Minimo del pavimento per EOS (frozen e rebound; stati V e P)\n")
    P("| trattamento | stato | EOS | minimo kWh/kg | posizione (f kHz, PA atm, R0 um) | vs ideale | vs vdW | n condizioni valide |\n|---|---|---|---|---|---|---|---|")
    mins = []
    for m in ("fz", "rb"):
        for s in ("V", "P"):
            base = {}
            for e in EOSL:
                key = f"E_{m}_{'P' if e == 'ideal' else s}_{e}"
                vals = [(r[key], r) for r in recs if np.isfinite(f(r.get(key)))]
                if not vals:
                    base[e] = None
                    continue
                v, r = min(vals, key=lambda t: t[0])
                base[e] = (v, r, len(vals))
            for e in EOSL:
                if base[e] is None:
                    P(f"| {m} | {s} | {EN[e]} | - | - | - | - | 0 |")
                    continue
                v, r, n = base[e]
                rid = rel(v, base["ideal"][0]) if base["ideal"] else NAN
                rvd = rel(v, base["vdw"][0]) if base["vdw"] else NAN
                P(f"| {'frozen' if m == 'fz' else 'rebound'} | {s if e != 'ideal' else 'P (=V)'} | {EN[e]} | {v:.1f} | ({r['f_kHz']:g}, {r['PA_atm']:g}, {r['R0_um']:g}) | {pct(rid)} | {pct(rvd)} | {n} |")
                mins.append(dict(mode=m, state=s, eos=e, E_min=v, f_kHz=r["f_kHz"], PA_atm=r["PA_atm"], R0_um=r["R0_um"], vs_ideal=rid, vs_vdw=rvd, n_valid=n))
    write_csv(DATA / "C_minima.csv", mins)
    P("")
    P("### C.2 Rapporto punto per punto (condizioni con pavimento valido in entrambe), mediana e intervallo [min, max]\n")
    P("| trattamento | stato | EOS / riferimento | n | mediana | 10%-90% | min - max |\n|---|---|---|---|---|---|---|")
    for m in ("fz", "rb"):
        for s in ("V", "P"):
            for e in ("vdw", "cs", "pr"):
                for refe in ("ideal", "vdw"):
                    if e == refe:
                        continue
                    k1 = f"E_{m}_{s}_{e}"
                    k2 = f"E_{m}_{'P' if refe == 'ideal' else s}_{refe}"
                    q = np.array([f(r.get(k1)) / f(r.get(k2)) for r in recs if np.isfinite(f(r.get(k1))) and np.isfinite(f(r.get(k2)))])
                    if len(q) < 2:
                        continue
                    P(f"| {m} | {s} | {EN[e]} / {EN[refe]} | {len(q)} | {np.median(q):.2f} | {np.percentile(q, 10):.2f}-{np.percentile(q, 90):.2f} | {q.min():.2f} - {q.max():.2f} |")
    P("")
    P("### C.3 Le condizioni, frozen per ciclo (stato V; ideale P), kWh/kg\n")
    P("| f | PA | R0 | gruppo | ideale | vdW | CS | PR | phi vdW (id / vdW / CS / PR run) | Mach (id / vdW / CS / PR) | W max/min (vdW) |\n|---|---|---|---|---|---|---|---|---|---|---|")
    for r in recs:
        P(f"| {r['f_kHz']:g} | {r['PA_atm']:g} | {r['R0_um']:g} | {r['group']} | {fmt(r.get('E_fz_P_ideal'), 3)} | {fmt(r.get('E_fz_V_vdw'), 3)} | {fmt(r.get('E_fz_V_cs'), 3)} | {fmt(r.get('E_fz_V_pr'), 3)} | "
          + " / ".join(fmt(r.get(f'phi_vdw_max_{e}'), 2) for e in EOSL) + " | " + " / ".join(fmt(r.get(f'mach_win_{e}'), 2) for e in EOSL) + f" | {fmt(r.get('W_ratio_vdw'), 2)} |")
    P("")
    P("### C.4 Rebound per ciclo (stato V; ideale P), kWh/kg\n")
    P("| f | PA | R0 | ideale | vdW | CS | PR |\n|---|---|---|---|---|---|---|")
    for r in recs:
        P(f"| {r['f_kHz']:g} | {r['PA_atm']:g} | {r['R0_um']:g} | {fmt(r.get('E_rb_P_ideal'), 3)} | {fmt(r.get('E_rb_V_vdw'), 3)} | {fmt(r.get('E_rb_V_cs'), 3)} | {fmt(r.get('E_rb_V_pr'), 3)} |")
    P("")
    P("### C.5 Celle di Fig. 10 (Iac ~ PA^2, E_coh = max(eps_scaled, W)/(nM), resa naive frozen; mediana su R0 3-10 um dei nuclei attivi con Tmax >= 3000 K, >= 3 nuclei)\n")
    P("| cella | EOS | stato | nuclei attivi | mediana kWh/kg | min kWh/kg (R0 del min) | riferimento wp12 |\n|---|---|---|---|---|---|---|")
    wp12 = {("ideal", 200): "78.1", ("ideal", 250): "76.3", ("vdw_V", 200): "69.3", ("vdw_V", 250): "71.5", ("vdw_P", 200): "80.3", ("vdw_P", 250): "83.1"}
    cells = {}
    for fk in (200.0, 250.0):
        for e in EOSL:
            for s in (("P",) if e == "ideal" else ("V", "P")):
                rs = [r for r in C if r["eos"] == e and r["f_kHz"] == fk and r["PA_atm"] == 2.0 and r["R0_um"] in (3.0, 4.0, 5.0, 6.0, 8.0, 10.0)]
                vals = [(E_coh(r, s), r["R0_um"]) for r in rs]
                act = [v for v in vals if np.isfinite(v[0])]
                med = float(np.median([a[0] for a in act])) if len(act) >= 3 else NAN
                mn = min(act) if act else (NAN, NAN)
                cells[(fk, e, s)] = med
                refv = wp12.get(("ideal" if e == "ideal" else f"{e}_{s}", int(fk)), "-") if e in ("ideal", "vdw") else "-"
                P(f"| {fk:g} kHz, 2 atm | {EN[e]} | {s if e != 'ideal' else 'P (=V)'} | {len(act)}/{len(rs)} | {fmt(med, 3)} | {fmt(mn[0], 3)} ({fmt(mn[1], 2)}) | {refv} |")
    P("")
    write_csv(DATA / "C_fig10_cells.csv", [dict(f_kHz=k[0], eos=k[1], state=k[2], median_Ecoh=v) for k, v in cells.items()])
    # flag
    P("### C.6 Flag nelle 24 condizioni (per EOS, run propria)\n")
    P("| EOS | Mach > 1 | rho > rho_L (flag) | non fisico | phi vdW > 0.5 | eta > 0.494 | phi PR > 0.7 | beyond (limite proprio) |\n|---|---|---|---|---|---|---|---|")
    for e in EOSL:
        rr = [r for r in C if r["eos"] == e and np.isfinite(f(r.get("phi_vdw_max")))]
        P(f"| {EN[e]} | {sum(bool(r['flag_mach']) for r in rr)}/{len(rr)} | {sum(bool(r['flag_rho']) for r in rr)}/{len(rr)} | {sum(bool(r['nonphysical']) for r in rr)}/{len(rr)} | "
          f"{sum(r['phi_vdw_max'] > 0.5 for r in rr)}/{len(rr)} | {sum(r['eta_max'] > 0.494 for r in rr)}/{len(rr)} | {sum(r['phi_pr_max'] > 0.7 for r in rr)}/{len(rr)} | {sum(bool(r['beyond']) for r in rr)}/{len(rr)} |")
    P("")


# ===================================================================================================== D
def analysis_D():
    D = load("D")
    if not D:
        return
    P("## D. Alta compressione e casi di Authier\n")
    labels = list(dict.fromkeys(r["label"] for r in D))
    rows = []
    for c in labels:
        P(f"### {c}\n")
        P("| EOS | Tmax K | Pmax GPa | Rmin um | Rmax/R0 | rho/rho_L | phi vdW max | eta max | phi PR max | Mach | flag | CO fz V / P | CO rb V / P | H2 fz V / P |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for e in EOSL:
            r = next((x for x in D if x["label"] == c and x["eos"] == e), None)
            if r is None or "Tmax_K" not in r:
                P(f"| {EN[e]} | non converge: {r['err'] if r else '-'} |")
                continue
            P(f"| {EN[e]} | {r['Tmax_K']:.0f} | {r['Pmax_GPa']:.2f} | {r['Rmin_um']:.3f} | {r['Rmax_over_R0']:.1f} | {r['rho_over_rhoL']:.2f} | {r['phi_vdw_max']:.2f} | {r['eta_max']:.2f} | {r['phi_pr_max']:.2f} | "
              f"{r['mach_win']:.2f} | {flagtxt(r)} | {fmt(chem_key(r, 'fz', 'V')[0], 3)} / {fmt(chem_key(r, 'fz', 'P')[0], 3)} | {fmt(chem_key(r, 'rb', 'V')[0], 3)} / {fmt(chem_key(r, 'rb', 'P')[0], 3)} | "
              f"{fmt(chem_key(r, 'fz', 'V')[1], 3)} / {fmt(chem_key(r, 'fz', 'P')[1], 3)} |")
            rows.append({k: r.get(k) for k in ("label", "eos", "Tmax_K", "Pmax_GPa", "Rmin_um", "Rmax_over_R0", "rho_over_rhoL", "phi_vdw_max", "eta_max", "phi_pr_max", "mach_win", "nonphysical", "beyond", "n_vfloor", "err")})
        P("")
    write_csv(DATA / "D_table.csv", rows)
    P("Differenza di Tmax e Pmax rispetto all'ideale e a vdW (Tmax, Pmax, Rmin):\n")
    P("| caso | CS vs id | CS vs vdW | PR vs id | PR vs vdW | vdW vs id |\n|---|---|---|---|---|---|")
    for c in labels:
        g = lambda e: next((x for x in D if x["label"] == c and x["eos"] == e and "Tmax_K" in x), None)
        if not all(g(e) for e in EOSL):
            continue
        cell = lambda a, b: "/".join(pct(rel(g(a)[k], g(b)[k])) for k in ("Tmax_K", "Pmax_GPa", "Rmin_um"))
        P(f"| {c} | {cell('cs', 'ideal')} | {cell('cs', 'vdw')} | {cell('pr', 'ideal')} | {cell('pr', 'vdw')} | {cell('vdw', 'ideal')} |")
    P("")


# ===================================================================================================== S
def analysis_S():
    S = load("S")
    if not S:
        return
    P("## S. Sensibilita' della PR all'estensione di alpha e all'attrazione (26.5 kHz, 1.2 atm, R0 4.5 um)\n")
    for c in list(dict.fromkeys(r["label"] for r in S)):
        P(f"### {c}\n")
        P("| variante | Tmax K | Pmax GPa | Rmin um | rho/rho_L | phi vdW max | Mach | CO fz V | CO rb V | err |\n|---|---|---|---|---|---|---|---|---|---|")
        base = next((x for x in S if x["label"] == c and x["variant"].startswith("PR normale")), None)
        for r in [x for x in S if x["label"] == c]:
            if "Tmax_K" not in r:
                P(f"| {r['variant']} | non converge | | | | | | | | {r['err']} |")
                continue
            d = f" ({pct(rel(r['Tmax_K'], base['Tmax_K']))})" if base and r is not base and "Tmax_K" in base else ""
            P(f"| {r['variant']} | {r['Tmax_K']:.0f}{d} | {r['Pmax_GPa']:.3f} | {r['Rmin_um']:.4f} | {r['rho_over_rhoL']:.3f} | {r['phi_vdw_max']:.2f} | {r['mach_win']:.2f} | "
              f"{fmt(chem_key(r, 'fz', 'V')[0], 3)} | {fmt(chem_key(r, 'rb', 'V')[0], 3)} | {r['err'][:30]} |")
        P("")


# ===================================================================================================== conteggi
def counts():
    P("## Conteggi: casi oltre il limite di validita' di ciascuna EOS (tutte le run dei gruppi A, B, C, D; stesso insieme di condizioni per ogni EOS)\n")
    allr = []
    for g in ("A", "B", "C", "D"):
        for r in load(g):
            if "phi_vdw_max" in r:
                allr.append(dict(r, grp=g))
    P("| EOS | run | phi vdW > 0.5 | phi vdW >= 1 | eta > 0.494 | phi PR > 0.7 | phi PR >= 1 | Mach > 1 | rho > rho_L | non fisico (criterio proprio) | oltre la validita' propria |\n|---|---|---|---|---|---|---|---|---|---|---|")
    rows = []
    for e in EOSL:
        rr = [r for r in allr if r["eos"] == e]
        n = len(rr)
        c = dict(eos=e, n=n, phi_vdw_gt05=sum(r["phi_vdw_max"] > 0.5 for r in rr), phi_vdw_ge1=sum(r["phi_vdw_max"] >= 1 for r in rr), eta_gt0494=sum(r["eta_max"] > 0.494 for r in rr),
                 phi_pr_gt07=sum(r["phi_pr_max"] > 0.7 for r in rr), phi_pr_ge1=sum(r["phi_pr_max"] >= 1 for r in rr), mach_gt1=sum(bool(r["flag_mach"]) for r in rr),
                 rho_gt_rhoL=sum(bool(r["flag_rho"]) for r in rr), nonphys=sum(bool(r["nonphysical"]) for r in rr), beyond=sum(bool(r["beyond"]) for r in rr))
        rows.append(c)
        P(f"| {EN[e]} | {n} | {c['phi_vdw_gt05']} | {c['phi_vdw_ge1']} | {c['eta_gt0494']} | {c['phi_pr_gt07']} | {c['phi_pr_ge1']} | {c['mach_gt1']} | {c['rho_gt_rhoL']} | {c['nonphys']} | {c['beyond']} |")
    P("")
    write_csv(DATA / "counts_validity.csv", rows)


if __name__ == "__main__":
    for fn in (analysis_A, analysis_B, analysis_C, analysis_D, analysis_S, counts):
        fn()
    (DATA / "analysis_out.md").write_text("\n".join(out_lines), encoding="utf-8")
