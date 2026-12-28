"""WP22 compito 1: analisi di Henglein. Per ogni modello (beta, hks alpha, hksd alpha) e gas (ideale, vdW): stato al collasso a y = 0.2, rapporto CO_max/H2(0) (frozen, rebound), posizione del massimo
del CO, y di dimezzamento di H2; mappa alpha <-> beta (stesso T al collasso, stessa frazione di vapore, stessa finestra del rapporto 1.72 +-15%).
Uso: python analyze_hen.py  -> data/hen_summary.csv, data/hen_map.csv, data/analysis_hen.md"""
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0, str(HERE))
from wp22_lib import load  # noqa: E402

S = 26.0
RATIO, TOL = 1.72, 0.15
LO, HI = RATIO * (1 - TOL), RATIO * (1 + TOL)


def x_of_y(y):
    return y / (S * (1 - y) + y)


def g(r, k):
    v = r.get(k)
    return float(v) if isinstance(v, (int, float)) and v is not None else float("nan")


def spec_key(job):
    v = job.get("vap", "beta")
    p = job.get("beta") if v == "beta" else job.get("alpha")
    o = json.dumps(job.get("opts") or {}, sort_keys=True)
    return (v, float(p), o)


def peak_refine(ys, f):
    f = np.asarray(f, float)
    ok = np.isfinite(f)
    if not ok.any():
        return float("nan"), float("nan")
    i = int(np.nanargmax(np.where(ok, f, -np.inf)))
    if 0 < i < len(ys) - 1 and ok[i - 1] and ok[i + 1]:
        h = ys[1] - ys[0]
        den = f[i - 1] - 2 * f[i] + f[i + 1]
        if den < 0:
            d = 0.5 * h * (f[i - 1] - f[i + 1]) / den
            return float(ys[i] + d), float(f[i] - 0.25 * (f[i - 1] - f[i + 1]) * d / h)
    return float(ys[i]), float(f[i])


def half_point(ys, h):
    h = np.asarray(h, float)
    if not np.isfinite(h[0]) or h[0] <= 0:
        return float("nan")
    r = h / h[0]
    for i in range(1, len(ys)):
        if np.isfinite(r[i]) and r[i] <= 0.5 < r[i - 1]:
            return float(ys[i - 1] + (r[i - 1] - 0.5) / (r[i - 1] - r[i]) * (ys[i] - ys[i - 1]))
    return float("nan")


def summarize(eos):
    rows = load(BASE / "data" / f"hen_{eos}.jsonl")
    by = {}
    for r in rows:
        if r.get("error") and "CO_frozen" not in r:
            pass
        by.setdefault(spec_key(r["job"]), {})[r["job"]["y"]] = r
    out = []
    for k, d in sorted(by.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2])):
        ys = np.array(sorted(d))
        rec = dict(eos=eos, vap=k[0], param=k[1], opts=k[2], n_y=len(ys))

        def col(name):
            return np.array([g(d[y], name) for y in ys])
        sel = (ys >= 0.1) & (ys <= 0.4)
        for mode in ("frozen", "rebound"):
            CO, H2 = col(f"CO_{mode}"), col(f"H2_{mode}")
            h0 = H2[0] if ys[0] == 0 else float("nan")
            ypk, copk = peak_refine(ys[sel], CO[sel])
            rec[f"y_peak_{mode}"] = ypk
            rec[f"x_peak_{mode}_pct"] = 100 * x_of_y(ypk) if np.isfinite(ypk) else float("nan")
            rec[f"CO_max_{mode}"] = copk
            rec[f"H2_0_{mode}"] = h0
            rec[f"ratio_{mode}"] = copk / h0 if np.isfinite(h0) and h0 > 0 and np.isfinite(copk) else float("nan")
            yh = half_point(ys, H2)
            rec[f"y_half_{mode}"] = yh
            rec[f"x_half_{mode}_pct"] = 100 * x_of_y(yh) if np.isfinite(yh) else float("nan")
        for tag, y0 in (("y0", 0.0), ("y02", 0.2)):
            if y0 in d:
                rr = d[y0]
                rec[f"T_coll_{tag}"] = g(rr, "T_coll")
                rec[f"x_H2O_{tag}"] = g(rr, "x_H2O")
                rec[f"Tmax_{tag}"] = g(rr, "Tmax")
                rec[f"Pmax_GPa_{tag}"] = g(rr, "Pmax_GPa")
                rec[f"Rmin_um_{tag}"] = g(rr, "Rmin_um")
                rec[f"mach_{tag}"] = g(rr, "mach")
        out.append(rec)
    return out


def interp_param(xs, vals, target, logx=True):
    """Valori del parametro (xs crescente) per cui la curva vals(xs) = target (interpolazione lineare in log x); lista delle intersezioni."""
    res = []
    for i in range(len(xs) - 1):
        a, b = vals[i], vals[i + 1]
        if not (np.isfinite(a) and np.isfinite(b)):
            continue
        if (a - target) * (b - target) <= 0 and a != b:
            t = (target - a) / (b - a)
            x = math.exp(math.log(xs[i]) + t * (math.log(xs[i + 1]) - math.log(xs[i])))
            res.append(x)
    return res


def log_interp_cross(xs, vals, target):
    """Come interp_param ma l'interpolazione e' log-log sui valori (rapporto)."""
    res = []
    for i in range(len(xs) - 1):
        a, b = vals[i], vals[i + 1]
        if not (np.isfinite(a) and np.isfinite(b)) or a <= 0 or b <= 0:
            continue
        la, lb, lt = math.log(a), math.log(b), math.log(target)
        if (la - lt) * (lb - lt) <= 0 and la != lb:
            t = (lt - la) / (lb - la)
            res.append(math.exp(math.log(xs[i]) + t * (math.log(xs[i + 1]) - math.log(xs[i]))))
    return res


def main():
    allrows, lines = [], []
    P = lines.append
    for eos in ("ideal", "vdw"):
        if not (BASE / "data" / f"hen_{eos}.jsonl").exists():
            continue
        sm = summarize(eos)
        allrows += sm
        P(f"\n## Gas {eos}\n")
        P("| modello | parametro | T coll. y=0.2 (K) | x(H2O) y=0.2 | Tmax dinamica | CO_max/H2(0) frozen | y picco CO fz | y/2 H2 fz | rapporto rebound | y picco rb | y/2 H2 rb | T coll. y=0 | H2(0) fz |")
        P("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for r in sm:
            if r["opts"] != "{}":
                continue
            lab = {"beta": "beta", "hks": "HKS alpha", "hksd": "HKS+diff. alpha"}[r["vap"]]
            P(f"| {lab} | {r['param']:g} | {r.get('T_coll_y02', float('nan')):.0f} | {r.get('x_H2O_y02', float('nan')):.3f} | {r.get('Tmax_y02', float('nan')):.0f} | {r['ratio_frozen']:.2f} | "
              f"{r['y_peak_frozen']:.3f} | {r['y_half_frozen']:.3f} | {r['ratio_rebound']:.2f} | {r['y_peak_rebound']:.3f} | {r['y_half_rebound']:.3f} | {r.get('T_coll_y0', float('nan')):.0f} | {r['H2_0_frozen']:.2e} |")
    keys = sorted({k for r in allrows for k in r})
    with open(BASE / "data" / "hen_summary.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(allrows)

    # ---- mappa alpha <-> beta
    mp = []
    P("\n## Mappa alpha <-> beta\n")
    for eos in ("ideal", "vdw"):
        sm = [r for r in allrows if r["eos"] == eos]
        betas = sorted([r for r in sm if r["vap"] == "beta"], key=lambda r: r["param"])
        if not betas:
            continue
        for vap, lab in (("hks", "HKS (uniforme)"), ("hksd", "HKS + diffusione in serie")):
            fam = sorted([r for r in sm if r["vap"] == vap and r["opts"] == "{}"], key=lambda r: r["param"])
            if len(fam) < 3:
                continue
            al = np.array([r["param"] for r in fam])
            T = np.array([r.get("T_coll_y02", np.nan) for r in fam])
            xw = np.array([r.get("x_H2O_y02", np.nan) for r in fam])
            rf = np.array([r["ratio_frozen"] for r in fam])
            rr = np.array([r["ratio_rebound"] for r in fam])
            P(f"\n### {eos}, {lab}\n")
            P("| beta di riferimento | T coll. (K) | x(H2O) | alpha con stesso T | alpha con stesso x(H2O) |")
            P("|---|---|---|---|---|")
            for b in betas:
                if b["param"] not in (0.4, 0.5, 0.7, 1.0, 1.2):
                    continue
                aT = interp_param(al, T, b["T_coll_y02"])
                ax = interp_param(al, xw, b["x_H2O_y02"])
                P(f"| {b['param']:g} | {b['T_coll_y02']:.0f} | {b['x_H2O_y02']:.3f} | {', '.join(f'{a:.3g}' for a in aT) or '-'} | {', '.join(f'{a:.3g}' for a in ax) or '-'} |")
                mp.append(dict(eos=eos, family=vap, beta=b["param"], T=b["T_coll_y02"], xw=b["x_H2O_y02"], alpha_T=";".join(f"{a:.4g}" for a in aT), alpha_xw=";".join(f"{a:.4g}" for a in ax)))
            for mode, vals, bk in (("frozen", rf, "ratio_frozen"), ("rebound", rr, "ratio_rebound")):
                wl = log_interp_cross(al, vals, LO)
                wh = log_interp_cross(al, vals, HI)
                wc = log_interp_cross(al, vals, RATIO)
                bw_l = log_interp_cross(np.array([b["param"] for b in betas]), np.array([b[bk] for b in betas]), LO)
                bw_h = log_interp_cross(np.array([b["param"] for b in betas]), np.array([b[bk] for b in betas]), HI)
                P(f"- {mode}: alpha con rapporto {LO:.2f} / {RATIO:.2f} / {HI:.2f}: {[round(a, 4) for a in wl]} / {[round(a, 4) for a in wc]} / {[round(a, 4) for a in wh]}; "
                  f"finestra beta (stessa griglia): {[round(a, 3) for a in bw_l]} - {[round(a, 3) for a in bw_h]}")
                mp.append(dict(eos=eos, family=vap, mode=mode, ratio_lo=LO, ratio_hi=HI, alpha_at_lo=";".join(f"{a:.4g}" for a in wl), alpha_at_mid=";".join(f"{a:.4g}" for a in wc),
                               alpha_at_hi=";".join(f"{a:.4g}" for a in wh), beta_at_lo=";".join(f"{a:.4g}" for a in bw_l), beta_at_hi=";".join(f"{a:.4g}" for a in bw_h)))
    keys = sorted({k for r in mp for k in r})
    with open(BASE / "data" / "hen_map.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(mp)
    txt = "# WP22 - Henglein: stato al collasso e rapporto CO/H2 contro beta e alpha\n" + "\n".join(lines)
    (BASE / "data" / "analysis_hen.md").write_text(txt, encoding="utf-8")
    print(txt)


if __name__ == "__main__":
    main()
