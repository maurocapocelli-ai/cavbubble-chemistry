"""R2 commento 1: analisi. Uso: python analyze_c1.py -> ../data/analysis_c1.md"""
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parent.parent
NA = 6.02214076e23
R_EXP = 1.72
L = []
P = L.append


def load(name):
    p = BASE / "data" / name
    return [json.loads(x) for x in open(p, encoding="utf-8")] if p.exists() else []


def lab(j):
    v = j.get("vap", "beta")
    return f"beta {j['beta']:g}" if v == "beta" else f"{'HK' if v == 'hks' else 'HK+diff'} {j['alpha']:g}"


def order(j):
    v = j.get("vap", "beta")
    return ({"beta": 0, "hks": 1, "hksd": 2}[v], j.get("beta", 0) if v == "beta" else j["alpha"])


# ------------------------------------------------------------------ Henglein: rapporto CO_max / H2(0)
hen = load("hen.jsonl")
grp = defaultdict(dict)
for r in hen:
    j = r["job"]
    grp[json.dumps({k: j[k] for k in j if k != "y"}, sort_keys=True)][j["y"]] = r
P("# Henglein (300 kHz, 3.18 atm, R0 = 5 um, 20 C, ideale): rapporto CO_max/H2(0) e stato a y = 0\n")
P("| modello | CO/H2 frozen | CO/H2 rebound | y picco CO fz | T coll y=0 | x_H2O coll y=0 | x_H2O Rmax y=0 | perdita H2O nel collasso y=0 | Tmax 5 cicli y=0 | O/OH fz y=0 | O2/(H2O2+OH/2) fz | rb | OH-eq per J (W ciclo) fz |")
P("|---|" + "---|" * 12)
rows_out = []
for k in sorted(grp, key=lambda s: order(json.loads(s))):
    g = grp[k]
    j = json.loads(k)
    if 0.0 not in g or any("error" in r for r in g.values()):
        P(f"| {lab(j)} | errore |" + " |" * 11)
        continue
    r0 = g[0.0]
    out = {}
    for m in ("frozen", "rebound"):
        h2 = r0.get(f"H2_{m}", float("nan"))
        cos = [(g[y].get(f"CO_{m}", float("nan")), y) for y in sorted(g) if y > 0]
        cmax, ypk = max(cos)
        out[m] = (cmax / h2 if h2 > 0 else float("nan"), ypk)
    n = lambda sp, m="frozen": r0.get(f"{sp}_{m}", float("nan")) * NA
    crit = lambda m: n("O2", m) / (n("H2O2", m) + 0.5 * n("OH", m))
    oxe = n("OH") + 2 * n("H2O2") + n("HO2") + 2 * n("O")
    P(f"| {lab(j)} | {out['frozen'][0]:.2f} | {out['rebound'][0]:.2f} | {out['frozen'][1]:.3f} | {r0['T_coll']:.0f} | {r0['x_H2O']:.3f} | {r0['x_H2O_Rmax']:.3f} | {r0['loss_H2O']:+.2f} | "
      f"{r0['Tmax']:.0f} | {n('O') / n('OH'):.2f} | {crit('frozen'):.2f} | {crit('rebound'):.2f} | {oxe / r0['W_cycle_J']:.1e} |")
    rows_out.append(dict(model=lab(j), vap=j.get("vap"), par=j.get("alpha", j.get("beta")), ratio_fz=out["frozen"][0], ratio_rb=out["rebound"][0]))


# finestre (interpolazione log-lineare) per ciascuna famiglia
def windows(fam, key, lo, hi):
    pts = sorted((r["par"], r[key]) for r in rows_out if r["vap"] == fam and math.isfinite(r[key]))
    if len(pts) < 2:
        return []
    x = np.log([p[0] for p in pts]); y = np.array([p[1] for p in pts])
    gx = np.linspace(x[0], x[-1], 4000); gy = np.interp(gx, x, y)
    ok = (gy >= lo) & (gy <= hi)
    segs, s = [], None
    for i, o in enumerate(ok):
        if o and s is None:
            s = i
        if (not o or i == len(ok) - 1) and s is not None:
            e = i if o else i - 1
            segs.append(f"{math.exp(gx[s]):.3g}-{math.exp(gx[e]):.3g}")
            s = None
    return segs


P("\n## Finestre del parametro che riproducono 1.72 (+-7%, +-15%, +-21%)\n")
for fam in ("beta", "hks", "hksd"):
    for key in ("ratio_fz", "ratio_rb"):
        s = "; ".join(f"{u}: {', '.join(windows(fam, key, R_EXP * (1 - u), R_EXP * (1 + u))) or '-'}" for u in (0.07, 0.15, 0.21))
        P(f"- {fam} {key}: {s}")

# ------------------------------------------------------------------ cinetica accoppiata
cpl = load("cpl.jsonl")
if cpl:
    P("\n# Cinetica accoppiata, Henglein\n")
    cg = defaultdict(dict)
    for r in cpl:
        j = r["job"]
        cg[json.dumps({k: j[k] for k in j if k != "y"}, sort_keys=True)][j["y"]] = r
    P("| modello | n y | CO/H2 c1 | CO/H2 c5 | Tmax y=0 | O/OH c1 y=0 | O2/(H2O2+OH/2) c1 y=0 | c5 y=0 | H2 c1 y=0 (mol) |")
    P("|---|---|---|---|---|---|---|---|---|")
    for k in sorted(cg, key=lambda s: order(json.loads(s))):
        g = cg[k]; j = json.loads(k)
        if 0.0 not in g or "error" in g[0.0]:
            P(f"| {lab(j)} | errore |"); continue
        r0 = g[0.0]
        rat = {}
        for c in ("c1", "c5"):
            cos = [g[y].get(f"CO_{c}", float("nan")) for y in g if y > 0 and "error" not in g[y]]
            rat[c] = (max(cos) / r0[f"H2_{c}"]) if cos else float("nan")
        crit = lambda c: r0[f"O2_{c}"] / (r0[f"H2O2_{c}"] + 0.5 * r0[f"OH_{c}"])
        P(f"| {lab(j)} | {len(g)} | {rat['c1']:.2f} | {rat['c5']:.2f} | {r0['Tmax']:.0f} | {r0['O_c1'] / r0['OH_c1']:.2f} | {crit('c1'):.2f} | {crit('c5'):.2f} | {r0['H2_c1']:.2e} |")

# ------------------------------------------------------------------ caso di Colussi
col = load("col.jsonl")
if col:
    P("\n# Caso di Colussi et al. 1998 (Ar, R0 = 2 um, 300 kHz, 25 C), primo collasso, chimica frozen\n")
    P("Colussi (PA 1.8 atm, alpha 1e-3, eps 0): Rmax 6.67 um, Rmin 1.15 um, Tmax 4017 K, M 0.089; molecole OH 8.8e7, O 6.2e5, H 9.1e6, H2 4.0e7, H2O2 2.3e3. "
      "PA 2 atm: Tmax 4512 K (Rmax 8.3 um). PhiOH 3.7e17/J senza perdite, 1e17/J con alpha 7e-3, eps 0.04.\n")
    P("| PA | modello | Rmax um | Rmin um | T coll K | Mach | x_H2O Rmax | x_H2O coll | perdita H2O | OH | O | H | H2 | H2O2 | O2/(H2O2+OH/2) fz | rb | OH/J (Wext di Colussi) |")
    P("|---|---|" + "---|" * 15)
    for r in sorted(col, key=lambda r: (r["job"]["PA"], order(r["job"]))):
        j = r["job"]
        n = lambda sp, m="frozen": r.get(f"{sp}_{m}_1", float("nan")) * NA
        crit = lambda m: n("O2", m) / (n("H2O2", m) + 0.5 * n("OH", m))
        P(f"| {j['PA']} | {lab(j)} | {r['Rmax_um_1']:.2f} | {r['Rmin_um_1']:.2f} | {r['T_coll_1']:.0f} | {r['mach_coll_1']:.2f} | {r['x_H2O_Rmax_1']:.2f} | {r['x_H2O_1']:.2f} | "
          f"{r['loss_H2O_1']:+.2f} | {n('OH'):.1e} | {n('O'):.1e} | {n('H'):.1e} | {n('H2'):.1e} | {n('H2O2'):.1e} | {crit('frozen'):.2f} | {crit('rebound'):.2f} | "
          f"{n('OH') / r['Wext_colussi_J_1']:.1e} |")

(BASE / "data" / "analysis_c1.md").write_text("\n".join(L) + "\n", encoding="utf-8")
print("\n".join(L))
