"""WP22: rapporto CO_max/H2(0) con la cinetica accoppiata (5 cicli e primo ciclo) per beta e alpha (HKS), gas ideale. Scrive data/analysis_cpl.md"""
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0, str(HERE))
from wp22_lib import load  # noqa: E402

LO, HI, MID = 1.72 * 0.85, 1.72 * 1.15, 1.72
rows = load(BASE / "data" / "cpl.jsonl")
by = {}
for r in rows:
    j = r["job"]
    k = (j["vap"], j.get("beta") if j["vap"] == "beta" else j.get("alpha"))
    by.setdefault(k, {})[j["y"]] = r
lines = ["# WP22 - cinetica accoppiata, Henglein (ideale), y = 0, 0.15, 0.2, 0.25, 0.3; CO_max sulla griglia y = 0.15-0.3, H2 a y = 0\n",
         "| modello | Tmax dinamica y=0.2 (K) | H2(0) 5 cicli | CO_max 5 cicli (y) | rapporto 5 cicli | H2(0) 1 ciclo | CO_max 1 ciclo (y) | rapporto 1 ciclo |", "|---|---|---|---|---|---|---|---|"]
tab = {"beta": [], "hks": []}
for k in sorted(by, key=lambda t: (t[0] != "beta", t[1])):
    d = by[k]

    def g(y, f):
        r = d.get(y)
        return r.get(f) if r and not r.get("error") else None
    h5, h1 = g(0.0, "H2_c5"), g(0.0, "H2_c1")
    c5 = max(((g(y, "CO_c5") or 0.0), y) for y in (0.15, 0.2, 0.25, 0.3))
    c1 = max(((g(y, "CO_c1") or 0.0), y) for y in (0.15, 0.2, 0.25, 0.3))
    r5 = c5[0] / h5 if h5 else float("nan")
    r1 = c1[0] / h1 if h1 else float("nan")
    tab[k[0]].append((k[1], r5, r1))
    lab = f"beta={k[1]:g}" if k[0] == "beta" else f"HKS a={k[1]:g}"
    lines.append(f"| {lab} | {g(0.2, 'Tmax') or float('nan'):.0f} | {h5 or float('nan'):.2e} | {c5[0]:.2e} ({c5[1]:.2f}) | {r5:.2f} | {h1 or float('nan'):.2e} | {c1[0]:.2e} ({c1[1]:.2f}) | {r1:.2f} |")


def cross(pts, idx, target):
    xs = [p[0] for p in pts]
    vs = [p[idx] for p in pts]
    out = []
    for i in range(len(xs) - 1):
        a, b = vs[i], vs[i + 1]
        if np.isfinite(a) and np.isfinite(b) and a > 0 and b > 0 and (math.log(a) - math.log(target)) * (math.log(b) - math.log(target)) <= 0 and a != b:
            t = (math.log(target) - math.log(a)) / (math.log(b) - math.log(a))
            out.append(math.exp(math.log(xs[i]) + t * (math.log(xs[i + 1]) - math.log(xs[i]))))
    return out


lines.append("")
for fam in ("beta", "hks"):
    pts = sorted(tab[fam])
    for idx, nm in ((1, "5 cicli"), (2, "1 ciclo")):
        lo, mid, hi = cross(pts, idx, LO), cross(pts, idx, MID), cross(pts, idx, HI)
        lines.append(f"- {fam}, coupled {nm}: parametro con rapporto {LO:.2f} / {MID:.2f} / {HI:.2f}: {[round(x, 3) for x in lo]} / {[round(x, 3) for x in mid]} / {[round(x, 3) for x in hi]}")
txt = "\n".join(lines)
(BASE / "data" / "analysis_cpl.md").write_text(txt, encoding="utf-8")
print(txt)
