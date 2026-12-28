"""R2 commento 1: robustezza del rapporto CO_max/H2(0) (frozen) rispetto alla scelta del collasso (8 cicli). -> ../data/analysis_hen8.md"""
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parent.parent
rows = [json.loads(x) for x in open(BASE / "data" / "hen8.jsonl", encoding="utf-8")]
grp = defaultdict(dict)
for r in rows:
    j = r["job"]
    grp[json.dumps({k: j[k] for k in j if k != "y"}, sort_keys=True)][j["y"]] = r


def lab(j):
    v = j.get("vap", "beta")
    return f"beta {j['beta']:g}" if v == "beta" else f"{'HK' if v == 'hks' else 'HK+diff'} {j['alpha']:g}"


def sel(r, how):
    if how == "first":
        ks = [0]
    elif how == "c5":
        ks = [r.get("k_sel5", 0)]
    elif how == "mean678":
        ks = [5, 6, 7]
    else:
        ks = [int(how)]
    co = [r.get(f"CO_c{k}", float("nan")) for k in ks]
    h2 = [r.get(f"H2_c{k}", float("nan")) for k in ks]
    return float(np.mean(co)), float(np.mean(h2))


L = ["# Rapporto CO_max/H2(0), frozen, per scelta del collasso (Henglein, ideale, 8 cicli)\n",
     "| modello | 1o ciclo | piu' profondo dei primi 5 (R1) | media cicli 6-8 | min-max sui cicli 1-8 | T coll cicli 1-8 (y=0) | x_H2O cicli 1-8 (y=0) |", "|---|---|---|---|---|---|---|"]
for k in sorted(grp, key=lambda s: ({"beta": 0, "hks": 1, "hksd": 2}[json.loads(s)["vap"]], json.loads(s).get("alpha", json.loads(s).get("beta")))):
    g = grp[k]; j = json.loads(k)
    if 0.0 not in g:
        continue
    vals = {}
    for how in ("first", "c5", "mean678") + tuple(str(i) for i in range(8)):
        h2 = sel(g[0.0], how)[1]
        cos = [sel(g[y], how)[0] for y in g if y > 0]
        vals[how] = max(cos) / h2 if h2 > 0 else float("nan")
    per = [vals[str(i)] for i in range(8) if math.isfinite(vals[str(i)])]
    r0 = g[0.0]
    L.append(f"| {lab(j)} | {vals['first']:.2f} | {vals['c5']:.2f} | {vals['mean678']:.2f} | {min(per):.2f}-{max(per):.2f} | "
             + " ".join(f"{r0.get(f'Tc_c{i}', float('nan')):.0f}" for i in range(8)) + " | " + " ".join(f"{r0.get(f'xw_c{i}', float('nan')):.2f}" for i in range(8)) + " |")
(BASE / "data" / "analysis_hen8.md").write_text("\n".join(L) + "\n", encoding="utf-8")
print("\n".join(L))
