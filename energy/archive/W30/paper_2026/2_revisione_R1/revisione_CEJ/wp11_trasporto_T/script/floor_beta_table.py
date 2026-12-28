"""WP11: tabella del pavimento a beta ricalibrato -> data/floor_beta_table.md (usa data/floor_beta.jsonl)."""
import json
from pathlib import Path
import numpy as np
DATA = Path(__file__).resolve().parent.parent / "data"
M, KWH = 44.0095e-3, 3.6e6
rows = [json.loads(l) for l in open(DATA / "floor_beta.jsonl", encoding="utf-8")]
out = ["## (iv-bis) Punto del pavimento a beta ricalibrato (centro finestra frozen di ciascuna scelta di T)\n",
       "| eos / stato | T di valutazione | beta | Tmax (K) | W (J/ciclo) | resa frozen (mol/ciclo) | E_floor frozen (kWh/kg) | resa rebound | E_floor rebound (kWh/kg) |", "|---|---|---|---|---|---|---|---|---|"]
base = {}
def pc(a, b): return f" ({100 * (a / b - 1):+.1f}%)"
for r in rows:
    j = r["job"]; W = r["W"]
    for dens in (("P",) if j["eos"] == "ideal" else ("V", "P")):
        v = {}
        for tg in ("fz", "rb"):
            ns = [r["cyc"][str(k)]["chem"][f"{tg}_{dens}"]["CO"] for k in (5, 6, 7)]
            v[tg] = (float(np.mean(ns)), sum(W) / (sum(ns) * M * KWH))
        d = dict(T=r["dyn"]["Tmax"], W=float(np.mean(W)), nfz=v["fz"][0], Efz=v["fz"][1], nrb=v["rb"][0], Erb=v["rb"][1])
        key = (j["eos"], dens)
        if j["tmode"] == "ambient":
            base[key] = d
        b = base.get(key)
        f = lambda k, n=4: f"{d[k]:.{n}g}" + (pc(d[k], b[k]) if (b and j["tmode"] != "ambient") else "")
        out.append(f"| {j['eos']} {dens if j['eos']=='vdw' else ''} | {j['tmode']} | {j['beta']:g} | {f('T',5)} | {f('W')} | {f('nfz')} | {f('Efz')} | {f('nrb')} | {f('Erb')} |")
(DATA / "floor_beta_table.md").write_text("\n".join(out), encoding="utf-8")
print("\n".join(out))
