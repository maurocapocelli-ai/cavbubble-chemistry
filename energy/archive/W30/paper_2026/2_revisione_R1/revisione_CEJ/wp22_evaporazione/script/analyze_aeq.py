"""WP22: alpha (HKS) che riproduce, in ciascuno dei 12 punti migliori (vdW, y = 0.2), il pavimento frozen e la temperatura al collasso di beta = 1. Scrive data/aeq_top12.csv e stampa il riassunto."""
import csv
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0, str(HERE))
from wp22_lib import load  # noqa: E402

KWH, M_CO2 = 3.6e6, 44.0095e-3


def E_cyc(r):
    if r.get("error"):
        return float("nan")
    Ws = [r.get(f"W{k}") for k in (5, 6, 7)]
    ns = [r.get(f"CO_c{k}") for k in (5, 6, 7)]
    if any(x is None or not np.isfinite(x) for x in Ws + ns):
        return float("nan")
    n = sum(max(x, 0.0) for x in ns)
    return sum(Ws) / (n * M_CO2 * KWH) if n > 0 else float("nan")


def tc(r):
    v = [r.get(f"Tc_c{k}") for k in (5, 6, 7)]
    v = [x for x in v if x is not None]
    return float(np.mean(v)) if v else float("nan")


rows = [r for r in load(BASE / "data" / "floor_top12.jsonl") + load(BASE / "data" / "floor_top12b.jsonl") if r["job"]["eos"] == "vdw" and abs(r["job"]["comp"][3] - 0.2) < 1e-6]
pts = sorted({(r["job"]["f"], r["job"]["PA"], r["job"]["R0"]) for r in rows})
out = []
for t in pts:
    sel = [r for r in rows if (r["job"]["f"], r["job"]["PA"], r["job"]["R0"]) == t]
    b1 = [r for r in sel if r["job"]["vap"] == "beta"][0]
    E1, T1 = E_cyc(b1), tc(b1)
    al = sorted([(r["job"]["alpha"], E_cyc(r), tc(r)) for r in sel if r["job"]["vap"] == "hks"])
    res = dict(f=t[0], PA=t[1], R0=t[2], E_beta1=E1, Tc_beta1=T1)
    for name, k, target in (("alpha_eq_floor", 1, E1), ("alpha_eq_Tc", 2, T1)):
        sols = []
        for (a0, e0, t0), (a1, e1, t1) in zip(al[:-1], al[1:]):
            v0, v1 = (e0, e1) if k == 1 else (t0, t1)
            if np.isfinite(v0) and np.isfinite(v1) and (v0 - target) * (v1 - target) <= 0 and v0 != v1:
                f = (target - v0) / (v1 - v0)
                sols.append(math.exp(math.log(a0) + f * (math.log(a1) - math.log(a0))))
        res[name] = ";".join(f"{s:.3f}" for s in sols)
        res[name + "_first"] = sols[0] if sols else float("nan")
    out.append(res)
with open(BASE / "data" / "aeq_top12.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0]))
    w.writeheader()
    w.writerows(out)
for r in out:
    print(f"{r['f']:g}/{r['PA']:g}/{r['R0']:g}: beta=1 floor {r['E_beta1']:.1f}, Tc {r['Tc_beta1']:.0f} K; alpha_eq(floor) {r['alpha_eq_floor'] or '-'}; alpha_eq(Tc) {r['alpha_eq_Tc'] or '-'}")
a1 = [r["alpha_eq_floor_first"] for r in out if np.isfinite(r["alpha_eq_floor_first"])]
a2 = [r["alpha_eq_Tc_first"] for r in out if np.isfinite(r["alpha_eq_Tc_first"])]
print(f"alpha_eq(floor): n {len(a1)}, mediana {np.median(a1):.3f}, intervallo {min(a1):.3f}-{max(a1):.3f}")
if a2:
    print(f"alpha_eq(Tc): n {len(a2)}, mediana {np.median(a2):.3f}, intervallo {min(a2):.3f}-{max(a2):.3f}")
