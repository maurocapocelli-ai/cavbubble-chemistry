"""R2 commento 1: campagne. Uso: python run_c1.py hen|col|cpl [workers]"""
import sys

from c1_lib import BASE, run_pool

YS = [0.0, 0.025, 0.05, 0.075, 0.1, 0.125, 0.15, 0.175, 0.2, 0.225, 0.25, 0.275, 0.3, 0.325, 0.35, 0.4]
HKS = [0.002, 0.003, 0.005, 0.007, 0.01, 0.0125, 0.015, 0.02, 0.025, 0.03, 0.04, 0.07, 0.1, 0.13]
HKSD = [0.005, 0.01, 0.015, 0.02, 0.03, 0.04, 0.07, 0.1]
BETAS = [0.4, 0.5, 0.7, 1.0, 1.2]


def jobs(kind):
    out = []
    if kind == "hen":
        for y in YS:
            out += [dict(kind="hen", vap="hks", alpha=a, y=y) for a in HKS]
            out += [dict(kind="hen", vap="hksd", alpha=a, y=y) for a in HKSD]
            out += [dict(kind="hen", vap="beta", beta=b, y=y) for b in BETAS]
    elif kind == "col":
        for PA in (1.8, 2.0, 2.32):
            out += [dict(kind="col", PA=PA, vap="hks", alpha=a) for a in (0.001, 0.007, 0.04, 0.1, 0.2)]
            out += [dict(kind="col", PA=PA, vap="hksd", alpha=a) for a in (0.007, 0.1)]
            out += [dict(kind="col", PA=PA, vap="beta", beta=b) for b in (0.5, 1.0)]
    elif kind == "hen8":
        for y in YS:
            out += [dict(kind="hen8", vap="hks", alpha=a, y=y) for a in (0.007, 0.01, 0.02, 0.1, 0.13)]
            out += [dict(kind="hen8", vap="hksd", alpha=a, y=y) for a in (0.01, 0.02)]
            out += [dict(kind="hen8", vap="beta", beta=b, y=y) for b in (0.5, 1.0)]
    elif kind == "cpl":
        for y in YS:
            out += [dict(kind="cpl", vap="hks", alpha=a, y=y) for a in (0.005, 0.01, 0.015, 0.02, 0.03)]
            out += [dict(kind="cpl", vap="hksd", alpha=a, y=y) for a in (0.01, 0.02)]
        out += [dict(kind="cpl", vap="beta", beta=b, y=0.0) for b in BETAS]
        out += [dict(kind="cpl", vap="hks", alpha=a, y=0.0) for a in (0.07, 0.1, 0.13)]
    return out


if __name__ == "__main__":
    k = sys.argv[1]
    run_pool(jobs(k), BASE / "data" / f"{k}.jsonl", workers=int(sys.argv[2]) if len(sys.argv) > 2 else 6)
