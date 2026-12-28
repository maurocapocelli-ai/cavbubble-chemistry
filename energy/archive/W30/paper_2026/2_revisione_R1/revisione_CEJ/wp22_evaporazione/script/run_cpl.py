"""WP22: cinetica accoppiata (mode='coupled', GRI-Mech 53 specie) a Henglein per alcuni alpha (HKS) e beta di riferimento, gas ideale; y = 0, 0.15, 0.2, 0.25, 0.3.
Inventario dopo 5 cicli e dopo 1 ciclo. Uso: python run_cpl.py [workers] [lista di alpha separata da virgole] """
import sys

from wp22_lib import BASE, run_pool

YS = [0.0, 0.15, 0.2, 0.25, 0.3]


def jobs(alphas, betas):
    out = []
    for b in betas:
        for y in YS:
            out.append(dict(kind="cpl", eos="ideal", vap="beta", beta=b, y=y))
    for a in alphas:
        for y in YS:
            out.append(dict(kind="cpl", eos="ideal", vap="hks", alpha=a, y=y))
    return out


if __name__ == "__main__":
    w = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    alphas = [float(x) for x in sys.argv[2].split(",")] if len(sys.argv) > 2 else [0.08, 0.1, 0.12, 0.14, 0.17]
    betas = ([] if sys.argv[3] == "none" else [float(x) for x in sys.argv[3].split(",")]) if len(sys.argv) > 3 else [0.4, 0.5, 1.0]
    run_pool(jobs(alphas, betas), BASE / "data" / "cpl.jsonl", workers=w, timeout=1500)
