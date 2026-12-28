"""WP22 compito 1: Henglein (300 kHz, R0 5 um, 3.18 atm, 20 C), curva in y per beta, hks (alpha), hksd (alpha); gas ideale e vdW; frozen e rebound.
Uso: python run_hen.py ideal|vdw   (5 sottoprocessi)"""
import sys

from wp22_lib import BASE, run_pool

YS = [0.0, 0.025, 0.05, 0.075, 0.1, 0.125, 0.15, 0.175, 0.2, 0.225, 0.25, 0.275, 0.3, 0.325, 0.35, 0.4]
BETAS = [0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1.0, 1.2]
HKS = [0.005, 0.01, 0.02, 0.03, 0.04, 0.06, 0.08, 0.1, 0.15, 0.2, 0.3, 0.5, 1.0]
HKSD = [0.02, 0.04, 0.07, 0.1, 0.2, 0.3, 0.5, 1.0, 3.0]


def jobs(eos):
    out = []
    if eos == "vdw":          # insieme ridotto (tempo di calcolo)
        betas, hks, hksd = [0.4, 0.5, 0.7, 1.0, 1.2], [0.01, 0.02, 0.04, 0.06, 0.1, 0.15, 0.2, 0.3, 0.5, 1.0], [0.04, 0.1, 0.3, 1.0]
    else:
        betas, hks, hksd = BETAS, HKS, HKSD
    BETAS_, HKS_, HKSD_ = betas, hks, hksd
    for y in YS:
        for b in BETAS_:
            out.append(dict(kind="hen", eos=eos, vap="beta", beta=b, y=y))
    for a in HKS_:
        for y in YS:
            out.append(dict(kind="hen", eos=eos, vap="hks", alpha=a, y=y))
    for a in HKSD_:
        for y in YS:
            out.append(dict(kind="hen", eos=eos, vap="hksd", alpha=a, y=y))
    return out


if __name__ == "__main__":
    eos = sys.argv[1]
    run_pool(jobs(eos), BASE / "data" / f"hen_{eos}.jsonl", workers=int(sys.argv[2]) if len(sys.argv) > 2 else 5, timeout=300)
