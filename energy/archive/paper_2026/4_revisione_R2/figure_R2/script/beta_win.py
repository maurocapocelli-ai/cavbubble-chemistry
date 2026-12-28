"""Finestre di beta della R2 (rapporto CO_max/H2(0) = 1.72 +-21%, cioe' 10-15% per punto, popolazioni uguali; Tab. S6 R2) e interpolazione log-log
dei risultati di calcoli/c3_beta_calibrato (beta = 0.35, 0.45, 0.55, 0.7, 0.85, 1; beta = 1 da W30 wp23)."""
import math
import sys
from fs_r2 import CALC

sys.path.insert(0, str(CALC / "c3_beta_calibrato" / "script"))
import analyze_c3 as A  # noqa: E402  (carica i risultati; scrive analysis_c3.md)

WIN = {"ideal": {"fz": (0.89, 1.22), "rb": (0.45, 0.62), "c1": (0.45, 0.73), "c5": (0.34, 0.54)},
       "vdw": {"fz": (0.85, 1.11), "rb": (0.56, 0.76), "c1": (0.63, 1.0), "c5": (0.46, 0.64)}}


def interp(fun, b, betas=None):
    xs = sorted(betas or A.BETAS)
    ys = [fun(x) for x in xs]
    for i in range(len(xs) - 1):
        if xs[i] <= b <= xs[i + 1]:
            y0, y1 = ys[i], ys[i + 1]
            if not (y0 > 0 and y1 > 0):
                return float("nan")
            t = (math.log(b) - math.log(xs[i])) / (math.log(xs[i + 1]) - math.log(xs[i]))
            return math.exp(math.log(y0) + t * (math.log(y1) - math.log(y0)))
    return float("nan")


def window(fun, eos, sch, betas=None):
    """(valore al centro geometrico della finestra, estremo a beta basso, estremo a beta alto)."""
    lo, hi = WIN[eos][sch]
    bmin = min(betas or A.BETAS)
    lo = max(lo, bmin)                      # 0.34 -> 0.35 (estremo della griglia calcolata)
    return interp(fun, math.sqrt(lo * hi), betas), interp(fun, lo, betas), interp(fun, hi, betas)
