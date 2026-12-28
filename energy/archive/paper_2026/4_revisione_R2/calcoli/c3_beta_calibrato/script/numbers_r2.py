"""Numeri R2 per il testo (Tab. 5, Tab. S8, Sez. 3.4 e 3.6): valori agli estremi delle finestre di beta (beta_win.WIN), interpolazione log-log.
Uso: python numbers_r2.py -> ../data/numbers_r2.md"""
import math, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "figure_R2" / "script"))
import beta_win as B  # noqa: E402
A = B.A
g = A.g
L = []
P = L.append
def fmt(x):
    return "nan" if not (x == x) else f"{x:.3g}"
def rng(fun, eos, sch):
    c, lo, hi = B.window(fun, eos, sch)
    a, b = sorted([lo, hi])
    return f"{fmt(a)}-{fmt(b)} (centro {fmt(c)})"
def row(tag):
    return lambda b: g(A.rows[b].get(tag), K[0])
P("# Numeri R2 (finestre di beta a +-21%)\n")
P("## Tab. 5: CO per collasso, accoppiata 1o ciclo (c1) e rebound (rb); H2 accoppiata 1o ciclo (fresh)\n")
for eos in ("ideal", "vdw"):
    d = "V" if eos == "vdw" else "P"
    for name in ("Ar y0.2", "N2 y0.2", "CO2-rich y0.9"):
        t = f"d|{eos}|ref|{name}"
        f_c1 = lambda b: g(A.rows[b].get(t), "cpl_dn_c1")
        f_rb = lambda b: g(A.rows[b].get(t), f"n_rb_{d}")
        f_h2 = lambda b: g(A.rows[b].get(t), "fr_n_H2")
        f_T = lambda b: g(A.rows[b].get(t), "cpl_Tmax_K")
        f_fz = lambda b: g(A.rows[b].get(t), f"n_fz_{d}")
        fz1 = f_fz(1.0)
        rat = lambda b: fz1 / f_c1(b)
        P(f"- {eos} {name}: CO c1 {rng(f_c1, eos, 'c1')}; CO rb {rng(f_rb, eos, 'rb')}; H2 c1 {rng(f_h2, eos, 'c1')}; "
          f"T cpl c1-window {rng(f_T, eos, 'c1')}; frozen(b=1)/c1 {rng(rat, eos, 'c1')}; frozen(b=1)/rb {rng(lambda b: fz1 / f_rb(b), eos, 'rb')}")
P("\n## Tab. S8\n")
EPS, M, KWH = A.EPS, A.MCO2, A.KWH
for eos in ("ideal", "vdw"):
    d = "V" if eos == "vdw" else "P"
    t = f"d|{eos}|ref|Ar y0.2"
    sc_rb = lambda b: EPS / (g(A.rows[b].get(t), f"n_rb_{d}") * M * KWH)
    sc_c1 = lambda b: EPS / (g(A.rows[b].get(t), "cpl_dn_c1") * M * KWH)
    fl_c = lambda b: g(A.rows[b].get(t), "E_cpl_fresh")
    P(f"- {eos}: scenario rb {rng(sc_rb, eos, 'rb')}; scenario c1 {rng(sc_c1, eos, 'c1')}; ref floor coupled {rng(fl_c, eos, 'c1')}")
    fz = g(A.rows[1.0].get(t), f"E_naive_fz_{d}")
    P(f"  - coupled/frozen floor (frozen b=1 {fz:.1f}): ref {rng(lambda b: fl_c(b) / fz, eos, 'c1')}")
    for tg in (f"b|{eos}|300|3.18|5|CO", f"b|{eos}|300|3.18|5|H2"):
        fzz = g(A.rows[1.0].get(tg), f"E_naive_fz_{d}")
        P(f"  - {tg}: coupled/frozen {rng(lambda b: g(A.rows[b].get(tg), 'E_cpl_fresh') / fzz, eos, 'c1')}; rebound/frozen {rng(lambda b: g(A.rows[b].get(tg), f'E_naive_rb_{d}') / fzz, eos, 'rb')}")
# minima vdW
def minimum(key, prod, pref=None, sch="c1"):
    def f(b):
        v = [g(r, key) for tg, r in A.rows[b].items() if tg.split("|")[1] == "vdw" and (r.get("product") == prod) and (pref is None or tg.startswith(pref))]
        v = [x for x in v if x == x and x > 0]
        return min(v) if v else float("nan")
    return f
P("\n## Minimi vdW\n")
P(f"- coupled CO2 min: {rng(minimum('E_cpl_fresh', 'CO'), 'vdw', 'c1')}")
P(f"- rebound CO2 min naive (gruppo a): {rng(minimum('E_naive_rb_V', 'CO', 'a|'), 'vdw', 'rb')}; cicli 6-8: {rng(minimum('E_cyc_rb_V', 'CO', 'a|'), 'vdw', 'rb')}")
P(f"- frozen CO2 min naive (gruppo a): {rng(minimum('E_naive_fz_V', 'CO', 'a|'), 'vdw', 'fz')}")
for tg in ("c|vdw|140|1.727|14|H2", "c|vdw|150|3.2|20|H2", "c|vdw|200|1.5|8|H2"):
    P(f"- H2 coupled {tg}: {rng(lambda b: g(A.rows[b].get(tg), 'E_cpl_fresh'), 'vdw', 'c1')}")
P(f"- H2 coupled min: {rng(minimum('E_cpl_fresh', 'H2'), 'vdw', 'c1')}")
P(f"- H2 rebound min naive: {rng(minimum('E_naive_rb_V', 'H2'), 'vdw', 'rb')}; cicli 6-8: {rng(minimum('E_cyc_rb_V', 'H2'), 'vdw', 'rb')}")
P(f"- H2 frozen min naive: {rng(minimum('E_naive_fz_V', 'H2'), 'vdw', 'fz')}")
out = HERE.parent / "data" / "numbers_r2.md"
out.write_text("\n".join(L) + "\n", encoding="utf-8")
print("\n".join(L))
