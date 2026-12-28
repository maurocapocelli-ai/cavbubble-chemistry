"""WP20: secondo coefficiente viriale B2(T) delle quattro EOS contro un potenziale Lennard-Jones (parametri di trasporto di GRI-Mech, Cantera) come PROXY
di riferimento ad alta T. B2(vdW) = b - a/(RT) (= hardcore + attrazione; vale anche per CS, che ha lo stesso B2), B2(PR) = b_PR - a_PR(T)/(RT).
Il proxy LJ non e' un dato sperimentale ad alta T (la repulsione reale e' piu' morbida di r^-12): serve solo a mostrare dove vdW/PR sono grossolani.
Scrive data/b2_check.csv e log/b2_check.txt."""
import csv
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0, str(HERE))
import cantera as ct  # noqa: E402
import cavbubble_eos as cb  # noqa: E402

NA, R = cb.NA, cb.R_GAS
names = ("AR", "N2", "H2O", "CO2")
g = ct.Solution("gri30.yaml")
lj = {n: (g.species(n).transport.diameter, g.species(n).transport.well_depth / cb.K_B_SI) for n in names}     # sigma (m), eps/k (K)


def b2_lj(T, sig, epk):
    def f(x):             # x = r/sigma
        u = 4.0 * epk / T * (x ** -12 - x ** -6)
        return (1.0 - np.exp(-np.minimum(u, 700.0))) * x * x
    val = quad(f, 0, 1.0, limit=200)[0] + quad(f, 1.0, 30.0, limit=400)[0]
    val += -(4.0 * epk / T) / (3.0 * 30.0 ** 3)                  # coda attrattiva oltre 30 sigma
    return 2.0 * np.pi * NA * sig ** 3 * val * 1e6              # cm3/mol


a4, b4 = cb.base_species(names)
pr = cb.EOS("pr", a4, b4, names=names)
lines, rows = [], []
hdr = f"{'specie':5s} {'T K':>6s} {'LJ proxy':>10s} {'vdW=CS':>10s} {'PR':>10s}   (B2 in cm3/mol)"
lines.append(hdr)
for i, n in enumerate(names):
    sig, epk = lj[n]
    for T in (300.0, 1000.0, 3000.0, 5000.0, 8000.0):
        bl = b2_lj(T, sig, epk)
        bv = (b4[i] - a4[i] / (cb.K_B_SI * T)) * NA * 1e6
        s, _, _ = pr._s(T)
        bp = (pr.b[i] - s[i] ** 2 / (cb.K_B_SI * T)) * NA * 1e6
        lines.append(f"{n:5s} {T:6.0f} {bl:10.1f} {bv:10.1f} {bp:10.1f}")
        rows.append(dict(species=n, T_K=T, B2_LJ=bl, B2_vdW_CS=bv, B2_PR=bp, b_vdW=b4[i] * NA * 1e6, b_PR=pr.b[i] * NA * 1e6))
txt = "\n".join(lines)
print(txt)
(BASE / "log").mkdir(exist_ok=True)
(BASE / "log" / "b2_check.txt").write_text(txt, encoding="utf-8")
with open(BASE / "data" / "b2_check.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
