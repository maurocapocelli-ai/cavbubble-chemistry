"""WP10 diagnostica: perche' a 300 kHz (Mach 0.3-0.5) Gilmore sposta il collasso di ~100 ns e W del 10%?
Confronta, per la bolla 300 kHz, 2 atm, R0 6 um, Ar-CO2 y = 0.1 (ideale), 6 cicli: km, gilmore, gilmore_full, gilmore con B per c0 = 1481 m/s
(e le versioni 'full'). Scrive data/diag_300khz.csv."""
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "codice"))
import cavbubble.dynamics as dyn
from cavbubble import Bubble
from run_g import B_EFF_1481
from wp10_floor import ar_co2

OUT = HERE.parent / "data"
f, PA, R0 = 300.0, 2.0, 6e-6
per = 1 / (f * 1e3)
rows = []
variants = [("km", dict(liq="km")), ("gilmore", dict(liq="gilmore")), ("gilmore_full", dict(liq="gilmore_full")),
            ("gilmore_B1481", dict(liq="gilmore", tait=(7.15, B_EFF_1481))), ("gilmore_full_B1481", dict(liq="gilmore_full", tait=(7.15, B_EFF_1481)))]
for name, kw in variants:
    b = Bubble(ar_co2(0.1), R0, f_kHz=f, PA_atm=PA, eos="ideal", **kw)
    r = b.solve(n_cycles=6)
    ic = int(np.argmin(r.R))
    k = 4
    m = (r.t >= k * per) & (r.t < (k + 1) * per)
    ii = np.where(m)[0]
    jmax = ii[np.argmax(r.R[ii])]
    jmin = ii[np.argmin(r.R[ii])]
    V = 4 / 3 * np.pi * r.R[m] ** 3
    Pi = b.forcing(r.t[m])
    W = abs(np.sum(0.5 * (Pi[1:] + Pi[:-1]) * np.diff(V)) - 101325.0 * (V[-1] - V[0]))
    rows.append(dict(variant=name, Rmax_um_cycle5=r.R[jmax] * 1e6, t_Rmax_ns_cycle5=(r.t[jmax] - k * per) * 1e9, t_Rmin_ns_cycle5=(r.t[jmin] - k * per) * 1e9, Rmin_um_cycle5=r.R[jmin] * 1e6,
                     Tmax_cycle5=r.T[ii].max(), W5_J=W, mach_CL=r.mach().max()))
    print(rows[-1], flush=True)
with open(OUT / "diag_300khz.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
