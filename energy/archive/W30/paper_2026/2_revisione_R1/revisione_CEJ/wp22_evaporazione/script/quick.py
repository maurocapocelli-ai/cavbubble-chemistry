import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import cavbubble_evap as cb

P_ATM = cb.P_ATM
def hen(y, **kw):
    return cb.Bubble(cb.mix(y), 5e-6, f_kHz=300, PA_atm=3.22e5 / P_ATM, T_liquid=293.15, **kw)

for kw in (dict(beta=1.0), dict(vapour="hks", alpha_m=0.04), dict(vapour="hks", alpha_m=0.3), dict(vapour="hks", alpha_m=1.0),
           dict(vapour="hksd", alpha_m=0.04), dict(vapour="hksd", alpha_m=1.0)):
    t0 = time.time()
    r = hen(0.2, **kw).solve(n_cycles=5)
    i = int(np.argmin(r.R))
    xw = r.N[2, i] / r.N[:, i].sum()
    print(kw, f"Tmax {r.T.max():.0f} Pmax {r.P.max()/1e9:.2f} Rmin {r.R.min()*1e6:.3f} x_w(min) {xw:.3f} status {r.status} [{time.time()-t0:.1f}s]", flush=True)
