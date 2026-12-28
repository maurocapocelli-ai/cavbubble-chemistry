import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import cavbubble_eos as cb

for name, comp in cb.REF_CASES.items():
    for eos in ("ideal", "vdw", "cs", "pr"):
        t0 = time.time()
        try:
            r = cb.Bubble(comp, 4.5e-6, f_kHz=26.5, PA_atm=1.2, T_liquid=300.0, eos=eos).solve(n_cycles=5)
            cf = cb.collapse_flags(r)
            print(f"{name:18s} {eos:6s} status {r.status} Tmax {r.T.max():7.0f} Pmax {r.P.max()/1e9:6.2f} Rmin {cf['Rmin_um']:.3f} rho {cf['rho_min_kgm3']:7.0f} phi {cf['packing_max']:.2f} "
                  f"eosfrac {cf.get('eosfrac_max', float('nan')):.2f} Mach {cf['mach_max']:.2f} nvf {r.n_vfloor} nonphys {cf['nonphysical']}  [{time.time()-t0:.1f}s]", flush=True)
        except Exception as e:
            print(name, eos, "ERR", repr(e)[:200], flush=True)
