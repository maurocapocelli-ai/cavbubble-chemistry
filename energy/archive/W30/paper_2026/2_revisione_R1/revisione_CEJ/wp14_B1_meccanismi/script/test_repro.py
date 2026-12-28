"""Verifica 1: riproduzione dei numeri WP12 (GRI-Mech, un punto) con la copia del codice di WP14.
Verifica 2: riproduzione di Tab. S18 (WP5: caso Ar y=0.2, 26.5 kHz, 1.2 atm, R0 4.5 um) con la chimica patchata: frozen/rebound, 4 meccanismi."""
import sys
import numpy as np
from wp14_common import *   # noqa
from wp14_common import MECHS, REV, OUT, run_point
from cavbubble import post_collapse

if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "both"
    if which in ("wp12", "both"):
        job = dict(tag="repro|vdw|150|1.5|6", gas="CO2", y=0.2, eos="vdw", f=150.0, PA=1.5, R0=6.0, dens=("V", "P"), mechs=("gri30",), modes=("frozen",))
        rows = run_point(job)
        for r in rows:
            print(r["dens"], r["cycle"], r.get("n_CO"), r.get("error"))
    if which in ("wp5", "both"):
        p = np.load(REV / "wp5_meccanismi" / "results" / "traj" / "ref_Ar.npy")
        for mech in ("gri30", "gri30_highT", "usc2", "aramco3_C0C1"):
            for mode in ("frozen", "replay"):
                try:
                    x = post_collapse(p, mode, f_Hz=26500.0, mech=MECHS[mech])
                    print(mech, mode, x["mol_CO"], x["mol_H2"], flush=True)
                except Exception as e:
                    print(mech, mode, "ERR", e, flush=True)
