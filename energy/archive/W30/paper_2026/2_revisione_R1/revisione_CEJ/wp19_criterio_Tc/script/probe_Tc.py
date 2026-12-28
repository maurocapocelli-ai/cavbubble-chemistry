"""WP19 sonda: effetto del criterio di attivazione Tmax (8 cicli) contro Tc (collasso che da' la resa) sui picchi di Fig. 9b/10b e sul minimo di Fig. 10a.
Usa solo i run gia' calcolati (wp12, wp18b). Nessuna nuova simulazione."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "wp18b_stabilita_fig9b_10b" / "script"))
from stab_common import ALL_R, F_ALL, OLD_R, flag_active, load_cases, select, stats  # noqa: E402

cs0 = load_cases()
FS = (20.0, 26.5, 30.0, 40.0, 50.0, 60.0, 80.0, 100.0, 150.0, 200.0, 250.0, 300.0)
PAS = (1.2, 1.5, 2.0, 2.5, 3.2)


def grid(crit, radii, key="E_coh", thr=3000.0):
    import copy
    cs = flag_active(copy.deepcopy(cs0), thr, thr, crit)
    out = {}
    for m in ("ideal", "vdW_V", "vdW_P"):
        Z = {}
        for pa in PAS:
            for f in FS:
                a = select(cs, m, "Ar", pa, f, radii)
                if len(a) >= 3:
                    Z[(pa, f)] = (float(np.median([c[key] for c in a])), len(a))
        out[m] = Z
    return cs, out


for crit in ("Tmax", "Tc"):
    for lab, radii in (("6 raggi", OLD_R), ("14 raggi", ALL_R)):
        cs, g = grid(crit, radii)
        print(f"\n=== Fig.10a E_coh, criterio {crit}, {lab}")
        for m, Z in g.items():
            if not Z:
                continue
            (k, v) = min(Z.items(), key=lambda t: t[1][0])
            vals = sorted(Z.values())
            print(f"  {m:6s}: celle valide {len(Z):2d}; minimo {v[0]:6.1f} kWh/kg a PA {k[0]}, f {k[1]:g} (n {v[1]})")
        # 10b: 2 atm
        for gas in ("Ar", "N2"):
            print(f"  [{gas}, 2 atm, vdW_V] f: mediana (n) [loo]")
            row = []
            for f in FS:
                a = select(cs, "vdW_V", gas, 2.0, f, radii)
                if len(a) >= 3:
                    s = stats([c["E_coh"] for c in a])
                    row.append(f"{f:g}: {s['median']:.3g} ({s['n']}) [{s['loo_lo']:.2g}-{s['loo_hi']:.2g}]")
            print("   " + "; ".join(row))
        print("  [Ar, 1.2 atm, E_fixed, vdW_V]")
        row = []
        for f in FS:
            a = select(cs, "vdW_V", "Ar", 1.2, f, radii)
            if len(a) >= 3:
                s = stats([c["E_fixed"] for c in a])
                row.append(f"{f:g}: {s['median']:.3g} ({s['n']}) [{s['loo_lo']:.2g}-{s['loo_hi']:.2g}]")
        print("   " + "; ".join(row))
