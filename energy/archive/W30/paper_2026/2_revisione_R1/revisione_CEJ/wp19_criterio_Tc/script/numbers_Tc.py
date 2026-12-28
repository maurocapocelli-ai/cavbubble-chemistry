"""WP19: numeri del testo ricalcolati con il criterio Tc >= 3000 K (e confronto con Tmax), 6 raggi 3-10 um come nella Fig. 10a sottomessa. Stampa su stdout."""
import copy
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "wp18b_stabilita_fig9b_10b" / "script"))
from stab_common import IAC0, NB, OLD_R, flag_active, load_cases  # noqa: E402

FS = (20.0, 26.5, 30.0, 40.0, 50.0, 60.0, 80.0, 100.0, 150.0, 200.0, 250.0, 300.0)
PAS = (1.2, 1.5, 2.0, 2.5, 3.2)
BIG = 1e8
cs0 = load_cases()


def cells(cs, m, gas, pa_list=PAS, key="E_coh"):
    out = {}
    for pa in pa_list:
        for f in FS:
            a = [c for c in cs if c["model"] == m and c["gas"] == gas and c["PA"] == pa and c["f"] == f and c["R0"] in OLD_R and c["active"]]
            if len(a) >= 3:
                out[(pa, f)] = (float(np.median([c[key] for c in a])), len(a))
    return out


for crit in ("Tmax", "Tc"):
    cs = flag_active(copy.deepcopy(cs0), 3000.0, 3000.0, crit)
    print(f"\n===== criterio {crit} >= 3000 K, 6 raggi =====")
    for m in ("ideal", "vdW_V", "vdW_P"):
        act = [c for c in cs if c["model"] == m and c["gas"] == "Ar" and c["R0"] in OLD_R and c["active"]]
        capf = sum(c["W"] > IAC0 / (NB * c["f"] * 1e3) for c in act)
        caps = sum(bool(c["capped_scaled"]) for c in act)
        mach = sum(c["Mach"] > 1 for c in act)
        Z = cells(cs, m, "Ar")
        print(f"{m}: nuclei attivi Ar {len(act)}; tetto violato a Iac fisso {capf} ({100 * capf / len(act):.0f}%), con Iac~PA^2 {caps} ({100 * caps / len(act):.0f}%); Mach>1 {mach} ({100 * mach / len(act):.0f}%); celle valide {len(Z)}")
    zi = cells(cs, "ideal", "Ar")
    for m in ("vdW_V", "vdW_P"):
        zv = cells(cs, m, "Ar")
        r = np.array([zv[k][0] / zi[k][0] for k in zv if k in zi and zv[k][0] < BIG and zi[k][0] < BIG])
        print(f"rapporto {m}/ideale (celle con valori < 1e8): n {len(r)}; min {r.min():.2f}, 10% {np.percentile(r, 10):.2f}, mediana {np.median(r):.2f}, 90% {np.percentile(r, 90):.2f}, max {r.max():.2f}")
    for g in ("N2", "CO2rich"):
        for m in ("ideal", "vdW_V", "vdW_P"):
            zg, za = cells(cs, m, g, (2.0,)), cells(cs, m, "Ar", (2.0,))
            out = [(f, zg[(2.0, f)][0] / za[(2.0, f)][0], zg[(2.0, f)][1]) for f in FS if (2.0, f) in zg and (2.0, f) in za]
            if out:
                xs = [x for _, x, _ in out]
                print(f"{g}/Ar {m}: {len(out)} frequenze; intervallo {min(xs):.3g}-{max(xs):.3g}; " + " ".join(f"{f:g}:{x:.3g}(n{n})" for f, x, n in out))
            else:
                print(f"{g}/Ar {m}: nessuna frequenza con >= 3 nuclei attivi")
