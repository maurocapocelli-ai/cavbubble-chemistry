import sys
from pathlib import Path
import numpy as np
REV = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REV / "wp12_mappa_vdw" / "script"))
from floor_data import E_cyc_vdw, load_vdw, load_ideal   # noqa
V, I = load_vdw(), load_ideal()
rows = []
for k, v in V.items():
    if k[0] != "ArCO2_y0.2" or k[1] != 0.2: continue
    i = I.get((0.2, k[2], k[3], k[4]), {})
    rows.append((k[2], k[3], k[4], E_cyc_vdw(v, "rb", "V"), E_cyc_vdw(v, "rb", "P"), i.get("E_cyc_rb", np.nan), E_cyc_vdw(v, "fz", "V"), v["W_ratio"], v["packing_max"]))
for name, j in (("rb vdW V", 3), ("rb vdW P", 4), ("rb ideale", 5)):
    s = sorted([r for r in rows if np.isfinite(r[j])], key=lambda r: r[j])[:8]
    print(name, len([r for r in rows if np.isfinite(r[j])]), "candidati")
    for r in s: print("  f %g PA %g R0 %g | rbV %.1f rbP %.1f rb_i %.1f fzV %.1f Wr %.2f phi %.2f" % r)
