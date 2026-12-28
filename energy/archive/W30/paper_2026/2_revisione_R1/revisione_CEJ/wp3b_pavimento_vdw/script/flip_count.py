"""Quanti punti con pavimento frozen < 30 kWh/kg (in almeno un trattamento) cambiano di piu' del 30% tra ideale e vdW; scrive data/flip_points.csv"""
import numpy as np
from wp3b_common import OUT, read_csv, write_csv
g = [r for r in read_csv(OUT / "compare_all_points.csv") if r["gas"] == "ArCO2_y0.2" and r["T_liquid"] == 300.0]
sel = [r for r in g if any(np.isfinite(r[c]) and r[c] < 30 for c in ("floor_cyc_fz_ideal", "floor_cyc_fz_vdw_V", "floor_cyc_fz_vdw_P"))]
rows = []
for r in sel:
    rows.append(dict(f_kHz=r["f_kHz"], PA_atm=r["PA_atm"], R0_um=r["R0_um"], ideal=r["floor_cyc_fz_ideal"], vdW_V=r["floor_cyc_fz_vdw_V"], vdW_P=r["floor_cyc_fz_vdw_P"], ratio_V=r["floor_cyc_fz_ratio_V"], ratio_P=r["floor_cyc_fz_ratio_P"],
                     Wspread_ideal=r["Wspread_ideal"], Wspread_vdw=r["Wspread_vdw"]))
write_csv(OUT / "flip_points.csv", rows)
rv = np.array([r["ratio_V"] for r in rows]); rp = np.array([r["ratio_P"] for r in rows])
print(f"punti con pavimento frozen < 30 in almeno un trattamento: {len(rows)}")
for lab, x in (("vdW(V)/ideale", rv), ("vdW(P)/ideale", rp)):
    ok = (x >= 0.7) & (x <= 1.3)
    print(f"{lab}: entro +-30%: {ok.sum()}/{len(x)}; entro +-15%: {((x >= 0.85) & (x <= 1.15)).sum()}/{len(x)}; mediana {np.median(x):.3f}; percentili 10/90: {np.percentile(x, 10):.2f}/{np.percentile(x, 90):.2f}")
print("fuori +-30% (V):", [(r["f_kHz"], r["PA_atm"], r["R0_um"], round(r["ideal"], 3), round(r["vdW_V"], 3), round(r["Wspread_ideal"], 2), round(r["Wspread_vdw"], 2)) for r in rows if not (0.7 <= r["ratio_V"] <= 1.3)])
print("fuori +-30% (P):", [(r["f_kHz"], r["PA_atm"], r["R0_um"], round(r["ideal"], 3), round(r["vdW_P"], 3)) for r in rows if not (0.7 <= r["ratio_P"] <= 1.3)])
