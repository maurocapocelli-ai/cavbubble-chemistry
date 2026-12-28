"""Pavimento 'naive' (W medio / resa del collasso piu' forte, come run_grid/Tab. S15 di WP3) ai punti chiave, ideale e vdW(V)/(P). Scrive data/naive_key_points.csv"""
import numpy as np
from wp3b_common import OUT, read_csv, write_csv
rows = [r for r in read_csv(OUT / "compare_all_points.csv") if r["label"][:2] in ("a:", "b:", "c:", "d:")]
out = []
print("| punto | naive fz ideale | vdW(V) | vdW(P) | naive rb ideale | vdW(V) | vdW(P) | per ciclo fz ideale | vdW(V) | vdW(P) |\n|---|---|---|---|---|---|---|---|---|---|")
f = lambda x: "-" if not np.isfinite(x) else f"{x:.3g}"
for r in rows:
    out.append(dict(label=r["label"], gas=r["gas"], f_kHz=r["f_kHz"], PA_atm=r["PA_atm"], R0_um=r["R0_um"], **{k: r[k] for k in r if k.startswith("floor_naive")}))
    print(f"| {r['label']} ({r['f_kHz']:g} kHz, {r['PA_atm']:.4g} atm, R0 {r['R0_um']:g}) | {f(r['floor_naive_fz_ideal'])} | {f(r['floor_naive_fz_vdw_V'])} | {f(r['floor_naive_fz_vdw_P'])} | {f(r['floor_naive_rb_ideal'])} | {f(r['floor_naive_rb_vdw_V'])} | {f(r['floor_naive_rb_vdw_P'])} | {f(r['floor_cyc_fz_ideal'])} | {f(r['floor_cyc_fz_vdw_V'])} | {f(r['floor_cyc_fz_vdw_P'])} |")
write_csv(OUT / "naive_key_points.csv", out)
