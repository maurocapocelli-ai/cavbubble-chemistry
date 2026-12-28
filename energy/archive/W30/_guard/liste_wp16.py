"""Rigenera le liste di punti di WP16 (in origine scritte a mano) dalla nuova mappa WP12, con le stesse regole di rango: vdW per ciclo ranghi 1-30 e 31-70, ideale primi 23."""
import shutil
from pathlib import Path

import pandas as pd

W = Path(__file__).resolve().parents[1]
R = W / "paper_2026" / "2_revisione_R1" / "revisione_CEJ"
D = R / "wp16_B4_gilmore_pavimento" / "data"
m = pd.read_csv(R / "wp12_mappa_vdw" / "data" / "map_vdw_vs_ideal.csv")
print([c for c in m.columns if c.startswith(("Mach", "Wratio"))])
om = pd.read_csv(W / "_old" / R.relative_to(W) / "wp12_mappa_vdw" / "data" / "map_vdw_vs_ideal.csv")


def check_cols(name, cols):
    """quali colonne della mappa vecchia riproducono la lista vecchia"""
    p = pd.read_csv(W / "_old" / "liste_wp16" / name) if (W / "_old" / "liste_wp16" / name).exists() else pd.read_csv(D / name)
    x = p.merge(om, left_on=["f", "PA", "R0"], right_on=["f_kHz", "PA_atm", "R0_um"], how="left", suffixes=("", "_map"))
    for new, src in cols.items():
        s = src + "_map" if src + "_map" in x.columns else src
        err = ((x[new] - x[s]).abs() / x[s].abs()).max()
        assert err < 1e-9, (name, new, src, err)


V = {"E_km_wp12_V": "E_cyc_fz_V", "E_km_wp12_ideal": "E_cyc_fz_i", "Mach_wp12": "Mach_v", "Wr_wp12": "Wratio_v"}
I = {"E_km_wp12_ideal": "E_cyc_fz_i", "Mach_i": "Mach_i", "Wr_i": "Wratio_i"}
for name, cols, key, sel in (("points_co2_vdw.csv", V, "E_cyc_fz_V", slice(0, 30)), ("points_co2_vdw_ext.csv", V, "E_cyc_fz_V", slice(30, 70)),
                             ("points_co2_ideal.csv", I, "E_cyc_fz_i", slice(0, 23))):
    check_cols(name, cols)
    bak = W / "_old" / "liste_wp16" / name
    bak.parent.mkdir(parents=True, exist_ok=True)
    if not bak.exists():
        shutil.copy2(D / name, bak)
    d = m[m[key].notna()].sort_values(key, kind="stable").iloc[sel]
    out = pd.DataFrame({"f": d.f_kHz, "PA": d.PA_atm, "R0": d.R0_um, **{k: d[v] for k, v in cols.items()}})
    out.to_csv(D / name, index=False, na_rep="nan")
    print(name, len(out), f"E {out.iloc[:, 3].min():.4g}-{out.iloc[:, 3].max():.4g}")
for p in list(D.glob("g_*.csv")) + list(D.glob("compare_*.csv")):
    dst = W / "_old" / "wp16_primo_giro" / p.name
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.move(str(p), str(dst))
