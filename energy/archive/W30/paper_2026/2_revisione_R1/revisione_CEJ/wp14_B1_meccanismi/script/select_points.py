"""WP14: selezione dei punti (sola lettura dei dati WP12). Scrive data/points_selected.csv e stampa le liste."""
import sys, os
from pathlib import Path
import numpy as np
REV = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REV / "wp12_mappa_vdw" / "script"))
from floor_data import E_cyc_vdw, load_vdw, load_ideal          # noqa: E402
from wp12_common import read_csv, write_csv, M_H2, KWH            # noqa: E402

OUTD = Path(__file__).resolve().parents[1] / "data"

def main():
    V, I = load_vdw(), load_ideal()
    rows = []
    for k, v in V.items():
        if k[0] != "ArCO2_y0.2" or k[1] != 0.2:
            continue
        e = E_cyc_vdw(v, "fz", "V"); eP = E_cyc_vdw(v, "fz", "P"); rb = E_cyc_vdw(v, "rb", "V")
        i = I.get((0.2, k[2], k[3], k[4]), {})
        rows.append(dict(f=k[2], PA=k[3], R0=k[4], E_V=e, E_P=eP, E_rbV=rb, E_i=i.get("E_cyc_fz", np.nan), Mach=v["max_Mach"], phi=v["packing_max"], Wr=v["W_ratio"]))
    ok = sorted([r for r in rows if np.isfinite(r["E_V"])], key=lambda r: r["E_V"])
    print("vdW V frozen per ciclo, 15 migliori:")
    for r in ok[:15]:
        print({k: (round(x, 3) if isinstance(x, float) else x) for k, x in r.items()})
    okp = sorted([r for r in rows if np.isfinite(r["E_P"])], key=lambda r: r["E_P"])
    print("vdW P 6 migliori:")
    for r in okp[:6]:
        print({k: (round(x, 3) if isinstance(x, float) else x) for k, x in r.items()})
    oki = sorted([r for r in rows if np.isfinite(r["E_i"])], key=lambda r: r["E_i"])
    print("ideale 8 migliori:")
    for r in oki[:8]:
        print({k: (round(x, 3) if isinstance(x, float) else x) for k, x in r.items()})
    # H2
    hv = {}
    for nm in ("h2_vdw.csv",):
        for r in read_csv(REV / "wp12_mappa_vdw" / "data" / nm):
            hv[(r["f_kHz"], r["PA_atm"], r["R0_um"])] = r
    hm = read_csv(REV / "wp12_mappa_vdw" / "data" / "h2_map_vdw_vs_ideal.csv")
    hm = [r for r in hm if isinstance(r.get("E_cyc_fz_V"), float) and np.isfinite(r["E_cyc_fz_V"])]
    hm.sort(key=lambda r: r["E_cyc_fz_V"])
    print("H2 vdW V per ciclo, 12 migliori:")
    for r in hm[:12]:
        print({k: (round(x, 3) if isinstance(x, float) else x) for k, x in r.items() if k in ("f_kHz","PA_atm","R0_um","E_cyc_fz_V","E_cyc_fz_P","E_cyc_fz_i","E_cyc_rb_V","Mach_v","phi_v","Wr_v")})
    hi = sorted([r for r in read_csv(REV / "wp12_mappa_vdw" / "data" / "h2_map_vdw_vs_ideal.csv") if isinstance(r.get("E_cyc_fz_i"), float) and np.isfinite(r["E_cyc_fz_i"])], key=lambda r: r["E_cyc_fz_i"])
    print("H2 ideale 6 migliori:")
    for r in hi[:6]:
        print({k: (round(x, 3) if isinstance(x, float) else x) for k, x in r.items() if k in ("f_kHz","PA_atm","R0_um","E_cyc_fz_V","E_cyc_fz_i","Mach_v","phi_v","Wr_v")})

if __name__ == "__main__":
    main()
