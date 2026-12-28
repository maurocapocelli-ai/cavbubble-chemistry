"""WP17 blocco 4: varianti di y (0.05, 0.1, 0.2, 0.3, 0.4) del pavimento CO2->CO ai 12 punti migliori (frozen per ciclo, vdW V, y = 0.2, mappa completa): ideale (P) / vdW V / vdW P, frozen e rebound per ciclo.
Uscite: data/b6_rb_y_variants.csv, data/b6_rb_y_minima.csv, stdout -> data/b4_analysis_out.md."""
import numpy as np

from floor_data import E_cyc_vdw, load_ideal, load_vdw
from run_b6_rb_y import points
from wp17_common import write_csv

NAN = float("nan")
YS = (0.05, 0.1, 0.2)


def g(x):
    return f"{x:.3g}" if np.isfinite(x) else "-"


def main():
    V, I = load_vdw(), load_ideal()
    t = [dict(f_kHz=f, PA_atm=pa, R0_um=R) for f, pa, R in points()]
    for r in t:
        v0 = V.get(("ArCO2_y0.2", 0.2, float(r["f_kHz"]), float(r["PA_atm"]), float(R_ := r["R0_um"])))
        r["E_cyc_fz_V"] = E_cyc_vdw(v0, "fz", "V") if v0 else NAN
    rows = []
    for r0 in t:
        f, pa, R = r0["f_kHz"], r0["PA_atm"], r0["R0_um"]
        for y in YS:
            v = V.get((f"ArCO2_y{y:g}", y, float(f), float(pa), float(R)))
            i = I.get((round(y, 3), float(f), float(pa), float(R)), {})
            rec = dict(f_kHz=f, PA_atm=pa, R0_um=R, y=y, E_cyc_fz_i=i.get("E_cyc_fz", NAN), E_cyc_rb_i=i.get("E_cyc_rb", NAN))
            if v is not None:
                rec.update(Mach_v=v["max_Mach"], phi_v=v["packing_max"], Wratio_v=v["W_ratio"], Tmax_v=v["Tmax_K"])
                for m in ("fz", "rb"):
                    for d in ("V", "P"):
                        rec[f"E_cyc_{m}_{d}"] = E_cyc_vdw(v, m, d)
            else:
                for k in ("Mach_v", "phi_v", "Wratio_v", "Tmax_v", "E_cyc_fz_V", "E_cyc_fz_P", "E_cyc_rb_V", "E_cyc_rb_P"):
                    rec[k] = NAN
            rows.append(rec)
    write_csv(__import__("wp17_common").OUT / "b6_rb_y_variants.csv", rows)
    print("# WP17 blocco 6 - rebound per ciclo a y = 0.05, 0.1, 0.2 nei punti migliori per il rebound (per ciclo, kWh/kg di CO2)\n")
    print("Punti: " + "; ".join(f"{r['f_kHz']:g}/{r['PA_atm']:g}/{r['R0_um']:g} (y 0.2 V: {r['E_cyc_fz_V']:.3g})" for r in t) + "\n")
    for key, title in (("E_cyc_fz_V", "frozen, vdW V"), ("E_cyc_fz_P", "frozen, vdW P"), ("E_cyc_fz_i", "frozen, ideale"), ("E_cyc_rb_V", "rebound, vdW V"), ("E_cyc_rb_P", "rebound, vdW P"), ("E_cyc_rb_i", "rebound, ideale")):
        print(f"\n### {title}\n\n| f/PA/R0 | " + " | ".join(f"y = {y:g}" for y in YS) + " | y del minimo |\n|---|" + "---|" * (len(YS) + 1))
        for r0 in t:
            cells = [[x for x in rows if x["f_kHz"] == r0["f_kHz"] and x["PA_atm"] == r0["PA_atm"] and x["R0_um"] == r0["R0_um"] and x["y"] == y][0].get(key, NAN) for y in YS]
            fin = [(c, y) for c, y in zip(cells, YS) if np.isfinite(c)]
            ymin = min(fin)[1] if fin else float("nan")
            print(f"| {r0['f_kHz']:g}/{r0['PA_atm']:g}/{r0['R0_um']:g} | " + " | ".join(g(c) for c in cells) + f" | {ymin:g} |")
    mins = []
    print("\n### Minimo sui 12 punti per y\n\n| y | frozen i | frozen V | frozen P | rebound i | rebound V | rebound P |\n|---|---|---|---|---|---|---|")
    for y in YS:
        rec = dict(y=y)
        cells = []
        for key in ("E_cyc_fz_i", "E_cyc_fz_V", "E_cyc_fz_P", "E_cyc_rb_i", "E_cyc_rb_V", "E_cyc_rb_P"):
            s = [r for r in rows if r["y"] == y and np.isfinite(r.get(key, NAN))]
            if s:
                b = min(s, key=lambda r: r[key])
                rec[key], rec[key + "_at"] = b[key], f"{b['f_kHz']:g}/{b['PA_atm']:g}/{b['R0_um']:g}"
                cells.append(f"{b[key]:.3g} ({rec[key + '_at']}; n={len(s)})")
            else:
                cells.append("-")
        print(f"| {y:g} | " + " | ".join(cells) + " |")
        mins.append(rec)
    write_csv(__import__("wp17_common").OUT / "b6_rb_y_minima.csv", mins)
    # miglior y per punto (frozen V) e rapporto con y = 0.2
    print("\n### Rapporto E(y)/E(y = 0.2), frozen vdW V, mediana sui punti (e intervallo)\n")
    for y in YS:
        rr = []
        for r0 in t:
            a = [x for x in rows if x["f_kHz"] == r0["f_kHz"] and x["PA_atm"] == r0["PA_atm"] and x["R0_um"] == r0["R0_um"]]
            e2 = [x for x in a if x["y"] == 0.2][0]["E_cyc_fz_V"]
            ey = [x for x in a if x["y"] == y][0]["E_cyc_fz_V"]
            if np.isfinite(e2) and np.isfinite(ey):
                rr.append(ey / e2)
        if rr:
            print(f"- y = {y:g}: mediana {np.median(rr):.3g} ({min(rr):.3g}-{max(rr):.3g}; n = {len(rr)})")


if __name__ == "__main__":
    main()
