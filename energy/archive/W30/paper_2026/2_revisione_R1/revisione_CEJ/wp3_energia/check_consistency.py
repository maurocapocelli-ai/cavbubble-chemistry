"""Controllo di riproducibilita': confronta i casi della griglia del pavimento (data/floor_co2.csv, data/floor_h2.csv) con i dati storici (OLD/pop_map.csv per Ar-CO2 y=0.2,
OLD/val_V5_chem.csv per H2 a 140 kHz non confrontabile: T diversa) nei punti in comune; confronta anche data/s10.csv con OLD/new_ac_table.csv (R0 = 4.5 um, frozen e rebound).
Stampa lo scarto relativo massimo/mediano di W (solo storico pop_map), CO frozen e CO rebound."""
import numpy as np

from wp3_common import OLD, OUT, read_csv


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def main():
    old = {(r["f_kHz"], round(r["PA_atm"], 3), r["R0_um"]): r for r in read_csv(OLD / "pop_map.csv") if r["tag"] == "M_Ar_y0.2"}
    new = [r for r in read_csv(OUT / "floor_co2.csv") if not r.get("error")]
    dW, dCO, dRB = [], [], []
    bad = []
    for r in new:
        o = old.get((r["f_kHz"], round(r["PA_atm"], 3), r["R0_um"]))
        if o is None or not isinstance(r.get("W_J"), float):
            continue
        dW.append(rel(r["W_J"], o["W_J"]))
        if isinstance(r.get("CO_fz"), float) and o["CO_fz"] > 1e-25:
            dCO.append(rel(r["CO_fz"], o["CO_fz"]))
            if dCO[-1] > 1e-3:
                bad.append((r["f_kHz"], r["PA_atm"], r["R0_um"], r["CO_fz"], o["CO_fz"]))
        if isinstance(r.get("CO_rb"), float) and o["CO_rb"] > 1e-25:
            dRB.append(rel(r["CO_rb"], o["CO_rb"]))
    print(f"floor_co2 vs pop_map: {len(dW)} punti comuni; W: mediana {np.median(dW):.2e}, max {np.max(dW):.2e}; CO frozen: mediana {np.median(dCO):.2e}, max {np.max(dCO):.2e}; CO rebound: mediana {np.median(dRB):.2e}, max {np.max(dRB):.2e}")
    for b in bad[:10]:
        print("  scarto > 1e-3:", b)
    oldac = {(r["regime"], r["f_kHz"], round(r["PA_atm"], 3), r["mode"]): r for r in read_csv(OLD / "new_ac_table.csv") if not r["case"].startswith("Authier")}
    d1, d2 = [], []
    for r in read_csv(OUT / "s10.csv"):
        if r.get("error") or not isinstance(r.get("CO_fz"), float):
            continue
        g = r["tag"].split("|")[0]
        o = oldac.get((g, r["f_kHz"], round(r["PA_atm"], 3), "frozen"))
        if o and o["mol_CO"] > 1e-25:
            d1.append(rel(r["CO_fz"], o["mol_CO"]))
        o = oldac.get((g, r["f_kHz"], round(r["PA_atm"], 3), "replay"))
        if o and o["mol_CO"] > 1e-25 and isinstance(r.get("CO_rb"), float):
            d2.append(rel(r["CO_rb"], o["mol_CO"]))
    if d1:
        print(f"s10 vs new_ac_table: {len(d1)} punti; CO frozen: mediana {np.median(d1):.2e}, max {np.max(d1):.2e}; rebound: mediana {np.median(d2):.2e}, max {np.max(d2):.2e}")


if __name__ == "__main__":
    main()
