"""Compito 6 (R2-m12): effetto sul riferimento della catena CCU (supplementary Tab. S11) se il calore e' pesato rispetto all'elettricita'.
Usa le costanti di paper_2026/ccu_chain.py (sola lettura). I pesi sono SCENARI, non dati: (i) 1 (Tab. S11 attuale), (ii) fattore uniforme 0.4 / 0.3 / 0.2,
(iii) fattore di Carnot 1 - T0/T con T0 = 298.15 K e T = 393 K (vapore al ribollitore MEA, ~120 C) per la rigenerazione e T = 873 K (RWGS a 600 C) per il calore di reazione.
Scrive data/ccu_weights.csv e stampa le tabelle. Inoltre: lavoro minimo di separazione ideale di CO da una miscela (nessun dato misurato: formula termodinamica)."""
import math
import sys

from wp3_common import OUT, PAPER, write_csv

sys.path.insert(0, str(PAPER))
import ccu_chain as C  # noqa: E402

T0 = 298.15
carnot = lambda T: 1 - T0 / T  # noqa: E731
# componenti (kWh/kg CO2), min | pratico basso | pratico alto ; calore vs elettricita'
H2_PR = [C.H2_PER_CO2 * x for x in C.H2_PRACT]               # 2.29, 3.80 (elettricita')
parts = {
    "min": dict(heat_reg=C.REG_MIN, heat_rwgs=0.0, el_comp=C.COMP_MIN, el_h2=C.CONV_MIN),
    "pract_lo": dict(heat_reg=C.REG_PRACT[0], heat_rwgs=C.RWGS_H, el_comp=C.COMP_PRACT[0], el_h2=H2_PR[0]),
    "pract_hi": dict(heat_reg=C.REG_PRACT[1], heat_rwgs=C.RWGS_H, el_comp=C.COMP_PRACT[1], el_h2=H2_PR[1]),
}
scen = {
    "w=1 (Tab. S11, unweighted)": (1.0, 1.0),
    "w=0.4 (both heats)": (0.4, 0.4),
    "w=0.3 (both heats)": (0.3, 0.3),
    "w=0.2 (both heats)": (0.2, 0.2),
    "Carnot: MEA reboiler 393 K -> %.2f; RWGS 873 K -> %.2f" % (carnot(393.0), carnot(873.0)): (carnot(393.0), carnot(873.0)),
    "Carnot: MEA 393 K, RWGS at 1073 K -> %.2f" % carnot(1073.0): (carnot(393.0), carnot(1073.0)),
}
rows = []
for name, (wr, ww) in scen.items():
    r = dict(scenario=name, w_regeneration=wr, w_rwgs=ww)
    for k, p in parts.items():
        r[k] = wr * p["heat_reg"] + ww * p["heat_rwgs"] + p["el_comp"] + p["el_h2"]
    r["heat_share_min_%"] = 100 * (C.REG_MIN) / (C.REG_MIN + C.COMP_MIN + C.CONV_MIN)
    r["heat_share_pract_hi_%"] = 100 * (parts["pract_hi"]["heat_reg"] + parts["pract_hi"]["heat_rwgs"]) / (sum(parts["pract_hi"].values()))
    rows.append(r)
write_csv(OUT / "ccu_weights.csv", rows)
print("### Tabella 6 - catena CCU (kWh/kg CO2) con calore pesato (scenari)\n")
print("| scenario | minimo | pratico basso | pratico alto |\n|---|---|---|---|")
for r in rows:
    print(f"| {r['scenario']} | {r['min']:.2f} | {r['pract_lo']:.2f} | {r['pract_hi']:.2f} |")
tot = {k: sum(p.values()) for k, p in parts.items()}
print(f"\nVerifica: somma non pesata min {tot['min']:.3f}, pratico {tot['pract_lo']:.3f}-{tot['pract_hi']:.3f} (Tab. S11: 2.4 / 3.6-5.3). "
      f"Quota di calore: minimo {100 * C.REG_MIN / tot['min']:.0f}%, pratico alto {rows[0]['heat_share_pract_hi_%']:.0f}%.")
print("Componenti: calore regen. min %.2f, pratico %.2f-%.2f; calore RWGS (pratico) %.2f; elettricita': compressione %.3f/%.3f-%.3f, H2 %.2f/%.2f-%.2f" % (
    C.REG_MIN, *C.REG_PRACT, C.RWGS_H, C.COMP_MIN, *C.COMP_PRACT, C.CONV_MIN, *H2_PR))
# elettricita' pura (calore a peso 0, 'solo lavoro'): limite inferiore dell'effetto
print("Limite w=0 (solo elettricita'): min %.2f, pratico %.2f-%.2f" % (parts["min"]["el_comp"] + parts["min"]["el_h2"], parts["pract_lo"]["el_comp"] + parts["pract_lo"]["el_h2"],
                                                           parts["pract_hi"]["el_comp"] + parts["pract_hi"]["el_h2"]))
# separazione ideale: lavoro minimo per separare CO (frazione molare x) dal resto del gas, per kg di CO2 convertita (1 mol CO per mol CO2)
R, T = 8.314, 298.15
print("\n### Separazione ideale del CO da una miscela gassosa (lavoro minimo reversibile, isotermo a 298 K; non e' un costo pratico)\n")
print("| x(CO) nella miscela | W_min kJ/mol CO | kWh/kg CO2 |\n|---|---|---|")
sep = []
for x in (1e-4, 1e-3, 1e-2, 0.1, 0.3):
    w = R * T * (-math.log(x) - (1 - x) / x * math.log(1 - x))
    sep.append(dict(x_CO=x, W_kJ_per_mol=w / 1e3, kWh_per_kg_CO2=w / C.M_CO2 / C.KWH))
    print(f"| {x:g} | {w / 1e3:.1f} | {w / C.M_CO2 / C.KWH:.3f} |")
write_csv(OUT / "ideal_separation_CO.csv", sep)
