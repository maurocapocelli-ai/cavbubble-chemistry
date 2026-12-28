"""Riferimento per il CO2 delle Figg. 14 e 15: catena CCU integrata per kg di CO2 convertito a CO = rigenerazione del solvente + compressione + idrogenazione (RWGS) con H2 da elettrolisi.
Tutti i valori in kWh per kg di CO2 (calore e lavoro sommati senza pesi). Valori e fonti: verifica_fonti/J_catena_CCU_valori.md. Uso: import ccu_chain as C; C.MIN, C.PRACT_LO, C.PRACT_HI."""
import math

M_CO2 = 44.01e-3        # kg/mol
M_H2 = 2.016e-3
KWH = 3.6e6
R, T = 8.314, 298.15

# rigenerazione del solvente (MEA 30 wt%)
REG_MIN = 83.5e3 / M_CO2 / KWH                       # calore di assorbimento/desorbimento 82-85 kJ/mol CO2 (J_catena_CCU_valori.md)
REG_PRACT = (3.5e9 / 1e3 / KWH, 4.2e9 / 1e3 / KWH)   # 3.5-4.2 GJ/t CO2: Li 2014 3.52, SINTEF 3.6, Luis 2016 [31] 4.2 (tipico MEA 30 wt%)
# compressione dallo stripper (1.5 bar) a 30 bar
P_RATIO = 30 / 1.5
COMP_MIN = R * T * math.log(P_RATIO) / M_CO2 / KWH   # lavoro isotermo reversibile
COMP_PRACT = (0.061, 0.073)                          # 61-73 kWh/t: multistadio con raffreddamento intermedio, eta 0.75-0.85 (calcolo con equazione di Peng-Robinson, J_catena_CCU_valori.md)
# idrogenazione a CO (RWGS: 1 mol H2 per mol CO2) con H2 da elettrolisi
H2_PER_CO2 = M_H2 / M_CO2                            # 0.0458 kg H2 per kg CO2
H2_MIN, H2_PRACT = 39.4, (50.0, 83.0)                # kWh/kg H2: entalpia (HHV); IRENA 2020, Tab. 6, sistema (alcalino 50-78, PEM 50-83)
RWGS_H = 41.2e3 / M_CO2 / KWH                        # CO2 + H2 -> CO + H2O(g), +41.2 kJ/mol

CONV_MIN = H2_PER_CO2 * H2_MIN                       # = 1.80: coincide con l'entalpia di CO2 -> CO + 1/2 O2 (1.79) perche' il calore di condensazione dell'acqua compensa il RWGS
MIN = REG_MIN + COMP_MIN + CONV_MIN
PRACT_LO = REG_PRACT[0] + COMP_PRACT[0] + H2_PER_CO2 * H2_PRACT[0] + RWGS_H
PRACT_HI = REG_PRACT[1] + COMP_PRACT[1] + H2_PER_CO2 * H2_PRACT[1] + RWGS_H

if __name__ == "__main__":
    print(f"regenerazione  min {REG_MIN:.2f}  pratico {REG_PRACT[0]:.2f}-{REG_PRACT[1]:.2f}")
    print(f"compressione   min {COMP_MIN:.3f}  pratico {COMP_PRACT[0]:.2f}-{COMP_PRACT[1]:.2f}")
    print(f"idrogeno       min {CONV_MIN:.2f}  pratico {H2_PER_CO2 * H2_PRACT[0]:.2f}-{H2_PER_CO2 * H2_PRACT[1]:.2f}  (+RWGS {RWGS_H:.2f})")
    print(f"TOTALE         min {MIN:.2f}  pratico {PRACT_LO:.2f}-{PRACT_HI:.2f} kWh/kg CO2")
    sc = 3500 * 323
    print(f"densita' per raggiungere: min {sc / MIN:.2e} ({sc / MIN / 3500:.0f}x)  pratico {sc / PRACT_HI:.2e}-{sc / PRACT_LO:.2e} ({sc / PRACT_HI / 3500:.0f}-{sc / PRACT_LO / 3500:.0f}x)")
    for fl in (35, 27, 43):
        print(f"pavimento {fl}: {fl / MIN:.1f}x min, {fl / PRACT_HI:.1f}-{fl / PRACT_LO:.1f}x pratico")
