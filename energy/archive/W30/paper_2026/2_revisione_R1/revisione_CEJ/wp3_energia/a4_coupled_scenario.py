"""Compito 4 (R2-7): quale numero spetta a ciascun trattamento chimico per lo scenario di riferimento (26.5 kHz, 1.2 atm, R0 4.5 um, 10 W/mL, 3500 mL^-1).
Ingressi (sola lettura): OLD/coupled_first_cycle.csv (frozen, rebound, coupled dopo 1,2,3,5,10 cicli; script coupled_first_cycle.py), OLD/coupled_all.csv (cinetica accoppiata a 5 cicli).
Uscita: data/scenario_by_treatment.csv e tabelle markdown.
Definizioni: eps = Iac/(nb f); E = eps/(n M).  La cinetica accoppiata accumula il prodotto nell'inventario della bolla: 'coupled c1' = prodotto del primo ciclo (gas fresco, confrontabile con frozen e
rebound, che partono da gas fresco); 'coupled c5' = contenuto dopo 5 cicli. Se la bolla trattenesse il prodotto, l'energia spesa in 5 cicli e' 5 eps (E_c5_5cycles = 5 eps/n_c5);
se il prodotto fosse allontanato tra un collasso e l'altro, ogni ciclo parte da gas fresco e vale c1."""
from wp3_common import KWH, M_CO2, M_H2, OLD, OUT, read_csv, write_csv

IAC, NB, F = 10.0, 3500.0, 26.5e3
eps = IAC / (NB * F)
rows = []
for r in read_csv(OLD / "coupled_first_cycle.csv"):
    M = M_CO2 if r["species"] == "CO" else M_H2
    E = lambda n: eps / (n * M * KWH)  # noqa: E731
    rows.append(dict(case=r["case"], product=r["species"], eps_J=eps,
                     n_frozen=r["frozen"], n_rebound=r["rebound"], n_coupled_c1=r["coupled_c1"], n_coupled_c5=r["coupled_c5"], n_coupled_c10=r["coupled_c10"],
                     E_frozen=E(r["frozen"]), E_rebound=E(r["rebound"]), E_coupled_c1=E(r["coupled_c1"]), E_coupled_c5_one_eps=E(r["coupled_c5"]),
                     E_coupled_c5_five_eps=5 * E(r["coupled_c5"]), E_coupled_c10_ten_eps=10 * E(r["coupled_c10"]),
                     ratio_c1_over_frozen=E(r["coupled_c1"]) / E(r["frozen"])))
write_csv(OUT / "scenario_by_treatment.csv", rows)
print("eps scenario = %.4g J  (E = eps/(n M); n in mol per bubble)\n" % eps)
print("| gas, prodotto | n frozen | n rebound | n coupled c1 | n coupled c5 | E frozen | E rebound | E coupled c1 | E coupled c5 (1 eps) | E coupled c5 (5 eps) |\n|---|---|---|---|---|---|---|---|---|---|")
for r in rows:
    print(f"| {r['case']}, {r['product']} | {r['n_frozen']:.3g} | {r['n_rebound']:.3g} | {r['n_coupled_c1']:.3g} | {r['n_coupled_c5']:.3g} | {r['E_frozen']:.4g} | {r['E_rebound']:.4g} | "
          f"{r['E_coupled_c1']:.4g} | {r['E_coupled_c5_one_eps']:.4g} | {r['E_coupled_c5_five_eps']:.4g} |")
# controllo contro coupled_all.csv (5 cicli, riferimento)
for r in read_csv(OLD / "coupled_all.csv"):
    if r["case"] == "A_Ar_y0p2" and r["mode"] == "gri":
        print(f"\nControllo coupled_all.csv, A_Ar_y0p2 (gri): CO a fine simulazione {r['CO_end']:.4g} mol (= coupled c5 di coupled_first_cycle.csv: {rows[0]['n_coupled_c5']:.4g}); picco CO {r['CO_max']:.4g}")
