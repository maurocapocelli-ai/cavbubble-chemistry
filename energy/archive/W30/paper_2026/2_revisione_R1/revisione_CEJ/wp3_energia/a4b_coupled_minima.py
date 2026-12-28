"""Compito 2/4: cinetica accoppiata nei punti di minimo del pavimento (data/coupled_minima.csv da run_coupled.py).
Rapporti n_frozen/n_c1 e n_rebound/n_c1 (c1 = prodotto dopo il primo ciclo accoppiato, gas fresco); E_floor,coupled = E_floor(frozen) x n_frozen/n_c1 e relativa nota.
Attenzione: il primo ciclo parte dal nucleo all'equilibrio (transitorio): quando n_c1 << n_frozen il collasso piu' forte dei 5 cicli non e' nel primo ciclo e il rapporto non e' un
fattore di trattamento chimico ma un effetto di transitorio; in tal caso si riporta anche c5 (contenuto dopo 5 cicli).
Scrive data/coupled_minima_table.csv e stampa la tabella."""
import numpy as np

from wp3_common import KWH, M_CO2, M_H2, OUT, read_csv, write_csv

rows, out = read_csv(OUT / "coupled_minima.csv"), []
ref = {}
print("| caso | f kHz | PA atm | R0 um | y | prodotto | n frozen | n rebound | n c1 | n c2 | n c3 | n c5 | fz/c1 | rb/c1 | fz/c5 |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
for r in rows:
    if r.get("error"):
        continue
    h2 = r["y_CO2"] == 0
    sp = "H2" if h2 else "CO"
    g = lambda k: r.get(f"{sp}_{k}")  # noqa: E731
    fz, rb = r[f"{sp}_frozen"], r[f"{sp}_rebound"]
    c = {k: r[f"{sp}_c{k}"] for k in (1, 2, 3, 5)}
    rec = dict(label=r["label"], f_kHz=r["f_kHz"], PA_atm=r["PA_atm"], R0_um=r["R0_um"], y_CO2=r["y_CO2"], product=sp, n_frozen=fz, n_rebound=rb, n_c1=c[1], n_c2=c[2], n_c3=c[3], n_c5=c[5],
               fz_over_c1=fz / c[1] if c[1] > 0 else np.nan, rb_over_c1=rb / c[1] if c[1] > 0 else np.nan, fz_over_c5=fz / c[5] if c[5] > 0 else np.nan)
    out.append(rec)
    print(f"| {r['label']} | {r['f_kHz']:g} | {r['PA_atm']:g} | {r['R0_um']:g} | {r['y_CO2']:g} | {sp} | {fz:.3g} | {rb:.3g} | {c[1]:.3g} | {c[2]:.3g} | {c[3]:.3g} | {c[5]:.3g} | {rec['fz_over_c1']:.3g} | {rec['rb_over_c1']:.3g} | {rec['fz_over_c5']:.3g} |")
write_csv(OUT / "coupled_minima_table.csv", out)
