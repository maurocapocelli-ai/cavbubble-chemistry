"""WP10: (1) KM del pacchetto WP10 contro i risultati WP1 (stesso codice, liq='km'); (2) spostamento dell'S implicito nelle posizioni dei massimi di Henglein.
Scrive data/check_km_identical.txt e data/g_henglein_S_shift.md."""
import csv
from pathlib import Path
D = Path(__file__).resolve().parent.parent / "data"
W1 = D.parent.parent / "wp1_fisica" / "risultati"
out = []
w = {(r["case"], r["eos"]): r for r in csv.DictReader(open(W1 / "ref_dyn.csv")) if r["mech"] == "gri30"}
g = {(r["case"], r["eos"]): r for r in csv.DictReader(open(D / "g_ref_dyn.csv")) if r["liq"] == "km"}
mx = 0
for k in g:
    for x in ("Tmax_K", "Pmax_GPa", "Rmin_um", "mach_max"):
        mx = max(mx, abs(float(w[k][x]) / float(g[k][x]) - 1))
w = {(r["case"], r["eos"]): r for r in csv.DictReader(open(W1 / "henglein_dyn.csv"))}
g = {(r["case"], r["eos"]): r for r in csv.DictReader(open(D / "g_henglein_dyn.csv")) if r["liq"] == "km"}
for k in g:
    if k in w:
        for x in ("Tmax_K", "Pmax_GPa", "Rmin_um", "mach_max"):
            mx = max(mx, abs(float(w[k][x]) / float(g[k][x]) - 1))
out.append(f"Scarto relativo massimo WP1 contro WP10(liq=km) su Tmax, Pmax, Rmin, Mach: ref (6 run) e Henglein (18 run): {mx:.3e}")
(D / "check_km_identical.txt").write_text("\n".join(out), encoding="utf-8")
print(out[0])
rows = list(csv.DictReader(open(D / "g_compare.csv")))
L = ["| eos | trattamento | y(CO max) KM | y(CO max) Gilmore | odds y/(1-y) KM | odds G | variazione di S implicito (odds) | y(H2/2) KM -> G | rapporto CO_max/H2(0) KM -> G |", "|---|---|---|---|---|---|---|---|---|"]
for eos in ("ideal", "vdw"):
    for tr in ("frozen", "rebound"):
        a = next(r for r in rows if r["group"] == "henglein_shape" and r["eos"] == eos and r["metric"] == f"y(CO max)_{tr}")
        h = next(r for r in rows if r["group"] == "henglein_shape" and r["eos"] == eos and r["metric"] == f"y(H2/2)_{tr}")
        c = next(r for r in rows if r["group"] == "henglein_shape" and r["eos"] == eos and r["metric"] == f"CO_max/H2(0)_{tr}")
        yk, yg = float(a["km"]), float(a["gil"])
        ok, og = yk / (1 - yk), yg / (1 - yg)
        L.append(f"| {eos} | {tr} | {yk:.3f} | {yg:.3f} | {ok:.4f} | {og:.4f} | {100 * (og / ok - 1):+.1f}% | {float(h['km']):.3f} -> {float(h['gil']):.3f} ({100 * float(h['rel']):+.1f}%) | {float(c['km']):.3g} -> {float(c['gil']):.3g} ({100 * float(c['rel']):+.1f}%) |")
(D / "g_henglein_S_shift.md").write_text("\n".join(L), encoding="utf-8")
print("\n".join(L))
