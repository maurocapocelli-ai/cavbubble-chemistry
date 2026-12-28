"""WP19: Fig. 9b, 10a, 10b ricalcolate con il criterio di attivazione Tc >= 3000 K (Tc = temperatura del collasso che produce la resa naive, primi 5 cicli)
al posto di Tmax >= 3000 K su tutti gli 8 cicli (che ammetteva nuclei il cui prodotto veniva da un collasso a 2000-2800 K e dava E_AC 1e4-1e7 kWh/kg: i picchi di Fig. 10b).
Solo analisi dei run gia' calcolati (WP12, WP3, WP18b). Raggi: Fig. 10a = 6 raggi 3-10 um (come sottomessa); Fig. 9b e 10b = 12 raggi 3-10 um (2.5 non incluso).
Uscite in ../data: fig10a_grid_Tc.csv (stesse colonne di wp12 fig10a_vdw_grid.csv), fig9b_Tc.csv, fig10b_Tc.csv, summary_Tc.md (stampa)."""
import copy
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
DATA.mkdir(exist_ok=True)
sys.path.insert(0, str(HERE.parents[1] / "wp18b_stabilita_fig9b_10b" / "script"))
from stab_common import ALL_R, OLD_R, R12, flag_active, load_cases, stats  # noqa: E402

FS = (20.0, 26.5, 30.0, 40.0, 50.0, 60.0, 80.0, 100.0, 150.0, 200.0, 250.0, 300.0)
PAS = (1.2, 1.5, 2.0, 2.5, 3.2)
MODELS = ("ideal", "vdW_V", "vdW_P")
BIG = 1e8
NAN = float("nan")


def med(x):
    return float(np.median(x)) if len(x) else NAN


def write(path, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def sel(cs, m, gas, pa, f, radii):
    return [c for c in cs if c["model"] == m and c["gas"] == gas and abs(c["PA"] - pa) < 1e-9 and abs(c["f"] - f) < 1e-9 and c["R0"] in radii]


def main(crit="Tc", thr=3000.0, tag="Tc"):
    cs = flag_active(copy.deepcopy(load_cases()), thr, thr, crit)
    # ---------- Fig. 10a (Ar, 6 raggi)
    grid = []
    for pa in PAS:
        for f in FS:
            rec = dict(PA_atm=pa, f_kHz=f)
            for m in MODELS:
                allr = sel(cs, m, "Ar", pa, f, OLD_R)
                act = [c for c in allr if c["active"]]
                rec[f"{m}_n_cases"], rec[f"{m}_n_active"] = len(allr), len(act)
                rec[f"{m}_Mach_median"] = med([c["Mach"] for c in allr])
                if len(act) >= 3:
                    for k in ("E_fixed", "E_coh"):
                        rec[f"{m}_{k}_median"] = med([c[k] for c in act])
                    rec[f"{m}_E_coh_min"] = min(c["E_coh"] for c in act)
            for m in ("vdW_V", "vdW_P"):
                a, b = rec.get(f"{m}_E_coh_median"), rec.get("ideal_E_coh_median")
                rec[f"ratio_{m}_over_ideal"] = a / b if a and b and a < BIG and b < BIG else NAN
            grid.append(rec)
    write(DATA / f"fig10a_grid_{tag}.csv", grid)
    print(f"# WP19 criterio {crit} >= {thr:g} K\n\n## Fig. 10a (Ar-CO2 y 0.2, 6 raggi 3-10 um)\n")
    for m in MODELS:
        v = [g for g in grid if f"{m}_E_coh_median" in g]
        b = min(v, key=lambda g: g[f"{m}_E_coh_median"])
        print(f"- {m}: celle valide {len(v)}; minimo coerente {b[f'{m}_E_coh_median']:.3g} kWh/kg a {b['f_kHz']:g} kHz, {b['PA_atm']:g} atm (n {b[f'{m}_n_active']})")
    # ---------- Fig. 9b (Ar, 1.2 atm, E_fixed) e Fig. 10b (2 atm, E_coh): 12 raggi
    rows9, rows10 = [], []
    print("\n## Fig. 9b: E_AC (Iac fisso) 1.2 atm, Ar-CO2, 12 raggi 3-10 um: mediana (n) [q25-q75]\n")
    for f in FS:
        rec = dict(f_kHz=f)
        cells = []
        for m in MODELS:
            a = sel(cs, m, "Ar", 1.2, f, R12)
            a = [c for c in a if c["active"]]
            if len(a) >= 3:
                s = stats([c["E_fixed"] for c in a])
                rec.update({f"{m}_{k}": s[k] for k in ("n", "median", "q25", "q75", "vmin", "vmax", "loo_lo", "loo_hi")})
                cells.append(f"{m} {s['median']:.3g} ({s['n']}) [{s['q25']:.3g}-{s['q75']:.3g}]")
        if cells:
            print(f"- {f:g} kHz: " + "; ".join(cells))
            rows9.append(rec)
    write(DATA / f"fig9b_{tag}.csv", rows9)
    print("\n## Fig. 10b: E_AC coerente a 2 atm, 12 raggi 3-10 um: mediana (n) [q25-q75]\n")
    for gas in ("Ar", "N2"):
        for f in FS:
            rec = dict(gas=gas, f_kHz=f)
            for m in MODELS:
                a = [c for c in sel(cs, m, gas, 2.0, f, R12) if c["active"]]
                if len(a) >= 3:
                    s = stats([c["E_coh"] for c in a])
                    rec.update({f"{m}_{k}": s[k] for k in ("n", "median", "q25", "q75", "vmin", "vmax", "loo_lo", "loo_hi")})
            if "vdW_V_median" in rec:
                rows10.append(rec)
                print(f"- {gas} {f:g} kHz: vdW_V {rec['vdW_V_median']:.3g} (n {rec['vdW_V_n']}) [{rec['vdW_V_q25']:.3g}-{rec['vdW_V_q75']:.3g}]; ideale {rec.get('ideal_median', NAN):.3g} (n {rec.get('ideal_n', 0)})")
    write(DATA / f"fig10b_{tag}.csv", rows10)
    ar = {r["f_kHz"]: r for r in rows10 if r["gas"] == "Ar"}
    n2 = {r["f_kHz"]: r for r in rows10 if r["gas"] == "N2"}
    print("\n### Rapporto N2/Ar (mediane), 12 raggi\n")
    for m in ("ideal", "vdW_V"):
        r = [(f, n2[f][f"{m}_median"] / ar[f][f"{m}_median"], n2[f][f"{m}_n"]) for f in FS if f in n2 and f in ar and f"{m}_median" in n2[f] and f"{m}_median" in ar[f]]
        print(f"- {m}: " + "; ".join(f"{f:g}: {x:.2f} (n_N2 {n})" for f, x, n in r))
        if r:
            xs = [x for _, x, n in r if n >= 6]
            print(f"  intervallo sui punti con n_N2 >= 6: {min(xs):.2f}-{max(xs):.2f}; tutti: {min(x for _, x, _ in r):.2f}-{max(x for _, x, _ in r):.2f}")
    # CO2-rich / Ar a 2 atm (6 raggi, come sottomessa)
    print("\n### CO2-rich / Ar a 2 atm (6 raggi)\n")
    for m in ("ideal", "vdW_V"):
        out = []
        for f in FS:
            a = [c for c in sel(cs, m, "Ar", 2.0, f, OLD_R) if c["active"]]
            b = [c for c in sel(cs, m, "CO2rich", 2.0, f, OLD_R) if c["active"]]
            if len(a) >= 3 and len(b) >= 3:
                out.append((f, med([c["E_coh"] for c in b]) / med([c["E_coh"] for c in a]), len(b)))
        print(f"- {m}: " + "; ".join(f"{f:g}: {x:.3g} (n {n})" for f, x, n in out))


if __name__ == "__main__":
    main("Tc", 3000.0, "Tc")
    print("\n\n" + "=" * 80 + "\n")
    main("Tc", 2700.0, "Tc2700")
