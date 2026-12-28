"""WP22 compiti 2 e 3: tabelle delle bolle di riferimento, di Authier e di Merouani. Uso: python analyze_misc.py -> data/analysis_misc.md (+ CSV)"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0, str(HERE))
from wp22_lib import load  # noqa: E402

NAN = float("nan")
lines = []
P = lines.append


def lab(job):
    v = job.get("vap", "beta")
    o = job.get("opts") or {}
    s = {"beta": f"beta={job.get('beta')}", "hks": f"HKS a={job.get('alpha')}", "hksd": f"HKS+diff a={job.get('alpha')}"}[v]
    if o:
        s += " [" + ",".join(f"{k}={'T' if x is True else x}" for k, x in o.items()) + "]"
    return s


def order(job):
    v = {"beta": 0, "hks": 1, "hksd": 2}[job.get("vap", "beta")]
    p = job.get("beta") if job.get("vap", "beta") == "beta" else job.get("alpha")
    return (len(job.get("opts") or {}), v, p)


def f(r, k):
    v = r.get(k)
    return float(v) if v is not None else NAN


# ------------------------------------------------------------------------------------------ riferimento
rows = load(BASE / "data" / "ref.jsonl")
P("# WP22 - risultati\n\n## 2. Bolle di riferimento (26.5 kHz, 1.2 atm, R0 4.5 um, 300 K, 5 cicli); frozen/rebound, stato chimico: ideale P, vdW V\n")
out = []
for eos in ("ideal", "vdw"):
    for name in ("Ar_y0.2", "N2_y0.2", "CO2rich_y0.9"):
        sel = sorted([r for r in rows if r["job"]["eos"] == eos and r["job"]["name"] == name], key=lambda r: order(r["job"]))
        if not sel:
            continue
        P(f"\n### {name}, {eos}\n")
        P("| modello | Tmax (K) | Pmax (GPa) | Rmin (um) | x(H2O) | x(CO2) | rho/rho_L | Mach | CO fz (mol) | H2 fz | CO rb | H2 rb | CO/H2 fz |")
        P("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for r in sel:
            j = r["job"]
            if r.get("error"):
                P(f"| {lab(j)} | ERRORE {r['error']} |")
                continue
            co, h2 = f(r, "CO_frozen"), f(r, "H2_frozen")
            P(f"| {lab(j)} | {f(r, 'Tmax'):.0f} | {f(r, 'Pmax_GPa'):.2f} | {f(r, 'Rmin_um'):.3f} | {f(r, 'x_H2O'):.3f} | {f(r, 'x_CO2'):.3f} | {f(r, 'rho_min') / 1000:.2f} | {f(r, 'mach'):.2f} | "
              f"{co:.2e} | {h2:.2e} | {f(r, 'CO_rebound'):.2e} | {f(r, 'H2_rebound'):.2e} | {co / h2 if h2 > 0 else NAN:.2f} |")
            out.append(dict(eos=eos, case=name, model=lab(j), Tmax=f(r, "Tmax"), Pmax_GPa=f(r, "Pmax_GPa"), Rmin_um=f(r, "Rmin_um"), x_H2O=f(r, "x_H2O"), x_CO2=f(r, "x_CO2"),
                            rho_over_rhoL=f(r, "rho_min") / 1000, mach=f(r, "mach"), CO_frozen=co, H2_frozen=h2, CO_rebound=f(r, "CO_rebound"), H2_rebound=f(r, "H2_rebound")))
with open(BASE / "data" / "ref_table.csv", "w", newline="", encoding="utf-8") as fh:
    if out:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)

# ------------------------------------------------------------------------------------------ Authier
rows = load(BASE / "data" / "authier.jsonl")
if rows:
    P("\n## 3a. Authier et al. (gas ideale; Tmax a 5 cicli, T al minimo di raggio, primo collasso)\n")
    P("| caso | T liquido | modello | Tmax (K) | T al min. (K) | Tmax 1o collasso | Rmax/R0 | Pmax/Pb0 | x(H2O) min | CO fz | H2 fz |")
    P("|---|---|---|---|---|---|---|---|---|---|---|")
    for case in ("1a", "1b", "2a", "2b"):
        for T in (300.0, 293.15):
            sel = sorted([r for r in rows if r["job"]["case"] == case and r["job"]["T"] == T], key=lambda r: order(r["job"]))
            for r in sel:
                j = r["job"]
                if r.get("error"):
                    P(f"| {case} | {T} | {lab(j)} | ERRORE {r['error']} |")
                    continue
                P(f"| {case} | {T:g} | {lab(j)} | {f(r, 'Tmax'):.0f} | {f(r, 'T_coll'):.0f} | {f(r, 'Tmax_first', f(r, 'Tmax')) if False else f(r, 'Tmax'):.0f} | {f(r, 'Rmax_R0'):.2f} | {f(r, 'Pmax_over_Pb0'):.0f} | "
                  f"{f(r, 'x_H2O'):.3f} | {f(r, 'CO_frozen'):.2e} | {f(r, 'H2_frozen'):.2e} |")

# ------------------------------------------------------------------------------------------ Merouani
rows = load(BASE / "data" / "mero.jsonl")
M16 = {20: (6063, 0.987, 15.76, 4093.77), 140: (7045, 0.603, 4.39, 891.84), 213: (6625, 0.482, 3.80, 535.91), 355: (5311, 0.310, 3.04, 238.62), 515: (3997, 0.202, 2.53, 125.03),
       647: (3259, 0.153, 2.27, 85.72), 1000: (2584, 0.111, 2.10, 59.06), 1100: (2547, 0.112, 2.23, 56.64)}
R0N = {20: 7.5, 140: 5.0, 213: 3.9, 355: 3.2, 515: 3.0, 647: 2.9, 1000: 2.0, 1100: 1.4}
if rows:
    P("\n## 3b. Merouani et al. (2014/2016), primo collasso, 1 W/cm2, Ar, 20 C, gas ideale. R0 nominale (Tab. S9) e banda R0 +-10%\n")
    mods = sorted({json.dumps(r["job"] | {"R0": 0, "f": 0}, sort_keys=True) for r in rows})
    mods = sorted([json.loads(m) for m in mods], key=order)
    fs = sorted(M16)
    summ = []
    for m in mods:
        rec = dict(model=lab(m))
        for fk in fs:
            sel = [r for r in rows if r["job"]["f"] == fk and {k: v for k, v in r["job"].items() if k not in ("R0", "f")} == {k: v for k, v in m.items() if k not in ("R0", "f")} and not r.get("error")]
            nom = [r for r in sel if abs(r["job"]["R0"] - R0N[fk]) < 1e-6]
            if not nom:
                continue
            Ts = [f(r, "Tmax") for r in sel]
            rec[f"T_{fk}"] = f(nom[0], "Tmax")
            rec[f"Tlo_{fk}"], rec[f"Thi_{fk}"] = min(Ts), max(Ts)
            rec[f"y_{fk}"] = f(nom[0], "yH2O")
            rec[f"Rr_{fk}"] = f(nom[0], "Rmax_R0")
            rec[f"P_{fk}"] = f(nom[0], "Pmax_atm")
        summ.append(rec)
    P("Merouani et al. (Tmax K / yH2O / Rmax/R0 / Pmax atm): " + "; ".join(f"{fk} kHz: {M16[fk][0]} / {M16[fk][1]} / {M16[fk][2]} / {M16[fk][3]:.0f}" for fk in fs) + "\n")
    P("### Tmax del primo collasso (K) al R0 nominale; tra parentesi il rapporto con Merouani; [min-max] sulla banda R0 +-10%\n")
    P("| modello | " + " | ".join(f"{fk}" for fk in fs) + " | mediana rapporto | mediana rapporto >= 355 kHz |")
    P("|---|" + "---|" * (len(fs) + 2))
    for rec in summ:
        cells, rat = [], {}
        for fk in fs:
            if f"T_{fk}" in rec:
                rat[fk] = rec[f"T_{fk}"] / M16[fk][0]
                cells.append(f"{rec[f'T_{fk}']:.0f} ({rat[fk]:.2f}) [{rec[f'Tlo_{fk}']:.0f}-{rec[f'Thi_{fk}']:.0f}]")
            else:
                cells.append("-")
        hi = [rat[k] for k in rat if k >= 355]
        P(f"| {rec['model']} | " + " | ".join(cells) + f" | {np.median(list(rat.values())):.2f} | {np.median(hi) if hi else NAN:.2f} |")
    P("\n### Frazione di vapore al minimo (rapporto con Merouani) e Rmax/R0, Pmax (atm) al R0 nominale\n")
    P("| modello | " + " | ".join(f"y {fk}" for fk in fs) + " | rapporto y min-max (>= 140 kHz) |")
    P("|---|" + "---|" * (len(fs) + 1))
    for rec in summ:
        cells, rat = [], []
        for fk in fs:
            if f"y_{fk}" in rec:
                cells.append(f"{rec[f'y_{fk}']:.3f} ({rec[f'y_{fk}'] / M16[fk][1]:.2f})")
                if fk >= 140:
                    rat.append(rec[f"y_{fk}"] / M16[fk][1])
            else:
                cells.append("-")
        P(f"| {rec['model']} | " + " | ".join(cells) + f" | {min(rat):.2f}-{max(rat):.2f} |" if rat else f"| {rec['model']} | " + " | ".join(cells) + " | - |")
    P("\n### Pmax (atm) del primo collasso, rapporto con Merouani\n")
    P("| modello | " + " | ".join(f"{fk}" for fk in fs) + " |")
    P("|---|" + "---|" * len(fs))
    for rec in summ:
        P(f"| {rec['model']} | " + " | ".join((f"{rec[f'P_{fk}']:.0f} ({rec[f'P_{fk}'] / M16[fk][3]:.1f})" if f"P_{fk}" in rec else "-") for fk in fs) + " |")
    keys = sorted({k for r in summ for k in r})
    with open(BASE / "data" / "mero_table.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(summ)

txt = "\n".join(lines)
(BASE / "data" / "analysis_misc.md").write_text(txt, encoding="utf-8")
print(txt)
