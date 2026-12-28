"""WP22 compito 4: pavimento frozen e mediana di Fig. 10 con il modello fisico del vapore. Uso: python analyze_floor.py -> data/analysis_floor.md, data/floor_table.csv, data/fig10_cells.csv"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
REV = BASE.parent
sys.path.insert(0, str(HERE))
from wp22_lib import load  # noqa: E402

KWH, M_CO2, M_H2 = 3.6e6, 44.0095e-3, 2.016e-3
NAN = float("nan")
lines = []
P = lines.append


def lab(j):
    v = j.get("vap", "beta")
    if v == "beta":
        return f"beta={j.get('beta'):g}"
    return (f"HKS a={j.get('alpha'):g}" if v == "hks" else f"HKS+diff a={j.get('alpha'):g}")


def order(j):
    return ({"beta": 0, "hks": 1, "hksd": 2}[j.get("vap", "beta")], j.get("beta") if j.get("vap", "beta") == "beta" else j.get("alpha"))


def E_cyc(r, sp="CO"):
    """(W5+W6+W7)/((n5+n6+n7) M) in kWh/kg; NaN se manca un dato o la resa e' nulla (come wp12 floor_data.E_cyc_vdw)."""
    if r.get("error"):
        return NAN
    Ws = [r.get(f"W{k}") for k in (5, 6, 7)]
    ns = [r.get(f"{sp}_c{k}") for k in (5, 6, 7)]
    Tc = [r.get(f"Tc_c{k}") for k in (5, 6, 7)]
    if any(x is None or not np.isfinite(x) for x in Ws + ns):
        return NAN
    n = sum(max(x, 0.0) for x in ns)
    Tm = max([t for t in Tc if t is not None] or [0.0])
    if n <= 0 or Tm <= 400:
        return NAN
    return sum(Ws) / (n * (M_CO2 if sp == "CO" else M_H2) * KWH)


def key(r):
    j = r["job"]
    return (j["eos"], round(j["comp"][3], 3), j["f"], j["PA"], j["R0"])


# ---------------------------------------------------------------------------------------------- top12
rows = load(BASE / "data" / "floor_top12.jsonl") + load(BASE / "data" / "floor_top12b.jsonl")
base = {}
for r in csv.DictReader(open(REV / "wp12_mappa_vdw" / "data" / "map_vdw_vs_ideal.csv", encoding="utf-8")):
    base[(float(r["f_kHz"]), float(r["PA_atm"]), float(r["R0_um"]))] = r
if rows:
    P("# WP22 - pavimento frozen W/(nM), kWh/kg di CO2 (per ciclo, cicli 5-7, collasso piu' profondo di ogni ciclo)\n")
    pts = sorted({(r["job"]["f"], r["job"]["PA"], r["job"]["R0"]) for r in rows}, key=lambda t: float(base.get(t, {}).get("E_cyc_fz_V", 1e9)) if t in base else 1e9)
    mods = sorted({json.dumps({k: v for k, v in r["job"].items() if k in ("vap", "beta", "alpha")}, sort_keys=True) for r in rows}, key=lambda s: order(json.loads(s)))
    mods = [json.loads(m) for m in mods]
    out = []
    for eos, y in (("vdw", 0.2), ("ideal", 0.2), ("vdw", 0.1), ("vdw", 0.3)):
        sel = [r for r in rows if r["job"]["eos"] == eos and abs(r["job"]["comp"][3] - y) < 1e-6]
        if not sel:
            continue
        P(f"\n## {eos}, y = {y} (stato V per vdW)\n")
        mm = [m for m in mods if any({k: v for k, v in r["job"].items() if k in ("vap", "beta", "alpha")} == m for r in sel)]
        P("| f/PA/R0 | memoria beta=1 (wp12) | " + " | ".join(lab(m) for m in mm) + " |")
        P("|---|---|" + "---|" * len(mm))
        mins = {json.dumps(m): (1e30, None) for m in mm}
        for t in pts:
            cells = []
            for m in mm:
                rr = [r for r in sel if (r["job"]["f"], r["job"]["PA"], r["job"]["R0"]) == t and {k: v for k, v in r["job"].items() if k in ("vap", "beta", "alpha")} == m]
                e = E_cyc(rr[0]) if rr else NAN
                cells.append(f"{e:.1f}" if np.isfinite(e) else "-")
                if np.isfinite(e) and e < mins[json.dumps(m)][0]:
                    mins[json.dumps(m)] = (e, t)
                if rr:
                    out.append(dict(eos=eos, y=y, f=t[0], PA=t[1], R0=t[2], model=lab(m), E_floor=e, Tmax=rr[0].get("Tmax"), mach=rr[0].get("mach"), phi=rr[0].get("phi"), W_ratio=rr[0].get("W_ratio"),
                                    Wm=rr[0].get("W_J"), n_CO=sum(max(rr[0].get(f"CO_c{k}", 0) or 0, 0) for k in (5, 6, 7))))
            b = base.get(t, {})
            bv = float(b.get("E_cyc_fz_V", NAN)) if eos == "vdw" and y == 0.2 and b else (float(b.get("E_cyc_fz_i", NAN)) if eos == "ideal" and y == 0.2 and b else NAN)
            P(f"| {t[0]:g}/{t[1]:g}/{t[2]:g} | {bv:.1f} | " + " | ".join(cells) + " |")
        P("| **minimo sui punti** | | " + " | ".join(f"**{mins[json.dumps(m)][0]:.1f}**" + (f" ({mins[json.dumps(m)][1][0]:g}/{mins[json.dumps(m)][1][1]:g}/{mins[json.dumps(m)][1][2]:g})" if mins[json.dumps(m)][1] else "") for m in mm) + " |")
    # minimo su y per punto
    P("\n## Minimo su y in {0.1, 0.2, 0.3} sui 12 punti (vdW, stato V)\n")
    P("| modello | minimo su (punti, y) | y del minimo | punto |")
    P("|---|---|---|---|")
    for m in mods:
        best = (1e30, None, None)
        for r in rows:
            if r["job"]["eos"] != "vdw" or {k: v for k, v in r["job"].items() if k in ("vap", "beta", "alpha")} != m:
                continue
            e = E_cyc(r)
            if np.isfinite(e) and e < best[0]:
                best = (e, r["job"]["comp"][3], (r["job"]["f"], r["job"]["PA"], r["job"]["R0"]))
        if best[1] is not None:
            P(f"| {lab(m)} | {best[0]:.1f} | {best[1]:g} | {best[2][0]:g} kHz, {best[2][1]:g} atm, R0 {best[2][2]:g} |")
    with open(BASE / "data" / "floor_table.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)

# ---------------------------------------------------------------------------------------------- H2
rows = load(BASE / "data" / "floor_h2.jsonl") + load(BASE / "data" / "floor_h2b.jsonl")
if rows:
    P("\n# Pavimento frozen di H2 (kWh/kg di H2; Ar-H2O, per ciclo)\n")
    pts = sorted({(r["job"]["f"], r["job"]["PA"], r["job"]["R0"]) for r in rows})
    mods = sorted({json.dumps({k: v for k, v in r["job"].items() if k in ("eos", "vap", "beta", "alpha")}, sort_keys=True) for r in rows}, key=lambda s: (json.loads(s)["eos"], order(json.loads(s))))
    mods = [json.loads(m) for m in mods]
    P("| f/PA/R0 | " + " | ".join(f"{m['eos']} {lab(m)}" for m in mods) + " |")
    P("|---|" + "---|" * len(mods))
    for t in pts:
        cells = []
        for m in mods:
            rr = [r for r in rows if (r["job"]["f"], r["job"]["PA"], r["job"]["R0"]) == t and {k: v for k, v in r["job"].items() if k in ("eos", "vap", "beta", "alpha")} == m]
            e = E_cyc(rr[0], "H2") if rr else NAN
            wr = rr[0].get("W_ratio", NAN) if rr else NAN
            cells.append(f"{e:.0f} (W {wr:.1f})" if np.isfinite(e) else "-")
        P(f"| {t[0]:g}/{t[1]:g}/{t[2]:g} | " + " | ".join(cells) + " |")

# ---------------------------------------------------------------------------------------------- Fig. 10
rows = load(BASE / "data" / "floor_fig10near.jsonl") + load(BASE / "data" / "floor_fig10.jsonl") + load(BASE / "data" / "floor_fig10extra.jsonl")
IAC0, NB, PA0 = 10.0, 3500.0, 1.2
if rows:
    P("\n# Fig. 10: mediana su R0 = 3-10 um (celle con >= 3 nuclei attivi, Tmax >= 3000 K, resa naive frozen V > 0); E_coh = max(eps_scaled, W)/(n M), Ar-CO2 y = 0.2, vdW\n")
    cells = {}
    for r in rows:
        j = r["job"]
        if r.get("error") or j["eos"] != "vdw":
            continue
        mk = json.dumps({k: v for k, v in j.items() if k in ("vap", "beta", "alpha")}, sort_keys=True)
        W, n, Tm = r.get("W_J"), r.get("CO_naive"), r.get("Tmax")
        act = bool(W and n and n > 0 and W > 0 and Tm >= 3000)
        e = NAN
        if act:
            eps = IAC0 * (j["PA"] / PA0) ** 2 / (NB * j["f"] * 1e3)
            e = max(eps, W) / (n * M_CO2 * KWH)
        cells.setdefault(mk, {}).setdefault((j["f"], j["PA"]), []).append(dict(R0=j["R0"], act=act, E=e, mach=r.get("mach"), Tmax=Tm, wr=r.get("W_ratio")))
    outc = []
    mods = sorted(cells, key=lambda s: order(json.loads(s)))
    for mk in mods:
        m = json.loads(mk)
        cs = []
        for (f, pa), lst in cells[mk].items():
            act = [x for x in lst if x["act"]]
            if len(act) >= 3 and len(lst) >= 6:
                med = float(np.median([x["E"] for x in act]))
                cs.append((med, f, pa, len(act), float(np.median([x["mach"] for x in lst]))))
                outc.append(dict(model=lab(m), f=f, PA=pa, n_active=len(act), n_cases=len(lst), E_coh_median=med, Mach_median=cs[-1][4], E_min=min(x["E"] for x in act)))
            elif len(lst) >= 6:
                outc.append(dict(model=lab(m), f=f, PA=pa, n_active=len(act), n_cases=len(lst), E_coh_median=NAN, Mach_median=float(np.median([x["mach"] for x in lst])), E_min=NAN))
        cs.sort()
        P(f"- {lab(m)}: celle valutate {len([c for c in cells[mk].values() if len(c) >= 6])}; minimo della mediana {cs[0][0]:.1f} a {cs[0][1]:g} kHz, {cs[0][2]:g} atm (nuclei attivi {cs[0][3]}, Mach mediano {cs[0][4]:.2f}); "
          f"successivi: " + "; ".join(f"{c[0]:.1f} ({c[1]:g} kHz, {c[2]:g} atm)" for c in cs[1:4]) if cs else f"- {lab(m)}: nessuna cella con >= 3 nuclei attivi")
    with open(BASE / "data" / "fig10_cells.csv", "w", newline="", encoding="utf-8") as fh:
        if outc:
            w = csv.DictWriter(fh, fieldnames=list(outc[0]))
            w.writeheader()
            w.writerows(outc)
    # tabella cella x modello
    allcells = sorted({(c["f"], c["PA"]) for c in outc})
    P("\nMediana E_coh (kWh/kg di CO2) per cella e modello (n attivi):\n")
    mnames = sorted({c["model"] for c in outc}, key=lambda s: (0 if s.startswith("beta") else 1 if s.startswith("HKS a") else 2, s))
    P("| f, PA | " + " | ".join(mnames) + " |")
    P("|---|" + "---|" * len(mnames))
    for (f, pa) in allcells:
        cc = []
        for mn in mnames:
            x = [c for c in outc if c["model"] == mn and c["f"] == f and c["PA"] == pa]
            cc.append("-" if not x else (f"{x[0]['E_coh_median']:.1f} ({x[0]['n_active']})" if np.isfinite(x[0]["E_coh_median"]) else f"- ({x[0]['n_active']})"))
        P(f"| {f:g} kHz, {pa:g} atm | " + " | ".join(cc) + " |")

txt = "\n".join(lines)
(BASE / "data" / "analysis_floor.md").write_text(txt, encoding="utf-8")
print(txt)
