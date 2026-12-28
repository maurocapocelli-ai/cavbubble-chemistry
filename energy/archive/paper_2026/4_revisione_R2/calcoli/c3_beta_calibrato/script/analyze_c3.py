"""R2 commento 3: numeri di Tab. 5, Tab. S8 (scenario, pavimenti accoppiati, H2), pavimento rebound, al variare di beta.
beta = 1 da W30 wp23 (risultati della R1) per confronto. Definizioni identiche a wp23 (report_tables.md / summary.md):
  CO accoppiato del primo ciclo = cpl_dn_c1; pavimento accoppiato = E_cpl_fresh; frozen/rebound 'naive' = collasso piu' forte dei primi 5;
  'cyc' = cicli 6-8; van der Waals: chimica dalla densita' reale (V). Scenario: eps = 10 W/mL / (3500 mL^-1 x 26.5 kHz).
Uso: python analyze_c3.py -> ../data/analysis_c3.md"""
import json
import math
from collections import defaultdict
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
W30 = BASE.parents[3] / "W30" / "paper_2026" / "2_revisione_R1" / "revisione_CEJ" / "wp23_coupled_floor" / "data"
KWH, MCO2, MH2 = 3.6e6, 44.0095e-3, 2.016e-3
EPS = 10e6 / (3500e6 * 26.5e3)            # J per collasso (10 W/mL, 3500 mL^-1, 26.5 kHz)
NAN = float("nan")

rows = defaultdict(dict)                    # beta -> tag -> row
for f in ("results_main.jsonl", "results_grid.jsonl", "results_yvar.jsonl"):
    p = BASE / "data" / f
    if p.exists():
        for ln in open(p, encoding="utf-8"):
            r = json.loads(ln)
            t, b = r["tag"].rsplit("|b", 1)
            rows[float(b)][t] = r
for f in ("results_main.jsonl", "results_grid.jsonl", "results_yvar2.jsonl"):
    for ln in open(W30 / f, encoding="utf-8"):
        r = json.loads(ln)
        rows[1.0][r["tag"]] = r
BETAS = sorted(rows)
L = []
P = L.append


def g(r, k):
    v = r.get(k) if r else None
    return v if isinstance(v, (int, float)) and v is not None and math.isfinite(v) else NAN


def dens(eos):
    return "V" if eos == "vdw" else "P"


P(f"# Commento 3: rebound e cinetica accoppiata al variare di beta (beta = 1: R1, W30 wp23)\n")
# ---------------------------------------------------------------- Tab. 5
P("## Tab. 5 - bolle di riferimento (26.5 kHz, 1.2 atm, R0 = 4.5 um): CO e H2 per collasso (mol), frozen / accoppiata 1o ciclo / rebound\n")
P("| caso | beta | Tmax accoppiata K | CO frozen | CO accoppiata | CO rebound | H2 frozen | H2 accoppiata | H2 rebound | CO accoppiata 5 cicli |")
P("|---|---|---|---|---|---|---|---|---|---|")
for eos in ("ideal", "vdw"):
    for name in ("Ar y0.2", "N2 y0.2", "CO2-rich y0.9"):
        for b in BETAS:
            r = rows[b].get(f"d|{eos}|ref|{name}")
            d = dens(eos)
            # H2 nella stessa run: frozen/rebound non salvati per H2 in wp23 (prodotto CO) -> solo accoppiata (fr_n_H2)
            P(f"| {name} {eos} | {b:g} | {g(r, 'cpl_Tmax_K'):.0f} | {g(r, f'n_fz_{d}'):.3g} | {g(r, 'cpl_dn_c1'):.3g} | {g(r, f'n_rb_{d}'):.3g} | - | {g(r, 'fr_n_H2'):.3g} | - | "
              f"{g(r, 'cpl_inv_5cycles_mol'):.3g} |")

# ---------------------------------------------------------------- scenario
P("\n## Scenario (bolla di riferimento Ar, eps = %.3g J): E_AC frozen / rebound / accoppiata, kWh/kg CO2\n" % EPS)
P("| beta | ideale | van der Waals |")
P("|---|---|---|")
for b in BETAS:
    cells = []
    for eos in ("ideal", "vdw"):
        r = rows[b].get(f"d|{eos}|ref|Ar y0.2"); d = dens(eos)
        e = [EPS / (g(r, k) * MCO2 * KWH) for k in (f"n_fz_{d}", f"n_rb_{d}", "cpl_dn_c1")]
        cells.append(" / ".join(f"{x:.0f}" for x in e))
    P(f"| {b:g} | {cells[0]} | {cells[1]} |")

# ---------------------------------------------------------------- pavimenti alla bolla di riferimento e rapporti
P("\n## Bolla di riferimento, pavimento frozen; accoppiato (kWh/kg) e rapporti accoppiato/frozen (riferimento; Henglein CO; Henglein H2)\n")
P("| beta | ideale | vdW | rapporti ideale | rapporti vdW |")
P("|---|---|---|---|---|")
for b in BETAS:
    c, q = [], []
    for eos in ("ideal", "vdw"):
        d = dens(eos)
        r = rows[b].get(f"d|{eos}|ref|Ar y0.2")
        c.append(f"{g(r, f'E_naive_fz_{d}'):.1f}; {g(r, 'E_cpl_fresh'):.0f}")
        rat = []
        for t in (f"d|{eos}|ref|Ar y0.2", f"b|{eos}|300|3.18|5|CO", f"b|{eos}|300|3.18|5|H2"):
            rr = rows[b].get(t)
            rat.append(g(rr, "E_cpl_fresh") / g(rr, f"E_naive_fz_{d}"))
        q.append("; ".join(f"{x:.1f}" for x in rat))
    P(f"| {b:g} | {c[0]} | {c[1]} | {q[0]} | {q[1]} |")

# ---------------------------------------------------------------- minimi accoppiati CO2 e H2, rebound
P("\n## Minimi (vdW): accoppiata CO2 su tutte le condizioni CO2 (12 punti, varianti y, mini-mappa, Henglein); rebound CO2 sui 12 punti + y; H2\n")
P("| beta | n cond. | min accoppiata CO2 (condizione) | 2o, 3o | min rebound CO2 naive (cond.) | min rebound CO2 cicli 6-8 | H2 accoppiata 140/1.727/14; 150/3.2/20; 200/1.5/8 | min H2 accoppiata (tutti) | H2 rebound cicli 6-8: min tutti; min periodici |")
P("|---|---|---|---|---|---|---|---|---|")
for b in BETAS:
    R = rows[b]
    co = [(g(r, "E_cpl_fresh"), t) for t, r in R.items() if r.get("eos") == "vdw" and r.get("product") == "CO" and not t.startswith("d|")]
    co = sorted(x for x in co if math.isfinite(x[0]))
    rb = sorted((g(r, "E_naive_rb_V"), t) for t, r in R.items() if r.get("eos") == "vdw" and r.get("product") == "CO" and t.startswith("a|") and math.isfinite(g(r, "E_naive_rb_V")))
    rbc = sorted((g(r, "E_cyc_rb_V"), t) for t, r in R.items() if r.get("eos") == "vdw" and r.get("product") == "CO" and t.startswith("a|") and math.isfinite(g(r, "E_cyc_rb_V")))
    h = [g(R.get(f"c|vdw|{c}|H2"), "E_cpl_fresh") for c in ("140|1.727|14", "150|3.2|20", "200|1.5|8")]
    hall = sorted((g(r, "E_cpl_fresh"), t) for t, r in R.items() if r.get("eos") == "vdw" and r.get("product") == "H2" and math.isfinite(g(r, "E_cpl_fresh")))
    hrb = [(g(r, "E_cyc_rb_V"), g(r, "W_ratio"), t) for t, r in R.items() if r.get("eos") == "vdw" and r.get("product") == "H2" and math.isfinite(g(r, "E_cyc_rb_V"))]
    hrb_all = min(hrb)[0] if hrb else NAN
    hrb_per = min([x for x in hrb if x[1] <= 1.5] or [(NAN,)])[0]
    s = lambda x: x[1].split("|", 2)[2] if x else "-"
    P(f"| {b:g} | {len(co)} | {co[0][0]:.0f} ({s(co[0])}) | {co[1][0]:.0f}, {co[2][0]:.0f} | {rb[0][0]:.0f} ({s(rb[0])}) | {rbc[0][0]:.0f} ({s(rbc[0])}) | "
      + "; ".join(f"{x:.0f}" for x in h) + f" | {hall[0][0]:.0f} ({s(hall[0])}) | {hrb_all:.0f}; {hrb_per:.0f} |")

(BASE / "data" / "analysis_c3.md").write_text("\n".join(L) + "\n", encoding="utf-8")
print("\n".join(L))
