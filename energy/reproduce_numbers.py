"""Energy numbers of the article recomputed from the archived simulation outputs (energy/archive/), with the value printed in the article.

Covers Supplementary Table S11 (cost floor per frequency), the values of Fig. 12, the rows of Table 6 and of Supplementary Table S8, and the
Hertz-Knudsen floors at the calibrated accommodation coefficients. Needs only the Python standard library; runs in a few seconds.
Usage:  python energy/reproduce_numbers.py        -> prints the comparison and writes energy/reproduce_numbers_out.md
Exit status 1 if a value differs from the article beyond the rounding of the printed value."""
import csv
import json
import math
import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARCH = HERE / "archive"
REV = ARCH / "W30" / "paper_2026" / "2_revisione_R1" / "revisione_CEJ"
CALC = ARCH / "paper_2026" / "4_revisione_R2" / "calcoli"
KWH, M_CO2, M_H2 = 3.6e6, 44.0095e-3, 2.016e-3
NAN = float("nan")
OUT, BAD = [], []


def P(s=""):
    OUT.append(s)
    print(s)


def tol_of(s):
    """half a unit of the last printed digit of the article value s (e.g. '19.5' -> 0.05, '1640' -> 5, '1.6e3' -> 50)."""
    m = re.fullmatch(r"(\d+)(?:\.(\d+))?(?:e(\d+))?", s)
    ip, dp, ex = m.group(1), m.group(2) or "", int(m.group(3) or 0)
    if dp:
        return 0.5 * 10 ** (ex - len(dp))
    z = len(ip) - len(ip.rstrip("0"))
    return 0.5 * 10 ** (ex + z)


def check(label, computed, printed, scale=1.0):
    """computed: list of floats; printed: article values as strings (same order); scale: factor applied to computed (e.g. 100 for %)."""
    vals = [c * scale for c in computed]
    ok = all(math.isfinite(v) and abs(v - float(p)) <= tol_of(p) * 1.0001 for v, p in zip(vals, printed))
    if not ok:
        BAD.append(label)
    P(f"| {label} | {' / '.join(f'{v:.4g}' for v in vals)} | {' / '.join(printed)} | {'ok' if ok else 'DIFFERS'} |")


def rows_csv(p):
    with open(p, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def fl(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return NAN


def jsonl(p):
    with open(p, encoding="utf-8") as f:
        return [json.loads(ln) for ln in f if ln.strip()]


def head(title):
    P(f"\n## {title}\n")
    P("| quantity | from the archived outputs | article | |")
    P("|---|---|---|---|")


# ================================================================================================ Table S11
head("Supplementary Table S11: cost floor per frequency (kWh/kg; ideal gas unless stated)")
FREQ = (20, 50, 100, 150, 200, 300, 500, 1000)
fb = {int(fl(r["f_kHz"])): r for r in rows_csv(REV / "wp17_vdw_esteso" / "data" / "floor_by_frequency_vdw.csv")}
w3 = {int(fl(r["f_kHz"])): r for r in rows_csv(REV / "wp3_energia" / "data" / "floor_refined_by_frequency.csv")}
h2 = defaultdict(list)
for r in rows_csv(REV / "wp17_vdw_esteso" / "data" / "b1_h2_map.csv"):
    h2[int(fl(r["f_kHz"]))].append(r)


def h2min(f, key):
    v = [fl(r[key]) for r in h2[f]]
    v = [x for x in v if math.isfinite(x) and x > 0]
    return min(v) if v else NAN


# * = without the cycle-by-cycle refinement (E_naive); dagger = y = 0.1 (wp3 refined grid, CO2 fraction free)
s11 = {"CO2 frozen ideal": (["27.4", "35.5", "26.9", "21.9", "23.8", "20.9", "21.8", "37.7"],
                            [fl(fb[20]["E_naive_fz_i"])] + [fl(fb[f]["E_cyc_fz_i"]) for f in (50, 100, 150)]
                            + [fl(w3[f]["co2_yfree_frozen"]) for f in (200, 300)] + [fl(fb[f]["E_cyc_fz_i"]) for f in (500, 1000)]),
       "CO2 frozen vdW (real density)": (["25.1", "25.6", "22.8", "19.9", "19.5", "20.0", "20.1", "30.8"], [fl(fb[f]["E_cyc_fz_V"]) for f in FREQ]),
       "CO2 rebound ideal": (["89.0", "73.8", "51.1", "70.9", "53.2", "53.8", "55.5", "283"], [fl(fb[f]["E_cyc_rb_i"]) for f in FREQ]),
       "H2 frozen ideal": (["654", "528", "440", "336", "284", "415", "583", "598"],
                           [h2min(20, "E_naive_fz_i")] + [h2min(f, "E_cyc_fz_i") for f in FREQ[1:-1]] + [h2min(1000, "E_naive_fz_i")]),
       "H2 rebound ideal": (["1.6e3", "1.4e3", "1.2e3", "8.0e2", "7.5e2", "1.3e3", "1.4e3", "2.6e3"],
                            [h2min(20, "E_naive_rb_i")] + [h2min(f, "E_cyc_rb_i") for f in FREQ[1:-1]] + [h2min(1000, "E_naive_rb_i")])}
for k, (printed, comp) in s11.items():
    check(f"{k}, {', '.join(map(str, FREQ))} kHz", comp, printed)

# ================================================================================================ beta = 1 runs (wp23) and calibrated beta (R2, c3)
rows = defaultdict(dict)                                   # beta -> tag -> run
for f in ("results_main.jsonl", "results_grid.jsonl", "results_yvar2.jsonl"):
    for r in jsonl(REV / "wp23_coupled_floor" / "data" / f):
        rows[1.0][r["tag"]] = r
for f in ("results_main.jsonl", "results_grid.jsonl", "results_yvar.jsonl"):
    for r in jsonl(CALC / "c3_beta_calibrato" / "data" / f):
        t, b = r["tag"].rsplit("|b", 1)
        rows[float(b)][t] = r
BETAS = sorted(rows)
# windows of beta for a CO/H2 ratio of 1.72 +/- 21% (Supplementary Table S6): frozen, rebound, coupled after the first cycle
WIN = {"ideal": {"fz": (0.89, 1.22), "rb": (0.45, 0.62), "c1": (0.45, 0.73)}, "vdw": {"fz": (0.85, 1.11), "rb": (0.56, 0.76), "c1": (0.63, 1.0)}}


def g(r, k):
    v = r.get(k) if r else None
    return v if isinstance(v, (int, float)) and math.isfinite(v) else NAN


def interp(fun, b):
    """log-log interpolation between the computed beta values"""
    for b0, b1 in zip(BETAS, BETAS[1:]):
        if b0 <= b <= b1:
            y0, y1 = fun(b0), fun(b1)
            if not (y0 > 0 and y1 > 0):
                return NAN
            t = math.log(b / b0) / math.log(b1 / b0)
            return math.exp(math.log(y0) + t * math.log(y1 / y0))
    return NAN


def window(fun, eos, sch):
    lo, hi = WIN[eos][sch]
    return sorted([interp(fun, max(lo, BETAS[0])), interp(fun, hi)])


EPS = 10e6 / (3500e6 * 26.5e3)                            # J per collapse of the scenario: 10 W/mL, 3500 bubbles per mL, 26.5 kHz
REF = {"ideal": "d|ideal|ref|Ar y0.2", "vdw": "d|vdw|ref|Ar y0.2"}
D = {"ideal": "P", "vdw": "V"}

head("Fig. 12 and Supplementary Table S8, frozen chemistry at beta = 1 (reference bubble: Ar-CO2, y = 0.2, 26.5 kHz, 1.2 atm, R0 = 4.5 um)")
r_i, r_v = rows[1.0][REF["ideal"]], rows[1.0][REF["vdw"]]
check("scenario E_AC: ideal; vdW; vdW at the ideal density", [EPS / (g(r_i, "n_fz_P") * M_CO2 * KWH), EPS / (g(r_v, "n_fz_V") * M_CO2 * KWH),
                                                              EPS / (g(r_v, "n_fz_P") * M_CO2 * KWH)], ["319", "292", "343"])
check("floor of the reference bubble: ideal; vdW; vdW at the ideal density", [g(r_i, "E_naive_fz_P"), g(r_v, "E_naive_fz_V"), g(r_v, "E_naive_fz_P")],
      ["34.4", "31.5", "37.0"])
amin = min(g(r, "E_cyc_fz_V") for t, r in rows[1.0].items() if t.startswith("a|vdw|"))
check("lowest vdW floor (12 best conditions and y variants; Fig. 12 band, Table S11)", [amin], ["19.5"])
near = [r for t, r in rows[1.0].items() if t.startswith("a|vdw|") and g(r, "E_cyc_fz_V") <= 1.03 * amin]
check("S8: excluded volume at the collapse, 300 kHz, 2 atm, R0 = 6 um: y = 0.2; y = 0.1",
      [g(rows[1.0]["a|vdw|300|2.0|6|y0.2"], "phi_max"), g(rows[1.0]["a|vdw|300|2.0|6|y0.1"], "phi_max")], ["0.39", "0.31"])
check(f"S8: the {len(near)} conditions within 3% of the lowest vdW floor: floor; phi; wall Mach number",
      [min(g(r, "E_cyc_fz_V") for r in near), max(g(r, "E_cyc_fz_V") for r in near), min(g(r, "phi_max") for r in near),
       max(g(r, "phi_max") for r in near), min(g(r, "Mach_max") for r in near), max(g(r, "Mach_max") for r in near)],
      ["19.5", "20.1", "0.31", "0.49", "0.25", "0.39"])

head("Supplementary Table S8 and Table 6: rebound and coupled kinetics at the calibrated beta")
for eos in ("ideal", "vdw"):
    t, d = REF[eos], D[eos]
    pr = {"ideal": (["1640", "8980"], ["1280", "8690"], ["138", "926"]), "vdw": (["1790", "7560"], ["1290", "5070"], ["139", "542"])}[eos]
    check(f"{eos}: scenario E_AC, rebound", window(lambda b: EPS / (g(rows[b].get(t), f"n_rb_{d}") * M_CO2 * KWH), eos, "rb"), pr[0])
    check(f"{eos}: scenario E_AC, coupled", window(lambda b: EPS / (g(rows[b].get(t), "cpl_dn_c1") * M_CO2 * KWH), eos, "c1"), pr[1])
    check(f"{eos}: floor of the reference bubble, coupled", window(lambda b: g(rows[b].get(t), "E_cpl_fresh"), eos, "c1"), pr[2])
    fz = g(rows[1.0][t], f"E_naive_fz_{d}")
    rat = {"ideal": (["4.0", "27"], ["2.7", "5.1"], ["3.6", "3.8"]), "vdw": (["4.4", "17"], ["2.9", "5.4"], ["3.2", "3.3"])}[eos]
    check(f"{eos}: coupled over frozen floor, reference bubble", window(lambda b: g(rows[b].get(t), "E_cpl_fresh") / fz, eos, "c1"), rat[0])
    for k, tg in enumerate((f"b|{eos}|300|3.18|5|CO", f"b|{eos}|300|3.18|5|H2")):
        fzz = g(rows[1.0][tg], f"E_naive_fz_{d}")
        check(f"{eos}: coupled over frozen floor, Henglein {'CO' if k == 0 else 'H2'}",
              window(lambda b: g(rows[b].get(tg), "E_cpl_fresh") / fzz, eos, "c1"), rat[1 + k])


def vmin(key, prod, pref=None):
    def f(b):
        v = [g(r, key) for tg, r in rows[b].items() if tg.split("|")[1] == "vdw" and r.get("product") == prod and (pref is None or tg.startswith(pref))]
        v = [x for x in v if x > 0]
        return min(v) if v else NAN
    return f


cmin = window(vmin("E_cpl_fresh", "CO"), "vdw", "c1")
check("vdW: coupled floor of CO2, minimum over 95 conditions (Table 6, S8)", cmin, ["68", "132"])
for tg, pr in (("c|vdw|140|1.727|14|H2", ["484", "702"]), ("c|vdw|150|3.2|20|H2", ["585", "671"]), ("c|vdw|200|1.5|8|H2", ["1120", "2070"])):
    check(f"vdW: coupled floor of H2, {tg.split('|')[2]} kHz", window(lambda b: g(rows[b].get(tg), "E_cpl_fresh"), "vdw", "c1"), pr)
rmin = window(vmin("E_naive_rb_V", "CO", "a|"), "vdw", "rb")
check("vdW: rebound floor of CO2, minimum; cycles 6-8 (Table 6, S8)", rmin + window(vmin("E_cyc_rb_V", "CO", "a|"), "vdw", "rb"),
      ["100", "251", "128", "349"])
check("vdW: rebound floor of H2, all cases, cycles 6-8 (S8)", window(vmin("E_cyc_rb_V", "H2"), "vdw", "rb"), ["1070", "1620"])
check("Table 6: rebound and coupled minima over the lowest frozen floor (19.5)", [rmin[0] / amin, rmin[1] / amin, cmin[0] / amin, cmin[1] / amin],
      ["5", "13", "3.5", "7"])

# ================================================================================================ H2 floors (S8)
head("Supplementary Table S8: floor of H2 (beta = 1; wp17 H2 map, per-cycle accounting)")
hm = {(r["mode"], r["accounting"], r["eos"], r["criterion"]): fl(r["E_min"]) for r in rows_csv(REV / "wp17_vdw_esteso" / "data" / "b1_h2_minima.csv")
      if r["set"] == "646"}
PER = "per ciclo"
for crit, lab in (("tutti", "all cases"), ("periodico (W max/min<=1.5)", "periodic cases")):
    pr = {"tutti": ["284", "261", "276", "746", "751"], "periodico (W max/min<=1.5)": ["452", "417", "445", "1098", "1152"]}[crit]
    check(f"{lab}: frozen ideal; vdW; vdW ideal density; rebound ideal; vdW ideal density",
          [hm[("frozen", PER, "ideale", crit)], hm[("frozen", PER, "vdW V", crit)], hm[("frozen", PER, "vdW P", crit)],
           hm[("rebound", PER, "ideale", crit)], hm[("rebound", PER, "vdW P", crit)]], pr)

# ================================================================================================ Hertz-Knudsen at the calibrated alpha_m (R2, c9)
head("Supplementary Table S8: Hertz-Knudsen evaporation at alpha_m = 0.07 and 0.13 (cavbubble_evap.py)")


def E_cyc(r, sp="CO"):
    """(W5+W6+W7)/((n5+n6+n7) M): energy per cycle over the yield of the deepest collapse of cycles 6-8 (as in the beta = 1 map)."""
    Ws = [r.get(f"W{k}") for k in (5, 6, 7)]
    ns = [r.get(f"{sp}_c{k}") for k in (5, 6, 7)]
    Tc = [r.get(f"Tc_c{k}") for k in (5, 6, 7)]
    if r.get("error") or any(x is None or not math.isfinite(x) for x in Ws + ns):
        return NAN
    n = sum(max(x, 0.0) for x in ns)
    if n <= 0 or max([t for t in Tc if t is not None] or [0.0]) <= 400:
        return NAN
    return sum(Ws) / (n * (M_CO2 if sp == "CO" else M_H2) * KWH)


top = jsonl(CALC / "c9_hk_alpha" / "data" / "floor_top12.jsonl")


def hk_min(eos, alpha, ys):
    v = [E_cyc(r) for r in top if r["job"]["eos"] == eos and r["job"]["alpha"] == alpha and round(r["job"]["comp"][3], 3) in ys]
    return min(x for x in v if math.isfinite(x))


check("minimum floor, ideal (y = 0.2): alpha 0.07; 0.13", [hk_min("ideal", 0.07, (0.2,)), hk_min("ideal", 0.13, (0.2,))], ["42.4", "16.0"])
check("minimum floor, vdW (y = 0.1-0.3): alpha 0.07; 0.13", [hk_min("vdw", 0.07, (0.1, 0.2, 0.3)), hk_min("vdw", 0.13, (0.1, 0.2, 0.3))], ["29.5", "14.8"])
# Fig. 10 cells: median over R0 = 3-10 um of max(eps_scaled, W)/(n M), cells with >= 3 active nuclei (Tmax >= 3000 K, yield > 0) out of >= 6
cells = defaultdict(list)
for r in jsonl(CALC / "c9_hk_alpha" / "data" / "floor_fig10.jsonl"):
    j = r["job"]
    if r.get("error") or j["eos"] != "vdw":
        continue
    W, n, Tm = r.get("W_J"), r.get("CO_naive"), r.get("Tmax")
    act = bool(W and n and n > 0 and W > 0 and Tm >= 3000)
    eps = 10.0 * (j["PA"] / 1.2) ** 2 / (3500.0 * j["f"] * 1e3)
    cells[(j["alpha"], j["f"], j["PA"])].append(max(eps, W) / (n * M_CO2 * KWH) if act else None)
med = defaultdict(list)
for (a, f, pa), lst in cells.items():
    act = [x for x in lst if x is not None]
    if len(act) >= 3 and len(lst) >= 6:
        med[a].append(statistics.median(act))
check("Fig. 10, minimum of the median (vdW): alpha 0.07; 0.13", [min(med[0.07]), min(med[0.13])], ["144", "67"])

# ================================================================================================ Table 6, other rows
head("Table 6: equation of state, mechanism, radial equation (beta = 1)")
cm = rows_csv(REV / "wp20_eos" / "data" / "C_minima.csv")
fzr = [fl(r["E_min"]) for r in cm if r["mode"] == "fz"]
check("equation of state: range over ideal, vdW, CS, PR (states V and P)", [min(fzr), max(fzr)], ["19.3", "23.2"])
check("equation of state: ideal; vdW (V, P)", [next(fl(r["E_min"]) for r in cm if r["mode"] == "fz" and r["eos"] == "ideal")]
      + sorted(fl(r["E_min"]) for r in cm if r["mode"] == "fz" and r["eos"] == "vdw"), ["21.8", "19.5", "21.8"])
mech = rows_csv(REV / "wp14_B1_meccanismi" / "data" / "summary_floor_mech.csv")
dev = lambda gas: max(max(abs(fl(r["ratio_min"]) - 1), abs(fl(r["ratio_max"]) - 1)) for r in mech if r["gas"] == gas and r["mode"] == "frozen")
P(f"| mechanism, frozen: largest change of the floor at the computed points, CO2; H2 | {100 * dev('CO2'):.2f}%; {100 * dev('H2'):.2f}% | < 3%; about 1% | "
  f"{'ok' if dev('CO2') < 0.03 and dev('H2') < 0.015 else 'DIFFERS'} |")
if not (dev("CO2") < 0.03 and dev("H2") < 0.015):
    BAD.append("mechanism")
reb = [fl(r["E_min"]) for r in mech if r["gas"] == "CO2" and r["mode"] == "replay" and r["eos"] == "vdw" and r["y"] == "0.2"]
check("mechanism: rebound floor, vdW (chemistry from the real and the ideal density), four mechanism variants", [min(reb), max(reb)], ["55", "77"])
st = {(r["set"], r["subset"]): r for r in rows_csv(REV / "wp16_B4_gilmore_pavimento" / "data" / "summary_stats.csv")}
gm = st[("co2_vdw", "robusti")]
check("Gilmore against Keller-Miksis, CO2 (vdW, robust points): lowest; highest change, %", [-fl(gm["dE_min"]), fl(gm["dE_max"])], ["14", "3"], 100.0)
gh = st[("h2_vdw", "tutti")]
check("Gilmore against Keller-Miksis, H2 (vdW, five points): lowest; highest change, %", [-fl(gh["dE_min"]), fl(gh["dE_max"])], ["4", "26"], 100.0)
txt = (REV / "wp17_vdw_esteso" / "data" / "b4_analysis_out.md").read_text(encoding="utf-8")
m05 = float(re.search(r"y = 0\.05: mediana ([\d.]+)", txt).group(1))
m04 = float(re.search(r"y = 0\.4: mediana ([\d.]+)", txt).group(1))
check("CO2 fraction: median ratio of the floor at y = 0.05 and 0.4 to y = 0.2", [m05, m04], ["2", "2.5"])
P("\nTransport row (+30 to +60%): Table (iv-bis) of `archive/W30/.../wp11_trasporto_T/data/floor_beta_table.md` (frozen floor at the recalibrated beta, "
  "gas or mean temperature against ambient: +31% to +60%).")

P(f"\n{len(BAD)} value(s) differ from the article." if BAD else "\nAll values agree with the article within the rounding of the printed values.")
for b in BAD:
    P(f"- {b}")
(HERE / "reproduce_numbers_out.md").write_text("# Energy numbers recomputed from the archived outputs\n" + "\n".join(OUT) + "\n", encoding="utf-8")
sys.exit(1 if BAD else 0)
