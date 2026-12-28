"""WP11: analisi dei run (data/*.jsonl) -> data/tables.md, data/summary_relative.csv, data/hen_metrics.csv, data/windows.csv.
Uso: python analyze.py   (python di cantera-env o qualunque python con numpy)"""
import csv
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
TMODES = ("ambient", "gas", "mean")
EOSS = ("ideal", "vdw")
M_CO2, KWH = 44.0095e-3, 3.6e6
TARGET, TOL = 1.72, 0.15
LO, HI = TARGET * (1 - TOL), TARGET * (1 + TOL)
out_lines = []


def P(s=""):
    out_lines.append(s)


def load(name):
    d = {}
    p = DATA / f"{name}.jsonl"
    if not p.exists():
        return d
    for line in open(p, encoding="utf-8"):
        r = json.loads(line)
        j = r["job"]
        d[(j["case"], j["eos"], j["tmode"])] = r
    return d


def f(x, n=4):
    if x is None or (isinstance(x, float) and not math.isfinite(x)):
        return "n/d"
    return f"{x:.{n}g}"


def pc(new, ref):
    if new is None or ref is None or not ref or not math.isfinite(new) or not math.isfinite(ref):
        return None
    return 100.0 * (new / ref - 1.0)


def fp(x):
    return "n/d" if x is None else f"{x:+.1f}%"


def dens_main(eos):
    return "P" if eos == "ideal" else "V"


rows_summary = []       # (gruppo, uscita, eos, tmode, valore, rel% vs ambient)


def add_summary(group, name, eos, vals):
    """vals: dict tmode -> valore (float)"""
    a = vals.get("ambient")
    for tm in TMODES:
        v = vals.get(tm)
        rows_summary.append(dict(group=group, output=name, eos=eos, tmode=tm, value=v, rel_pct=(pc(v, a) if tm != "ambient" else 0.0)))


# ------------------------------------------------------------------------------------------------------------------ (i) riferimento
ref = load("ref")
P("## (i) Tre bolle di riferimento (26.5 kHz, 1.2 atm, R0 4.5 um, 300 K)\n")
P("Valori assoluti; tra parentesi la variazione relativa rispetto a 'ambient'. Chimica: ideale = stato (T,P) (coincide con (T,V)); vdW = stato V (N/V reale; tra [] lo stato P). CO/H2 in mol per collasso (collasso piu' profondo dei 5 cicli).\n")
for eos in EOSS:
    P(f"### eos = {eos}\n")
    P("| caso | T di valutazione | Tmax (K) | Pmax (GPa) | Rmin (um) | y_H2O a Rmin | CO frozen | H2 frozen | CO rebound | H2 rebound |")
    P("|---|---|---|---|---|---|---|---|---|---|")
    for case in ("Ar_y0.2", "N2_y0.2", "CO2rich_y0.9"):
        base = ref.get((case, eos, "ambient"))
        for tm in TMODES:
            r = ref.get((case, eos, tm))
            if not r or not r["ok"]:
                P(f"| {case} | {tm} | FALLITO | | | | | | | |")
                continue
            d, c = r["dyn"], r["chem"]
            dm = dens_main(eos)
            vals = dict(Tmax=d["Tmax"], Pmax=d["Pmax_Pa"] / 1e9, Rmin=d["Rmin_um"], yH2O=d["yH2O_Rmin"], COfz=c[f"fz_{dm}"].get("CO"), H2fz=c[f"fz_{dm}"].get("H2"), COrb=c[f"rb_{dm}"].get("CO"),
                        H2rb=c[f"rb_{dm}"].get("H2"))
            if base and base["ok"]:
                bd, bc = base["dyn"], base["chem"]
                bv = dict(Tmax=bd["Tmax"], Pmax=bd["Pmax_Pa"] / 1e9, Rmin=bd["Rmin_um"], yH2O=bd["yH2O_Rmin"], COfz=bc[f"fz_{dm}"].get("CO"), H2fz=bc[f"fz_{dm}"].get("H2"), COrb=bc[f"rb_{dm}"].get("CO"),
                          H2rb=bc[f"rb_{dm}"].get("H2"))
            else:
                bv = {}
            cells = []
            for k in ("Tmax", "Pmax", "Rmin", "yH2O", "COfz", "H2fz", "COrb", "H2rb"):
                v = vals[k]
                s = f(v, 5 if k == "Tmax" else 4)
                if tm != "ambient":
                    s += f" ({fp(pc(v, bv.get(k)))})"
                if eos == "vdw" and k in ("COfz", "H2fz", "COrb", "H2rb"):
                    t = k.replace("fz", "").replace("rb", "")
                    tg = "fz" if "fz" in k else "rb"
                    vp = c[f"{tg}_P"].get(t)
                    s += f" [{f(vp, 3)}]"
                cells.append(s)
            P(f"| {case} | {tm} | " + " | ".join(cells) + " |")
            for k in ("Tmax", "Pmax", "Rmin", "yH2O", "COfz", "H2fz", "COrb", "H2rb"):
                pass
        P("|  |  |  |  |  |  |  |  |  |  |")
    P()
    for case in ("Ar_y0.2", "N2_y0.2", "CO2rich_y0.9"):
        for k, nm in (("Tmax", "Tmax"), ("Pmax", "Pmax"), ("Rmin", "Rmin"), ("yH2O", "vapour at Rmin"), ("COfz", "CO frozen"), ("H2fz", "H2 frozen"), ("COrb", "CO rebound"), ("H2rb", "H2 rebound")):
            vv = {}
            for tm in TMODES:
                r = ref.get((case, eos, tm))
                if r and r["ok"]:
                    d, c = r["dyn"], r["chem"]
                    dm = dens_main(eos)
                    vv[tm] = dict(Tmax=d["Tmax"], Pmax=d["Pmax_Pa"], Rmin=d["Rmin_um"], yH2O=d["yH2O_Rmin"], COfz=c[f"fz_{dm}"].get("CO"), H2fz=c[f"fz_{dm}"].get("H2"), COrb=c[f"rb_{dm}"].get("CO"),
                                  H2rb=c[f"rb_{dm}"].get("H2"))[k]
            if vv:
                add_summary("ref", f"{case}: {nm}", eos, vv)

# ------------------------------------------------------------------------------------------------------------------ (ii) Henglein
hen = load("hen")
hrows = []


def hen_series(eos, tm, beta, tg, dens):
    """y -> (CO, H2) per il trattamento tg ('fz'|'rb') e lo stato dens."""
    s = {}
    for (case, e, t), r in hen.items():
        if e != eos or t != tm or not r["ok"]:
            continue
        j = r["job"]
        if abs(j["beta"] - beta) > 1e-12:
            continue
        c = r["chem"].get(f"{tg}_{dens}", {})
        if "CO" in c:
            s[j["y"]] = (c["CO"], c["H2"], r["dyn"]["Tmax"])
    return dict(sorted(s.items()))


def peak(s, ymin=0.1):
    """Massimo del CO su y >= ymin: parabola in (y, ln CO) per i tre punti attorno al massimo discreto (se al bordo: valore discreto, flag)."""
    ys = [y for y in s if y >= ymin - 1e-12 and s[y][0] > 0]
    if len(ys) < 2:
        return None
    co = np.array([s[y][0] for y in ys])
    i = int(np.argmax(co))
    edge = i == 0 or i == len(ys) - 1
    if edge or len(ys) < 3:
        return dict(y=ys[i], CO=co[i], edge=True)
    xs, ls = np.array(ys[i - 1:i + 2]), np.log(co[i - 1:i + 2])
    a, b, c = np.polyfit(xs, ls, 2)
    if a >= 0:
        return dict(y=ys[i], CO=co[i], edge=False)
    yp = -b / (2 * a)
    yp = min(max(yp, xs[0]), xs[-1])
    return dict(y=float(yp), CO=float(np.exp(np.polyval([a, b, c], yp))), edge=False)


def yhalf(s):
    """y a cui H2(y)/H2(0) = 0.5 (interpolazione lineare in y, prima volta che scende sotto 0.5)."""
    if 0.0 not in s or s[0.0][1] <= 0:
        return None
    h0 = s[0.0][1]
    ys = sorted(s)
    for a, b in zip(ys[:-1], ys[1:]):
        ra, rb = s[a][1] / h0, s[b][1] / h0
        if ra >= 0.5 > rb:
            return a + (0.5 - ra) * (b - a) / (rb - ra)
    return None


hm = {}
for eos in EOSS:
    for tm in TMODES:
        for tg in ("fz", "rb"):
            for dens in (("P",) if eos == "ideal" else ("P", "V")):
                betas = sorted({r["job"]["beta"] for (c, e, t), r in hen.items() if e == eos and t == tm})
                for beta in betas:
                    s = hen_series(eos, tm, beta, tg, dens)
                    if 0.0 not in s or len(s) < 4:
                        continue
                    pk = peak(s)
                    ratio = pk["CO"] / s[0.0][1] if pk and s[0.0][1] > 0 else None
                    d = dict(eos=eos, tmode=tm, treat=tg, dens=dens, beta=beta, n_y=len(s), CO_max=pk["CO"] if pk else None, y_peak=pk["y"] if pk else None, peak_edge=pk["edge"] if pk else None,
                             H2_0=s[0.0][1], ratio=ratio, y_half=yhalf(s), Tmax_y0=s[0.0][2], Tmax_y0p2=s.get(0.2, (0, 0, None))[2], CO_y0p2=s.get(0.2, (None,))[0])
                    hm[(eos, tm, tg, dens, beta)] = d
                    hrows.append(d)
with open(DATA / "hen_metrics.csv", "w", newline="", encoding="utf-8") as fh:
    if hrows:
        w = csv.DictWriter(fh, fieldnames=list(hrows[0]))
        w.writeheader()
        w.writerows(hrows)


def window(eos, tm, tg, dens):
    pts = sorted((k[4], v["ratio"]) for k, v in hm.items() if k[:4] == (eos, tm, tg, dens) and v["ratio"] and v["ratio"] > 0)
    if len(pts) < 2:
        return None
    lb = np.log([p[0] for p in pts])
    lr = np.log([p[1] for p in pts])

    def inv(target):
        t = math.log(target)
        for i in range(len(pts) - 1):
            if (lr[i] - t) * (lr[i + 1] - t) <= 0 and lr[i] != lr[i + 1]:
                return math.exp(lb[i] + (t - lr[i]) * (lb[i + 1] - lb[i]) / (lr[i + 1] - lr[i])), ""
        if t < lr.min():
            i = int(np.argmin(lr)); j = i + 1 if i == 0 else i - 1
            return math.exp(lb[i] + (t - lr[i]) * (lb[j] - lb[i]) / (lr[j] - lr[i])), "*"
        i = int(np.argmax(lr)); j = i - 1 if i == len(lr) - 1 else i + 1
        return math.exp(lb[i] + (t - lr[i]) * (lb[j] - lb[i]) / (lr[j] - lr[i])), "*"
    (blo, fl1), (bhi, fl2), (b1, fl3) = inv(LO), inv(HI), inv(TARGET)
    r1 = np.exp(np.interp(0.0, lb, lr)) if lb.min() <= 0 <= lb.max() else None
    return dict(lo=blo, hi=bhi, centre=math.sqrt(blo * bhi), b172=b1, flag_lo=fl1, flag_hi=fl2, ratio_b1=r1, betas=[p[0] for p in pts], monotone=bool(np.all(np.diff(lr) > 0)))


P("## (ii) Henglein: 300 kHz, R0 5 um, 3.22 bar, 293.15 K, nucleo Ar-CO2 (+1e-4 N2), 5 cicli\n")
P("Convenzioni di WP2/WP2b: rapporto = CO_max / H2(y = 0), con CO_max = massimo su y >= 0.1 (parabola in ln CO sui 3 punti attorno al massimo della griglia); finestra = beta con rapporto in 1.72 +-15% (1.462-1.978), interpolazione log-log; '*' = estrapolata fuori dalla griglia di beta calcolata.\n")
ys_all = sorted({r["job"]["y"] for r in hen.values()})
betas_all = sorted({r["job"]["beta"] for r in hen.values()})
P(f"Griglia y: {ys_all}; griglia beta: {betas_all}.\n")

P("### Tmax(y) (K), beta = 1\n")
P("| eos | T di valutazione | " + " | ".join(f"y={y:g}" for y in ys_all) + " |")
P("|---|---|" + "---|" * len(ys_all))
for eos in EOSS:
    for tm in TMODES:
        cells = []
        for y in ys_all:
            r = hen.get((f"y={y:g}|b=1", eos, tm))
            if r and r["ok"]:
                v = r["dyn"]["Tmax"]
                b = hen.get((f"y={y:g}|b=1", eos, "ambient"))
                s = f"{v:.0f}"
                if tm != "ambient" and b and b["ok"]:
                    s += f" ({fp(pc(v, b['dyn']['Tmax']))})"
                cells.append(s)
            else:
                cells.append("n/d")
        P(f"| {eos} | {tm} | " + " | ".join(cells) + " |")
P()
for eos in EOSS:
    for y in ys_all:
        vv = {tm: hen[(f"y={y:g}|b=1", eos, tm)]["dyn"]["Tmax"] for tm in TMODES if (f"y={y:g}|b=1", eos, tm) in hen and hen[(f"y={y:g}|b=1", eos, tm)]["ok"]}
        if vv:
            add_summary("hen_b1", f"Henglein b=1 Tmax(y={y:g})", eos, vv)

P("### Tmax(y = 0.2) (K) e vapore al collasso al variare di beta\n")
P("| eos | T di valutazione | " + " | ".join(f"beta={b:g}" for b in betas_all) + " |")
P("|---|---|" + "---|" * len(betas_all))
for eos in EOSS:
    for tm in TMODES:
        cells = []
        for b in betas_all:
            r = hen.get((f"y=0.2|b={b:g}", eos, tm))
            cells.append(f"{r['dyn']['Tmax']:.0f} / {r['dyn']['yH2O_Rmin']:.3f}" if r and r["ok"] else "n/d")
        P(f"| {eos} | {tm} | " + " | ".join(cells) + " |")
P("\n(valori: Tmax K / frazione molare di vapore a Rmin)\n")

for tg, nm in (("fz", "frozen"), ("rb", "rebound")):
    P(f"### Metriche di calibrazione, {nm}\n")
    P("CO_max (mol), y del picco, H2(y=0) (mol), rapporto CO_max/H2(0), y(H2/2). Tra parentesi: variazione relativa rispetto a 'ambient' (stesso eos, stato, beta). '!' = picco sul bordo della griglia y.\n")
    P("| eos / stato | T di valutazione | beta | CO_max | y picco | H2(0) | CO_max/H2(0) | y(H2/2) |")
    P("|---|---|---|---|---|---|---|---|")
    for eos in EOSS:
        for dens in (("P",) if eos == "ideal" else ("V", "P")):
            for beta in betas_all:
                for tm in TMODES:
                    d = hm.get((eos, tm, tg, dens, beta))
                    if not d:
                        continue
                    a = hm.get((eos, "ambient", tg, dens, beta))
                    rel = (lambda k: fp(pc(d[k], a[k])) if (a and tm != "ambient") else "")
                    ypk = f"{d['y_peak']:.3f}" + ("!" if d["peak_edge"] else "")
                    dy = f" ({d['y_peak'] - a['y_peak']:+.3f})" if (a and tm != "ambient" and a["y_peak"] is not None) else ""
                    yh = f"{d['y_half']:.3f}" if d["y_half"] is not None else "n/d"
                    dyh = f" ({d['y_half'] - a['y_half']:+.3f})" if (a and tm != "ambient" and a["y_half"] is not None and d["y_half"] is not None) else ""
                    P(f"| {eos} {dens if eos == 'vdw' else ''} | {tm} | {beta:g} | {f(d['CO_max'], 3)} {rel('CO_max')} | {ypk}{dy} | {f(d['H2_0'], 3)} {rel('H2_0')} | {f(d['ratio'], 3)} {rel('ratio')} | {yh}{dyh} |")
    P()

wrows = []
P("### Finestre di beta compatibili con CO_max/H2(0) = 1.72 +-15%\n")
P("| trattamento | eos / stato | T di valutazione | finestra beta | centro (media geometrica) | beta con rapporto 1.72 | rapporto a beta = 1 (interp.) | betas usati |")
P("|---|---|---|---|---|---|---|---|")
for tg, nm in (("fz", "frozen"), ("rb", "rebound")):
    for eos in EOSS:
        for dens in (("P",) if eos == "ideal" else ("V", "P")):
            for tm in TMODES:
                w = window(eos, tm, tg, dens)
                if not w:
                    continue
                wrows.append(dict(treat=tg, eos=eos, dens=dens, tmode=tm, lo=w["lo"], hi=w["hi"], centre=w["centre"], b172=w["b172"], flag_lo=w["flag_lo"], flag_hi=w["flag_hi"], ratio_b1=w["ratio_b1"],
                                  monotone=w["monotone"]))
                P(f"| {nm} | {eos} {dens if eos == 'vdw' else ''} | {tm} | {w['lo']:.3f}{w['flag_lo']} - {w['hi']:.3f}{w['flag_hi']} | {w['centre']:.3f} | {w['b172']:.3f} | {f(w['ratio_b1'], 3)} | {','.join(f'{b:g}' for b in w['betas'])}{'' if w['monotone'] else ' (NON monotono)'} |")
P()
with open(DATA / "windows.csv", "w", newline="", encoding="utf-8") as fh:
    if wrows:
        w = csv.DictWriter(fh, fieldnames=list(wrows[0]))
        w.writeheader()
        w.writerows(wrows)

# spostamento della finestra rispetto ad ambient
P("### Spostamento della finestra di beta rispetto a 'ambient'\n")
P("| trattamento | eos / stato | T di valutazione | centro | centro / centro(ambient) | bordo basso / ambient | bordo alto / ambient |")
P("|---|---|---|---|---|---|---|")
for r in wrows:
    if r["tmode"] == "ambient":
        continue
    a = next((x for x in wrows if (x["treat"], x["eos"], x["dens"], x["tmode"]) == (r["treat"], r["eos"], r["dens"], "ambient")), None)
    if a:
        P(f"| {'frozen' if r['treat'] == 'fz' else 'rebound'} | {r['eos']} {r['dens'] if r['eos'] == 'vdw' else ''} | {r['tmode']} | {r['centre']:.3f} | {r['centre'] / a['centre']:.3f} | {r['lo'] / a['lo']:.3f} | {r['hi'] / a['hi']:.3f} |")
P()
# riepilogo per summary_relative: valori a beta = 1
for eos in EOSS:
    for tg in ("fz", "rb"):
        dens = dens_main(eos)
        for key, nm in (("CO_max", "CO_max"), ("H2_0", "H2(0)"), ("ratio", "CO_max/H2(0)"), ("y_peak", "y peak CO"), ("y_half", "y(H2/2)")):
            vv = {tm: hm[(eos, tm, tg, dens, 1.0)][key] for tm in TMODES if (eos, tm, tg, dens, 1.0) in hm and hm[(eos, tm, tg, dens, 1.0)][key] is not None}
            if vv:
                add_summary("hen_b1", f"Henglein b=1 {nm} {'frozen' if tg == 'fz' else 'rebound'} ({dens})", eos, vv)
        vv = {r["tmode"]: r["centre"] for r in wrows if (r["treat"], r["eos"], r["dens"]) == (tg, eos, dens)}
        if vv:
            add_summary("window", f"window centre beta {'frozen' if tg == 'fz' else 'rebound'} ({dens})", eos, vv)

# valori al beta calibrato (centro della finestra, ricalibrando ciascuna scelta di T): quanto cambiano le uscite se beta viene ricalibrato su 1.72
def at_beta(eos, tm, tg, dens, key, beta, loglog=True):
    pts = sorted((k[4], v[key]) for k, v in hm.items() if k[:4] == (eos, tm, tg, dens) and v[key] is not None and (v[key] > 0 or not loglog))
    if len(pts) < 2:
        return None
    lb = np.log([p[0] for p in pts])
    v = np.array([p[1] for p in pts])
    y = np.log(v) if loglog else v
    r = float(np.interp(math.log(beta), lb, y))
    return math.exp(r) if loglog else r


P("### Uscite al beta ricalibrato (centro della finestra di ciascuna scelta di T; interpolazione in ln beta)" + chr(10))
P("Ogni riga e' ricalibrata separatamente (beta_cal = centro della finestra della stessa eos/stato/trattamento/T di valutazione). Variazioni relative rispetto a 'ambient' ricalibrato (stesso eos/stato/trattamento). CO_max = CO per collasso al picco (il costo specifico del CO e' ~ 1/CO_max)." + chr(10))
P("| trattamento | eos / stato | T di valutazione | beta_cal | CO_max | y picco | H2(0) | y(H2/2) | Tmax(y=0.2) (K) |")
P("|---|---|---|---|---|---|---|---|---|")
for tg, nm in (("fz", "frozen"), ("rb", "rebound")):
    for eos in EOSS:
        for dens in (("P",) if eos == "ideal" else ("V", "P")):
            ref_vals = None
            for tm in TMODES:
                w = next((x for x in wrows if (x["treat"], x["eos"], x["dens"], x["tmode"]) == (tg, eos, dens, tm)), None)
                if not w:
                    continue
                bc = w["centre"]
                vals = dict(CO_max=at_beta(eos, tm, tg, dens, "CO_max", bc), y_peak=at_beta(eos, tm, tg, dens, "y_peak", bc, False), H2_0=at_beta(eos, tm, tg, dens, "H2_0", bc),
                            y_half=at_beta(eos, tm, tg, dens, "y_half", bc, False), Tmax=at_beta(eos, tm, tg, dens, "Tmax_y0p2", bc, False))
                if tm == "ambient":
                    ref_vals = vals
                def cc(k, n=4, absd=False):
                    v = vals[k]
                    if v is None:
                        return "n/d"
                    s_ = f(v, n)
                    if tm != "ambient" and ref_vals and ref_vals.get(k) is not None:
                        s_ += f" ({v - ref_vals[k]:+.3f})" if absd else f" ({fp(pc(v, ref_vals[k]))})"
                    return s_
                P(f"| {nm} | {eos} {dens if eos == 'vdw' else ''} | {tm} | {bc:.3f} | {cc('CO_max', 3)} | {cc('y_peak', 3, True)} | {cc('H2_0', 3)} | {cc('y_half', 3, True)} | {cc('Tmax', 5)} |")
                if tm != "ambient" and ref_vals:
                    for k, nme in (("CO_max", "CO_max"), ("H2_0", "H2(0)"), ("Tmax", "Tmax(y=0.2)")):
                        if vals[k] is not None and ref_vals.get(k) is not None:
                            rows_summary.append(dict(group="at_beta_cal", output=f"{nme} {nm} ({dens})", eos=eos, tmode=tm, value=vals[k], rel_pct=pc(vals[k], ref_vals[k])))
P()

# ------------------------------------------------------------------------------------------------------------------ (iii) Merouani
mer = load("mer")
P("## (iii) Merouani 1 W/cm2, Ar, 140 kHz, R0 5 um, 293.15 K: primo collasso\n")
P("| eos | T di valutazione | Tmax (K) | Pmax (atm) | Rmin (um) | vapore a Rmin | Rmax/R0 | T a Rmin (K) | Mach max |")
P("|---|---|---|---|---|---|---|---|---|")
for eos in EOSS:
    for tm in TMODES:
        r = mer.get(("Merouani_140kHz", eos, tm))
        b = mer.get(("Merouani_140kHz", eos, "ambient"))
        if not r or not r["ok"]:
            continue
        d, bd = r["first"], b["first"] if b and b["ok"] else None
        def cell(k, n=5):
            s = f(d[k], n)
            if bd and tm != "ambient":
                s += f" ({fp(pc(d[k], bd[k]))})"
            return s
        P(f"| {eos} | {tm} | {cell('Tmax_K')} | {cell('Pmax_atm')} | {cell('Rmin_um')} | {cell('yH2O')} | {cell('Rmax_R0')} | {cell('T_at_min_K')} | {f(d['mach_max'], 3)} |")
for eos in EOSS:
    for k, nm in (("Tmax_K", "Tmax"), ("yH2O", "vapour"), ("Pmax_atm", "Pmax"), ("Rmin_um", "Rmin")):
        vv = {tm: mer[("Merouani_140kHz", eos, tm)]["first"][k] for tm in TMODES if ("Merouani_140kHz", eos, tm) in mer and mer[("Merouani_140kHz", eos, tm)]["ok"]}
        if vv:
            add_summary("merouani", f"Merouani 140 kHz first collapse: {nm}", eos, vv)
P()

# ------------------------------------------------------------------------------------------------------------------ (iv) pavimento
fl = load("floor")
P("## (iv) Punto del pavimento: 300 kHz, 2 atm, R0 6 um, Ar-CO2 y = 0.1, 300 K, 8 cicli (cicli 5-7)\n")
P("W = media sui cicli 5-7 di |oint P_inf dV - P0 DeltaV|; resa per ciclo n_k = CO del collasso piu' profondo del ciclo k (frozen/rebound); E_floor = (W5+W6+W7)/((n5+n6+n7) M_CO2) in kWh/kg (come WP3b). Ideale: stato P = V.\n")
P("| eos / stato | T di valutazione | Tmax (K) | W (J/ciclo) | resa frozen (mol/ciclo, media) | E_floor frozen (kWh/kg) | resa rebound (mol) | E_floor rebound (kWh/kg) |")
P("|---|---|---|---|---|---|---|---|")
floor_vals = {}
for eos in EOSS:
    for dens in (("P",) if eos == "ideal" else ("V", "P")):
        for tm in TMODES:
            r = fl.get(("floor_300kHz_2atm_R6_y0.1", eos, tm))
            if not r or not r["ok"]:
                continue
            W = r["W"]
            res = {}
            for tg in ("fz", "rb"):
                ns = [r["cyc"][str(k)]["chem"].get(f"{tg}_{dens}", {}).get("CO") for k in (5, 6, 7)]
                if any(n is None for n in ns):
                    res[tg] = (None, None)
                else:
                    res[tg] = (float(np.mean(ns)), sum(W) / (sum(ns) * M_CO2 * KWH))
            floor_vals[(eos, dens, tm)] = dict(W=float(np.mean(W)), Tmax=r["dyn"]["Tmax"], nfz=res["fz"][0], Efz=res["fz"][1], nrb=res["rb"][0], Erb=res["rb"][1], Wspread=max(W) / min(W))
for (eos, dens, tm), v in floor_vals.items():
    b = floor_vals.get((eos, dens, "ambient"))
    def c(k, n=4):
        s = f(v[k], n)
        if b and tm != "ambient" and b[k] is not None and v[k] is not None:
            s += f" ({fp(pc(v[k], b[k]))})"
        return s
    P(f"| {eos} {dens if eos == 'vdw' else ''} | {tm} | {c('Tmax', 5)} | {c('W')} | {c('nfz')} | {c('Efz')} | {c('nrb')} | {c('Erb')} |")
P()
for eos in EOSS:
    dens = dens_main(eos)
    for k, nm in (("W", "W"), ("nfz", "CO per cycle frozen"), ("Efz", "E_floor frozen"), ("nrb", "CO per cycle rebound"), ("Erb", "E_floor rebound"), ("Tmax", "Tmax")):
        vv = {tm: floor_vals[(eos, dens, tm)][k] for tm in TMODES if (eos, dens, tm) in floor_vals and floor_vals[(eos, dens, tm)][k] is not None}
        if vv:
            add_summary("floor", f"floor point: {nm} ({dens})", eos, vv)

# ------------------------------------------------------------------------------------------------------------------ scomposizione
dec = []
p = DATA / "decomp.jsonl"
if p.exists():
    dec = [json.loads(l) for l in open(p, encoding="utf-8")]
if dec:
    P("## Scomposizione: T di valutazione applicata solo alla conducibilita' (lam, eta, phi) o solo alla diffusivita' del vapore (D)\n")
    P("| caso | eos | T di valutazione | parti | Tmax (K) | Pmax (GPa) | Rmin (um) | vapore a Rmin |")
    P("|---|---|---|---|---|---|---|---|")
    for r in dec:
        P(f"| {r['case']} | {r['eos']} | {r['tmode']} | {r['parts']} | {r['Tmax']:.0f} | {r['Pmax_Pa'] / 1e9:.3f} | {r['Rmin_um']:.4f} | {r['yH2O_Rmin']:.4f} |")
    P()

import re
for _r in rows_summary:
    _r["output"] = re.sub(r" \((P|V)\)$", "", _r["output"])
with open(DATA / "summary_relative.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=["group", "output", "eos", "tmode", "value", "rel_pct"])
    w.writeheader()
    w.writerows(rows_summary)

# tabella riassuntiva compatta
P("## Tabella riassuntiva: variazione relativa rispetto a 'ambient' (%)\n")
P("(per le uscite di posizione, y del picco e y(H2/2), la variazione relativa e' comunque riportata come percentuale del valore ambient; i valori assoluti sono in summary_relative.csv)\n")
P("| gruppo | uscita | ideale: gas | ideale: mean | vdW: gas | vdW: mean |")
P("|---|---|---|---|---|---|")
keys = list(dict.fromkeys((r["group"], r["output"]) for r in rows_summary))
for g, o in keys:
    cells = []
    for eos in EOSS:
        for tm in ("gas", "mean"):
            x = next((r for r in rows_summary if (r["group"], r["output"], r["eos"], r["tmode"]) == (g, o, eos, tm)), None)
            cells.append(fp(x["rel_pct"]) if x and x["rel_pct"] is not None else "n/d")
    P(f"| {g} | {o} | " + " | ".join(cells) + " |")

(DATA / "tables.md").write_text("\n".join(out_lines), encoding="utf-8")
print("scritto", DATA / "tables.md", len(out_lines), "righe")
