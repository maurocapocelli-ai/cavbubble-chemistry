"""WP10: tabelle KM contro Gilmore da data/g_*.csv. Scrive data/g_compare.csv (una riga per caso x eos x metrica), data/g_threshold.md, data/g_tables.md.
Uso: python analyze_g.py"""
import csv
import math
from pathlib import Path

import numpy as np

D = Path(__file__).resolve().parent.parent / "data"
KWH, M_CO2, M_H2 = 3.6e6, 44.0095e-3, 2.016e-3


def load(name):
    p = D / name
    if not p.exists():
        return []
    rows = list(csv.DictReader(open(p, encoding="utf-8")))
    for r in rows:
        for k, v in r.items():
            if v in ("True", "False"):
                r[k] = v == "True"
            else:
                try:
                    r[k] = float(v)
                except (ValueError, TypeError):
                    pass
    return rows


def wrap(x):
    return (x + 0.5) % 1.0 - 0.5


def rel(g, k):
    if not all(isinstance(x, float) and math.isfinite(x) for x in (g, k)) or k == 0:
        return None
    return g / k - 1


def pct(x):
    return "-" if x is None else f"{100 * x:+.1f}%"


def fm(x, f="{:.4g}"):
    return "-" if x is None or not isinstance(x, (int, float)) or (isinstance(x, float) and not math.isfinite(x)) else f.format(x)


COMP = []


def add(group, case, eos, metric, km, g, mach, extra=None):
    small = metric.split("_")[0] in ("CO", "H2") and isinstance(km, float) and abs(km) < 1e-17 and group in ("ref", "henglein", "floor")
    COMP.append(dict(group=group, case=case, eos=eos, metric=metric, km=km, gil=g, rel=None if (metric == "dt_min_ns" or small) else rel(g, km), mach_km=mach, small_yield=small, **(extra or {})))


def pair(rows):
    d = {}
    for r in rows:
        d.setdefault((r["case"], r["eos"]), {})[r["liq"]] = r
    return d


def fcyc(r, mode, d):
    ns = [r.get(f"CO_{mode}_{d}_c{k}") for k in (5, 6, 7)]
    if any(not isinstance(n, float) or not math.isfinite(n) for n in ns):
        return None
    ns = [max(n, 0.0) for n in ns]
    if sum(ns) <= 0:
        return None
    return (r["W5"] + r["W6"] + r["W7"]) / (sum(ns) * M_CO2 * KWH)


def main():
    T = []
    for grp in ("ref", "henglein", "merouani", "authier", "sweep"):
        dyn, chem = load(f"g_{grp}_dyn.csv"), load(f"g_{grp}_chem.csv")
        if not dyn:
            continue
        P = pair([r for r in dyn if not r.get("error")])
        PC = {}
        for r in chem:
            PC.setdefault((r["case"], r["eos"]), {}).setdefault(r["liq"], {})[r["treat"]] = r
        T.append(f"## {grp}: KM contro Gilmore (variazione relativa Gilmore/KM - 1)\n")
        T.append("| caso | eos | Mach KM | Mach G (c a parete) | Tmax KM -> G | Pmax GPa KM -> G | Rmin um KM -> G | dt_min (ns) | y_H2O al Rmin | CO fz | H2 fz | CO rb | H2 rb |\n|" + "---|" * 13)

        def sk(kv):
            c = kv[0][0]
            if grp == "henglein":
                return (float(c[2:]), kv[0][1])
            if grp == "sweep":
                return (float(c[3:]), kv[0][1])
            return (c, kv[0][1])
        for (case, eos), d in sorted(P.items(), key=sk):
            if "km" not in d or "gilmore" not in d:
                continue
            k, g = d["km"], d["gilmore"]
            mach = k["mach_max"]
            per_ns = 1e9 / (k["f_kHz"] * 1e3)
            dtn = wrap(g["tmin_phase"] - k["tmin_phase"]) * per_ns
            if grp == "merouani":
                Tk, Tg, Pk, Pg = k["first_Tmax_K"], g["first_Tmax_K"], k["first_Pmax_atm"] * 101325 / 1e9, g["first_Pmax_atm"] * 101325 / 1e9
                Rk, Rg, yk, yg, mach = k["first_Rmin_um"], g["first_Rmin_um"], k["first_yH2O"], g["first_yH2O"], k["first_mach_max"]
                dtn = (g["first_t_min_us"] - k["first_t_min_us"]) * 1e3
            else:
                Tk, Tg, Pk, Pg, Rk, Rg, yk, yg = k["Tmax_K"], g["Tmax_K"], k["Pmax_GPa"], g["Pmax_GPa"], k["Rmin_um"], g["Rmin_um"], k["yH2O_Rmin"], g["yH2O_Rmin"]
            for met, a, b in (("Tmax", Tk, Tg), ("Pmax", Pk, Pg), ("Rmin", Rk, Rg), ("yH2O_min", yk, yg)):
                add(grp, case, eos, met, a, b, mach, dict(mach_g_wall=g["mach_wall_max"]))
            add(grp, case, eos, "dt_min_ns", 0.0, dtn, mach)
            row = [case, eos, fm(mach, "{:.2f}"), fm(g["mach_wall_max"], "{:.2f}"), f"{Tk:.0f} -> {Tg:.0f} ({pct(rel(Tg, Tk))})", f"{Pk:.3g} -> {Pg:.3g} ({pct(rel(Pg, Pk))})",
                   f"{Rk:.3g} -> {Rg:.3g} ({pct(rel(Rg, Rk))})", fm(dtn, "{:+.1f}"), f"{yk:.3f} -> {yg:.3f}"]
            cc = PC.get((case, eos), {})
            for treat in ("frozen", "replay"):
                for sp in ("CO", "H2"):
                    try:
                        a, b = cc["km"][treat][sp], cc["gilmore"][treat][sp]
                        add(grp, case, eos, f"{sp}_{'frozen' if treat == 'frozen' else 'rebound'}", a, b, mach)
                        row.append(f"{a:.3g} -> {b:.3g} ({pct(rel(b, a))})")
                    except (KeyError, TypeError):
                        row.append("-")
            T.append("| " + " | ".join(row) + " |")
        T.append("")
    # ---- Henglein: forma delle curve
    chem = load("g_henglein_chem.csv")
    if chem:
        T.append("## Henglein: forma delle curve in y (griglia 0-0.5 passo 0.05)\n")
        T.append("| liq | eos | trattamento | y(CO max) griglia | y(CO max) raffinato (parabola) | y(H2/2) | CO_max/H2(0) | CO_max (mol) | H2(0) (mol) |\n|" + "---|" * 9)
        met = {}
        for liq in ("km", "gilmore"):
            for eos in ("ideal", "vdw"):
                for treat in ("frozen", "replay"):
                    sel = {}
                    for r in chem:
                        if r["liq"] == liq and r["eos"] == eos and r["treat"] == treat:
                            sel[float(r["case"][2:])] = r
                    ys = sorted(sel)
                    if len(ys) < 5:
                        continue
                    co = np.array([sel[y]["CO"] if isinstance(sel[y].get("CO"), float) else np.nan for y in ys])
                    h2 = np.array([sel[y]["H2"] if isinstance(sel[y].get("H2"), float) else np.nan for y in ys])
                    i = int(np.nanargmax(co)); ypk = ys[i]; ref = ypk
                    if 0 < i < len(ys) - 1:
                        c = np.polyfit(ys[i - 1:i + 2], co[i - 1:i + 2], 2)
                        if c[0] < 0:
                            ref = -c[1] / (2 * c[0])
                    rat = h2 / h2[0]
                    yh = None
                    for j in range(1, len(ys)):
                        if rat[j] <= 0.5 < rat[j - 1]:
                            yh = ys[j - 1] + (0.5 - rat[j - 1]) * (ys[j] - ys[j - 1]) / (rat[j] - rat[j - 1]); break
                    m = dict(ypk=ypk, ypk_ref=ref, yhalf=yh, ratio=float(np.nanmax(co) / h2[0]), COmax=float(np.nanmax(co)), H20=float(h2[0]))
                    met[(liq, eos, treat)] = m
                    T.append(f"| {liq} | {eos} | {treat} | {ypk:.2f} | {ref:.3f} | {fm(yh, '{:.3f}')} | {m['ratio']:.3g} | {m['COmax']:.3e} | {m['H20']:.3e} |")
        T.append("")
        dynh = load("g_henglein_dyn.csv")
        for eos in ("ideal", "vdw"):
            mach_h = [r["mach_max"] for r in dynh if r["liq"] == "km" and r["eos"] == eos and isinstance(r.get("mach_max"), float)]
            for treat in ("frozen", "replay"):
                if ("km", eos, treat) in met and ("gilmore", eos, treat) in met:
                    a, b = met[("km", eos, treat)], met[("gilmore", eos, treat)]
                    mmax = max(mach_h) if mach_h else None
                    tr = "frozen" if treat == "frozen" else "rebound"
                    for lab, ka, kb in (("y(CO max)", "ypk_ref", "ypk_ref"), ("y(H2/2)", "yhalf", "yhalf"), ("CO_max/H2(0)", "ratio", "ratio"), ("CO_max", "COmax", "COmax"), ("H2(0)", "H20", "H20")):
                        add("henglein_shape", "scan y", eos, f"{lab}_{tr}", a[ka], b[kb], mmax)
    # ---- sensibilita'
    full = load("g_ref_full_dyn.csv")
    if full:
        base = {(r["case"], r["eos"], r["liq"]): r for r in load("g_ref_dyn.csv")}
        T.append("## Sensibilita': Gilmore completo (gilmore_full) e Gilmore con B per c0 = 1481 m/s, contro KM e Gilmore base\n")
        T.append("| caso | eos | variante | Tmax | Pmax GPa | Rmin um | Mach G (parete) |\n|---|---|---|---|---|---|---|")
        for r in full:
            c0 = r["case"].split("|")[0]
            kb, gb = base.get((c0, r["eos"], "km")), base.get((c0, r["eos"], "gilmore"))
            var = "gilmore_full" if r["liq"] == "gilmore_full" else "gilmore B(c0=1481)"
            if kb and gb and not r.get("error"):
                T.append(f"| {c0} | {r['eos']} | {var} | {r['Tmax_K']:.0f} (KM {kb['Tmax_K']:.0f}, G {gb['Tmax_K']:.0f}) | {r['Pmax_GPa']:.3g} (KM {kb['Pmax_GPa']:.3g}, G {gb['Pmax_GPa']:.3g}) | {r['Rmin_um']:.3g} (KM {kb['Rmin_um']:.3g}, G {gb['Rmin_um']:.3g}) | {r['mach_wall_max']:.2f} |")
                for met_, key in (("Tmax", "Tmax_K"), ("Pmax", "Pmax_GPa"), ("Rmin", "Rmin_um")):
                    add("sens", c0, r["eos"], f"{met_}[{var}]", gb[key], r[key], kb["mach_max"])
        T.append("")
    # ---- pavimento
    fl = load("g_floor.csv")
    if fl:
        T.append("## Punti del pavimento (8 cicli, W medio cicli 5-7, CO2 -> CO; E in kWh/kg per ciclo; vdW: stato chimico V, ideale: P)\n")
        T.append("| punto | eos | Mach KM | Tmax KM -> G | Pmax GPa KM -> G | Rmin um | dt_min ns | W (J) KM -> G | CO fz naive | E_floor frozen KM -> G | E_floor rebound KM -> G |\n|" + "---|" * 11)
        grp = {}
        for r in fl:
            grp.setdefault((r["label"], r["eos"]), {})[r["liq"]] = r
        for (lab, eos), d in grp.items():
            if "km" not in d or "gilmore" not in d:
                continue
            k, g = d["km"], d["gilmore"]
            dd = "P" if eos == "ideal" else "V"
            ek, eg, rk, rg = fcyc(k, "fz", dd), fcyc(g, "fz", dd), fcyc(k, "rb", dd), fcyc(g, "rb", dd)
            per_ns = 1e9 / (k["f_kHz"] * 1e3)
            dtn = wrap(g["tmin_phase"] - k["tmin_phase"]) * per_ns
            mach = k["max_Mach"]
            for met_, a, b in (("Tmax", k["Tmax_K"], g["Tmax_K"]), ("Pmax", k["Pmax_Pa"] / 1e9, g["Pmax_Pa"] / 1e9), ("Rmin", k["Rmin_um"], g["Rmin_um"]), ("W", k["W_J"], g["W_J"]),
                               ("E_floor_frozen", ek, eg), ("E_floor_rebound", rk, rg), ("CO_frozen", k.get(f"CO_fz_{dd}"), g.get(f"CO_fz_{dd}")),
                               ("CO_rebound", k.get(f"CO_rb_{dd}"), g.get(f"CO_rb_{dd}")), ("H2_frozen", k.get(f"H2_fz_{dd}"), g.get(f"H2_fz_{dd}"))):
                add("floor", lab, eos, met_, a, b, mach)
            add("floor", lab, eos, "dt_min_ns", 0.0, dtn, mach)
            T.append(f"| {lab} | {eos} | {mach:.2f} | {k['Tmax_K']:.0f} -> {g['Tmax_K']:.0f} ({pct(rel(g['Tmax_K'], k['Tmax_K']))}) | {k['Pmax_Pa'] / 1e9:.3g} -> {g['Pmax_Pa'] / 1e9:.3g} ({pct(rel(g['Pmax_Pa'], k['Pmax_Pa']))}) | "
                     f"{k['Rmin_um']:.3g} -> {g['Rmin_um']:.3g} | {dtn:+.1f} | {k['W_J']:.4g} -> {g['W_J']:.4g} ({pct(rel(g['W_J'], k['W_J']))}) | {fm(k.get(f'CO_fz_{dd}'), '{:.3g}')} -> {fm(g.get(f'CO_fz_{dd}'), '{:.3g}')} | "
                     f"{fm(ek)} -> {fm(eg)} ({pct(rel(eg, ek))}) | {fm(rk)} -> {fm(rg)} ({pct(rel(rg, rk))}) |")
        T.append("")
    keys = list(dict.fromkeys(k for r in COMP for k in r))
    with open(D / "g_compare.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(COMP)
    S = ["# Soglie di Mach (variazione relativa Gilmore/KM contro Mach massimo di KM della stessa run)\n"]
    for met_ in ("Tmax", "Pmax", "Rmin", "CO_frozen", "H2_frozen", "CO_rebound", "H2_rebound", "W", "E_floor_frozen"):
        pts = sorted([(r["mach_km"], r["rel"], r["group"], r["case"], r["eos"]) for r in COMP if r["metric"] == met_ and r["rel"] is not None and r["mach_km"] is not None and r["group"] != "sens" and not (r["group"] == "floor" and r["case"].startswith("ref")) and not (r["group"] == "sweep" and r["case"] == "PA=1.2")])
        if not pts:
            continue
        S.append(f"## {met_} ({len(pts)} punti)\n")
        S.append("| Mach KM | rel | gruppo | caso | eos |\n|---|---|---|---|---|")
        for m, x, g, c, e in pts:
            S.append(f"| {m:.2f} | {pct(x)} | {g} | {c} | {e} |")
        for thr in (0.10, 0.30):
            above = [m for m, x, *_ in pts if abs(x) > thr]
            ok = [m for m, x, *_ in pts if abs(x) <= thr]
            line = f"\nSoglia {int(thr * 100)}%: " + (f"piu' piccolo Mach con |rel| > {int(thr * 100)}%: {min(above):.2f}" if above else "nessun punto oltre")
            if ok:
                line += f"; piu' grande Mach con |rel| <= {int(thr * 100)}%: {max(ok):.2f}"
            S.append(line)
        S.append("")
    B = ["\n# Per intervalli di Mach massimo di KM: n punti, mediana |rel|, massimo |rel|, n con |rel|>10%, n con |rel|>30%\n",
         "Esclusi i duplicati (riferimento 26.5 kHz presente in ref, sweep e floor), i punti sweep senza collasso (Mach < 0.02) per le rese/W e le rese < 1e-17 mol (small_yield).\n"]
    edges = [(0, 0.1), (0.1, 0.3), (0.3, 0.5), (0.5, 0.7), (0.7, 1.0), (1.0, 9)]
    B.append("| metrica | " + " | ".join(f"Mach {a}-{b}" if b < 9 else "Mach > 1" for a, b in edges) + " |\n|" + "---|" * (len(edges) + 1))
    for met_ in ("Tmax", "Pmax", "Rmin", "W", "CO_frozen", "H2_frozen", "CO_rebound", "H2_rebound", "E_floor_frozen", "E_floor_rebound"):
        cells = []
        for a, b in edges:
            v = [abs(r["rel"]) for r in COMP if r["metric"] == met_ and r["rel"] is not None and r["mach_km"] is not None and a <= r["mach_km"] < b and r["group"] != "sens"
                 and not (r["group"] == "floor" and r["case"].startswith("ref")) and not (r["group"] == "sweep" and r["case"] == "PA=1.2")]
            cells.append("-" if not v else f"n={len(v)}, med {100 * np.median(v):.1f}%, max {100 * max(v):.1f}%, >10%: {sum(x > 0.1 for x in v)}, >30%: {sum(x > 0.3 for x in v)}")
        B.append(f"| {met_} | " + " | ".join(cells) + " |")
    S += B
    (D / "g_threshold.md").write_text("\n".join(S), encoding="utf-8")
    (D / "g_tables.md").write_text("\n".join(T), encoding="utf-8")
    print("scritto g_tables.md, g_threshold.md, g_compare.csv")


if __name__ == "__main__":
    main()
