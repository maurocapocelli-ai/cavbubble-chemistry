"""WP16 analisi: confronto KM / Gilmore del pavimento frozen. Scrive data/compare_<set>.csv, data/summary.md (stdout) e data/summary_stats.csv."""
import csv
import sys
from pathlib import Path

import numpy as np

D = Path(__file__).resolve().parent.parent / "data"
KWH, M_CO2, M_H2 = 3.6e6, 44.0095e-3, 2.016e-3
SETS = [("co2_vdw", ["g_co2_vdw.csv"], "CO", M_CO2, "V", "CO2 Ar-CO2 y0.2 vdW (V)"), ("co2_ideal", ["g_co2_ideal.csv"], "CO", M_CO2, "P", "CO2 Ar-CO2 y0.2 ideale"),
        ("co2_vdw_ext", ["g_co2_vdw_ext.csv"], "CO", M_CO2, "V", "CO2 Ar-CO2 y0.2 vdW (V) rango 31-70 (oltre +30%)"),
        ("co2_vdw_70", ["g_co2_vdw.csv", "g_co2_vdw_ext.csv"], "CO", M_CO2, "V", "CO2 Ar-CO2 y0.2 vdW (V) rango 1-70 (V)"),
        ("h2_vdw", ["g_h2.csv"], "H2", M_H2, "V", "H2 Ar-H2O vdW (V)"), ("h2_ideal", ["g_h2.csv"], "H2", M_H2, "P", "H2 Ar-H2O ideale")]
NAN = float("nan")


def fl(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return NAN


def ecyc(r, sp, M, d):
    Ws = [fl(r[f"W{k}"]) for k in (5, 6, 7)]
    ns = [fl(r.get(f"{sp}_fz_{d}_c{k}")) for k in (5, 6, 7)]
    n = sum(max(x, 0.0) for x in ns if np.isfinite(x))
    if any(not np.isfinite(x) for x in Ws + ns) or n <= 0:
        return NAN, NAN
    return sum(Ws) / (n * M * KWH), n


def enaive(r, sp, M, d):
    n, W, Tc = fl(r.get(f"{sp}_fz_{d}")), fl(r["W_J"]), fl(r["Tc_naive_K"])
    return W / (n * M * KWH) if n > 0 and W > 0 and Tc > 400 else NAN


def spearman(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 4:
        return NAN
    ra, rb = np.argsort(np.argsort(a[m])), np.argsort(np.argsort(b[m]))
    return float(np.corrcoef(ra, rb)[0, 1])


def pearson(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    m = np.isfinite(a) & np.isfinite(b)
    return float(np.corrcoef(a[m], b[m])[0, 1]) if m.sum() >= 4 else NAN


def q(x):
    x = np.asarray([v for v in x if np.isfinite(v)], float)
    if len(x) == 0:
        return "n=0"
    return f"n={len(x)}: min {100 * x.min():+.1f}%, p25 {100 * np.percentile(x, 25):+.1f}%, mediana {100 * np.median(x):+.1f}%, p75 {100 * np.percentile(x, 75):+.1f}%, max {100 * x.max():+.1f}%"


def build(fnames, sp, M, d, label):
    rows = {}
    for fname in fnames:
        rows.update({r["tag"]: r for r in csv.DictReader(open(D / fname, encoding="utf-8"))})
    out = []
    for t, k in rows.items():
        if not t.startswith("km|"):
            continue
        parts = t.split("|")
        eos = parts[1]
        if (d == "V" and eos != "vdw") or (d == "P" and eos != "ideal"):
            continue
        g = rows.get("gilmore|" + t[3:])
        if g is None:
            continue
        rec = dict(set=label, f_kHz=fl(k["f_kHz"]), PA_atm=fl(k["PA_atm"]), R0_um=fl(k["R0_um"]), eos=eos)
        for nm, r in (("km", k), ("g", g)):
            E, n = ecyc(r, sp, M, d)
            rec.update({f"E_{nm}": E, f"En_{nm}": enaive(r, sp, M, d), f"n_{nm}": n, f"W_{nm}": fl(r["W_J"]), f"Wr_{nm}": fl(r["W_ratio"]), f"Tmax_{nm}": fl(r["Tmax_K"]),
                        f"Rmin_{nm}": fl(r["Rmin_um"]), f"Pmax_{nm}": fl(r["Pmax_Pa"]) / 1e9, f"Mach_{nm}": fl(r["mach_wall"]), f"MachL_{nm}": fl(r["max_Mach"]), f"phi_{nm}": fl(r["packing_max"]),
                        f"tphase_{nm}": fl(r["tmin_phase"]), f"Rmax_{nm}": fl(r["Rmax_um"]), f"err_{nm}": r["err"]})
        rec["dE"] = rec["E_g"] / rec["E_km"] - 1 if np.isfinite(rec["E_g"]) and np.isfinite(rec["E_km"]) else NAN
        rec["dEn"] = rec["En_g"] / rec["En_km"] - 1 if np.isfinite(rec["En_g"]) and np.isfinite(rec["En_km"]) else NAN
        rec["dW"] = rec["W_g"] / rec["W_km"] - 1
        rec["dn"] = rec["n_g"] / rec["n_km"] - 1 if rec["n_km"] > 0 else NAN
        rec["dT"] = rec["Tmax_g"] / rec["Tmax_km"] - 1
        rec["dRmin"] = rec["Rmin_g"] / rec["Rmin_km"] - 1
        rec["dP"] = rec["Pmax_g"] / rec["Pmax_km"] - 1
        rec["dRmax"] = rec["Rmax_g"] / rec["Rmax_km"] - 1
        rec["regime_shift"] = bool(abs(rec["dRmax"]) > 0.05)
        rec["Wr_max"] = max(rec["Wr_km"], rec["Wr_g"])
        rec["nonperiodic"] = bool(rec["Wr_max"] > 1.5)
        rec["Mach_km_gt05"] = bool(rec["Mach_km"] > 0.5)
        out.append(rec)
    return out


def main():
    allrecs, stats = {}, []
    P = print
    P("# WP16 - KM vs Gilmore sul pavimento frozen (E_cyc = sum W5-7 / (sum n5-7 M); variazione = Gilmore/KM - 1)\n")
    for name, fname, sp, M, d, label in SETS:
        if not all((D / fn).exists() for fn in fname):
            continue
        recs = build(fname, sp, M, d, label)
        if not recs:
            continue
        allrecs[name] = recs
        keys = list(recs[0])
        with open(D / f"compare_{name}.csv", "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=keys)
            w.writeheader()
            w.writerows(recs)
        P(f"## {label}: {len(recs)} punti\n")
        P("| f kHz | PA atm | R0 um | Mach KM | Mach G (parete) | W KM (J) | W G | n KM (mol) | n G | E KM | E G | var. E | Tmax KM->G (K) | Rmin KM->G (um) | Pmax KM->G (GPa) | Wmax/min KM; G | note |\n|" + "---|" * 16)
        for r in sorted(recs, key=lambda r: r["E_km"] if np.isfinite(r["E_km"]) else 1e99):
            note = ("non periodico " if r["nonperiodic"] else "") + ("M>0.5" if r["Mach_km_gt05"] else "")
            P(f"| {r['f_kHz']:g} | {r['PA_atm']:g} | {r['R0_um']:g} | {r['Mach_km']:.2f} | {r['Mach_g']:.2f} | {r['W_km']:.3g} | {r['W_g']:.3g} | {r['n_km']:.3g} | {r['n_g']:.3g} | {r['E_km']:.4g} | {r['E_g']:.4g} | {100 * r['dE']:+.1f}% | "
              f"{r['Tmax_km']:.0f}->{r['Tmax_g']:.0f} | {r['Rmin_km']:.3f}->{r['Rmin_g']:.3f} | {r['Pmax_km']:.3g}->{r['Pmax_g']:.3g} | {r['Wr_km']:.2f}; {r['Wr_g']:.2f} | {note.strip()} |")
        P("")
        ok = [r for r in recs if np.isfinite(r["dE"])]
        P(f"Punti con E definito in entrambi: {len(ok)}/{len(recs)}; errori: {sum(1 for r in recs if r['err_km'] or r['err_g'])}")
        P("- variazione E_cyc (tutti): " + q([r["dE"] for r in ok]))
        P("- periodici (W max/min <= 1.5 in KM e G): " + q([r["dE"] for r in ok if not r["nonperiodic"]]))
        P("- non periodici: " + q([r["dE"] for r in ok if r["nonperiodic"]]))
        rb = lambda r: (not r["nonperiodic"]) and (not r["regime_shift"])  # noqa: E731
        P("- ROBUSTI (periodici in KM e G, |dRmax| <= 5%): " + q([r["dE"] for r in ok if rb(r)]))
        P("- non robusti (non periodici o cambio di regime |dRmax| > 5%): " + q([r["dE"] for r in ok if not rb(r)]))
        P("- robusti e Mach_KM > 0.5: " + q([r["dE"] for r in ok if rb(r) and r["Mach_km_gt05"]]) + "; robusti e Mach_KM <= 0.5: " + q([r["dE"] for r in ok if rb(r) and not r["Mach_km_gt05"]]))
        P("- cambio di regime |dRmax| > 5%: " + ", ".join(f"{r['f_kHz']:g}/{r['PA_atm']:g}/{r['R0_um']:g} (dRmax {100 * r['dRmax']:+.0f}%, dE {100 * r['dE']:+.0f}%)" for r in ok if r["regime_shift"]))
        P("- Mach_KM > 0.5: " + q([r["dE"] for r in ok if r["Mach_km_gt05"]]))
        P("- Mach_KM <= 0.5: " + q([r["dE"] for r in ok if not r["Mach_km_gt05"]]))
        P("- periodici e Mach_KM > 0.5: " + q([r["dE"] for r in ok if (not r["nonperiodic"]) and r["Mach_km_gt05"]]))
        P("- periodici e Mach_KM <= 0.5: " + q([r["dE"] for r in ok if (not r["nonperiodic"]) and not r["Mach_km_gt05"]]))
        P("- variazione E_naive (collasso piu' forte primi 5 cicli): " + q([r["dEn"] for r in ok]))
        P("- variazione di W (G/KM-1): " + q([r["dW"] for r in ok]) + "; di n: " + q([r["dn"] for r in ok]))
        P("- Tmax: " + q([r["dT"] for r in ok]) + "; Rmin: " + q([r["dRmin"] for r in ok]) + "; Pmax: " + q([r["dP"] for r in ok]))
        P(f"- Mach_KM: min {min(r['Mach_km'] for r in ok):.2f}, max {max(r['Mach_km'] for r in ok):.2f}; Mach G parete: min {min(r['Mach_g'] for r in ok):.2f}, max {max(r['Mach_g'] for r in ok):.2f}")
        for lab, sel in (("tutti", ok), ("periodici", [r for r in ok if not r["nonperiodic"]]), ("robusti", [r for r in ok if rb(r)])):
            if len(sel) < 4:
                continue
            x = [r["Mach_km"] for r in sel]
            y = [r["dE"] for r in sel]
            P(f"- correlazione dE vs Mach_KM ({lab}, n={len(sel)}): Spearman {spearman(x, y):+.2f}, Pearson {pearson(x, y):+.2f}; vs dP: Spearman {spearman([r['dP'] for r in sel], y):+.2f}; vs dT: Spearman {spearman([r['dT'] for r in sel], y):+.2f}")
            P(f"- correlazione ranking E_KM vs E_G ({lab}): Spearman {spearman([r['E_km'] for r in sel], [r['E_g'] for r in sel]):+.3f}")
            sk = min(sel, key=lambda r: r["E_km"])
            sg = min(sel, key=lambda r: r["E_g"])
            P(f"- minimo {lab}: KM {sk['E_km']:.3f} ({sk['f_kHz']:g} kHz, {sk['PA_atm']:g} atm, R0 {sk['R0_um']:g}) -> Gilmore {sk['E_g']:.3f} nello stesso punto ({100 * sk['dE']:+.1f}%); "
              f"minimo Gilmore {sg['E_g']:.3f} ({sg['f_kHz']:g} kHz, {sg['PA_atm']:g} atm, R0 {sg['R0_um']:g}); E_KM in quel punto {sg['E_km']:.3f}; "
              f"{'STESSO punto' if sk is sg else 'punto DIVERSO'}; rapporto min G / min KM {sg['E_g'] / sk['E_km']:.3f}")
            rk = sorted(sel, key=lambda r: r["E_km"])[:5]
            rg = sorted(sel, key=lambda r: r["E_g"])[:5]
            P("  - 5 migliori KM: " + "; ".join(f"{r['f_kHz']:g}/{r['PA_atm']:g}/{r['R0_um']:g} ({r['E_km']:.2f})" for r in rk))
            P("  - 5 migliori G : " + "; ".join(f"{r['f_kHz']:g}/{r['PA_atm']:g}/{r['R0_um']:g} ({r['E_g']:.2f})" for r in rg))
            # entro +15% del minimo
            for tol in (0.15, 0.30):
                nk = {(r['f_kHz'], r['PA_atm'], r['R0_um']) for r in sel if r["E_km"] <= (1 + tol) * sk["E_km"]}
                ng = {(r['f_kHz'], r['PA_atm'], r['R0_um']) for r in sel if r["E_g"] <= (1 + tol) * sg["E_g"]}
                P(f"  - entro +{int(100 * tol)}% dal minimo: KM {len(nk)} punti, Gilmore {len(ng)} punti, in comune {len(nk & ng)}")
            stats.append(dict(set=name, subset=lab, n=len(sel), dE_min=min(y), dE_med=float(np.median(y)), dE_max=max(y), spearman_M=spearman(x, y), pearson_M=pearson(x, y)))
        P("")
    # pool CO2 vdW(30) + ideale(23)
    pool = [r for k in ("co2_vdw", "co2_ideal") for r in allrecs.get(k, []) if np.isfinite(r["dE"])]
    if pool:
        P(f"## CO2 pool (vdW 30 + ideale 23 = {len(pool)} run-coppie)\n")
        rb = lambda r: (not r["nonperiodic"]) and (not r["regime_shift"])  # noqa: E731
        P("- tutti: " + q([r["dE"] for r in pool]))
        P("- robusti: " + q([r["dE"] for r in pool if rb(r)]))
        P("- Mach_KM > 0.5: " + q([r["dE"] for r in pool if r["Mach_km_gt05"]]) + "; <= 0.5: " + q([r["dE"] for r in pool if not r["Mach_km_gt05"]]))
        P("- robusti, Mach_KM > 0.5: " + q([r["dE"] for r in pool if rb(r) and r["Mach_km_gt05"]]) + "; robusti, <= 0.5: " + q([r["dE"] for r in pool if rb(r) and not r["Mach_km_gt05"]]))
        for lab, sel in (("tutti", pool), ("robusti", [r for r in pool if rb(r)])):
            P(f"- Spearman dE vs Mach_KM ({lab}, n={len(sel)}): {spearman([r['Mach_km'] for r in sel], [r['dE'] for r in sel]):+.2f}; Pearson {pearson([r['Mach_km'] for r in sel], [r['dE'] for r in sel]):+.2f}; vs |dE|: Spearman {spearman([r['Mach_km'] for r in sel], [abs(r['dE']) for r in sel]):+.2f}")
        for lo, hi in ((0, 0.3), (0.3, 0.4), (0.4, 0.5), (0.5, 0.7)):
            P(f"- Mach_KM {lo}-{hi}: robusti " + q([r["dE"] for r in pool if rb(r) and lo <= r["Mach_km"] < hi]) + "; tutti " + q([r["dE"] for r in pool if lo <= r["Mach_km"] < hi]))
        P("")
    with open(D / "summary_stats.csv", "w", newline="", encoding="utf-8") as fh:
        if stats:
            w = csv.DictWriter(fh, fieldnames=list(stats[0]))
            w.writeheader()
            w.writerows(stats)


if __name__ == "__main__":
    main()
