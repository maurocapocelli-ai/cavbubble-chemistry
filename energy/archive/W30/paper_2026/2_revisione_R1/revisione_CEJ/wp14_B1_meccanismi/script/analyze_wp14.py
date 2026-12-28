"""WP14 analisi: tabella punto x meccanismo (n, E_floor per ciclo, rapporti con GRI-Mech 3.0), intervalli, posizione del minimo.
Legge data/floor_mech_co2.csv e floor_mech_h2.csv; scrive data/table_floor_mech.csv, data/summary_floor_mech.csv e stampa markdown."""
import csv
import sys
from collections import defaultdict
import numpy as np
from wp14_common import OUT, KWH, M_CO2, M_H2

MECH_ORDER = ["gri30", "gri30_highT", "aramco3_C0C1", "usc2", "aramco3_full"]
NAN = float("nan")


def load():
    rows = []
    seen = set()
    for nm in ("co2", "co2b", "h2", "reb", "rebb", "eq", "extra"):
        p = OUT / f"floor_mech_{nm}.csv"
        if p.exists():
            for r in csv.DictReader(open(p, encoding="utf-8")):
                k = (r["tag"], r.get("dens"), r.get("mech"), r.get("mode"), r.get("cycle"))
                if k in seen:
                    continue
                seen.add(k)
                rows.append(r)
    return rows


def fl(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return NAN


def build(rows):
    g = defaultdict(list)
    for r in rows:
        if not r.get("mech"):
            continue
        g[(r["tag"], r["dens"], r["mech"], r["mode"])].append(r)
    out = []
    for (tag, dens, mech, mode), rs in g.items():
        rs = sorted(rs, key=lambda r: int(r["cycle"]))
        r0 = rs[0]
        gas = r0["gas"]
        key = "n_CO" if gas == "CO2" else "n_H2"
        M = M_CO2 if gas == "CO2" else M_H2
        errs = [r["error"] for r in rs if r.get("error")]
        W = sum(fl(r["W_cycle_J"]) for r in rs)
        ns = [fl(r[key]) for r in rs]
        n_tot = sum(max(x, 0) for x in ns) if not errs and all(np.isfinite(ns)) else NAN
        Tc = max(fl(r["T_collapse_K"]) for r in rs) if not errs else NAN
        E = W / (n_tot * M * KWH) if np.isfinite(n_tot) and n_tot > 0 and Tc > 400 else NAN
        ext = max((fl(r.get("thermo_extrap_init")) for r in rs if not r.get("error")), default=NAN)
        out.append(dict(tag=tag, gas=gas, y=fl(r0["y_CO2"]), eos=r0["eos"], f=fl(r0["f_kHz"]), PA=fl(r0["PA_atm"]), R0=fl(r0["R0_um"]), dens=dens, mech=mech, mode=mode,
                        W_sum=W, n_sum=n_tot, n_c5=ns[0], n_c6=ns[1], n_c7=ns[2], n_mean=n_tot / 3 if np.isfinite(n_tot) else NAN, E=E, Tc_max=Tc, thermo_extrap=ext, error=";".join(sorted(set(errs)))[:90],
                        Mach=fl(r0["max_Mach"]), phi=fl(r0["packing_max"]), Wr=fl(r0["W_ratio"]), Tmax=fl(r0["Tmax_K"])))
    ref = {(o["tag"], o["dens"], o["mode"]): o for o in out if o["mech"] == "gri30"}
    for o in out:
        r = ref.get((o["tag"], o["dens"], o["mode"]))
        o["n_ratio"] = o["n_sum"] / r["n_sum"] if r and np.isfinite(o["n_sum"]) and np.isfinite(r["n_sum"]) and r["n_sum"] > 0 else NAN
        o["E_ratio"] = o["E"] / r["E"] if r and np.isfinite(o["E"]) and np.isfinite(r["E"]) else NAN
    return out


def fmt(x, p=3):
    return f"{x:.{p}g}" if isinstance(x, float) and np.isfinite(x) else "-"


def main():
    out = build(load())
    keys = list(out[0].keys())
    with open(OUT / "table_floor_mech.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(sorted(out, key=lambda o: (o["gas"], o["y"], o["eos"], o["f"], o["PA"], o["R0"], o["dens"], o["mode"], MECH_ORDER.index(o["mech"]))))
    series = defaultdict(list)
    for o in out:
        series[(o["gas"], o["y"], o["eos"], o["dens"], o["mode"])].append(o)
    pts = lambda L: sorted({(o["tag"], o["f"], o["PA"], o["R0"]) for o in L}, key=lambda t: t[0])  # noqa: E731
    summ = []
    for sk in sorted(series):
        L = series[sk]
        gas, y, eos, dens, mode = sk
        print(f"\n### {gas} y={y:g} {eos} stato {dens} {mode}\n")
        MH = [m for m in MECH_ORDER[1:] if any(o["mech"] == m for o in L)]
        print("| f kHz / PA atm / R0 um | n GRI (mol/collasso, media 3 cicli) | E GRI | " + " | ".join(f"E {m} (ratio)" for m in MH) + " |")
        print("|---|---|---|" + "---|" * len(MH))
        emin = {}
        for tag, f, pa, R in pts(L):
            d = {o["mech"]: o for o in L if o["tag"] == tag}
            g = d.get("gri30")
            cells = []
            for m in MH:
                o = d.get(m)
                cells.append(f"{fmt(o['E'])} ({fmt(o['E_ratio'])})" if o and np.isfinite(o["E"]) else ("ERR " + (o["error"][:30] if o else "")))
            print(f"| {f:g} / {pa:g} / {R:g} | {fmt(g['n_mean'] if g else NAN)} | {fmt(g['E'] if g else NAN)} | " + " | ".join(cells) + " |")
        for m in MECH_ORDER:
            Lm = [o for o in L if o["mech"] == m and np.isfinite(o["E"])]
            if not Lm:
                continue
            b = min(Lm, key=lambda o: o["E"])
            rr = [o["E_ratio"] for o in Lm if np.isfinite(o["E_ratio"])]
            nr = [o["n_ratio"] for o in Lm if np.isfinite(o["n_ratio"])]
            summ.append(dict(gas=gas, y=y, eos=eos, dens=dens, mode=mode, mech=m, n_valid=len(Lm), n_points=len(pts(L)), E_min=b["E"], at=f"{b['f']:g}/{b['PA']:g}/{b['R0']:g}",
                             ratio_min=min(rr) if rr else NAN, ratio_max=max(rr) if rr else NAN, nratio_min=min(nr) if nr else NAN, nratio_max=max(nr) if nr else NAN))
    with open(OUT / "summary_floor_mech.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summ[0].keys()))
        w.writeheader()
        w.writerows(summ)
    print("\n\n## Riepilogo: minimo di E_floor per serie e meccanismo, e intervallo dei rapporti E_mech/E_GRI sui punti\n")
    print("| serie | meccanismo | E min (kWh/kg) | posizione f/PA/R0 | rapporto E/E_GRI min-max | rapporto n/n_GRI min-max | validi/punti |\n|---|---|---|---|---|---|---|")
    for s in summ:
        print(f"| {s['gas']} y{s['y']:g} {s['eos']} {s['dens']} {s['mode']} | {s['mech']} | {fmt(s['E_min'])} | {s['at']} | {fmt(s['ratio_min'])}-{fmt(s['ratio_max'])} | {fmt(s['nratio_min'])}-{fmt(s['nratio_max'])} | {s['n_valid']}/{s['n_points']} |")
    errs = [o for o in out if o["error"]]
    print(f"\nErrori/fallimenti: {len(errs)}")
    for o in errs:
        print(f"  {o['tag']} {o['dens']} {o['mech']} {o['mode']}: {o['error']}")


if __name__ == "__main__":
    main()
