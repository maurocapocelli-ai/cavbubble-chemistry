"""WP18b analisi: Fig. 9b (1.2 atm, E_fixed) e Fig. 10b (2 atm, E_coh) con 14 raggi, soglie 3000 / 2700 K, 6 raggi vs 14 raggi.
Uscite: data/stats_fig9b.csv, data/stats_fig10b.csv, data/tmax_1p2atm.csv, data/analysis_stab_out.md (stdout), data/check_numbers.csv."""
import numpy as np

from stab_common import ALL_R, F_ALL, MODELS, NAN, OLD_R, R12, flag_active, load_cases, select, stats
from wp18b_common import OUT, write_csv

F_A = (20.0, 26.5, 30.0, 40.0, 50.0, 60.0, 80.0, 100.0, 150.0, 200.0, 300.0)
SCEN = {"3000": (3000.0, 3000.0, "Tmax"), "2700": (3000.0, 2700.0, "Tmax"), "2700all": (2700.0, 2700.0, "Tmax"), "Tc3000": (3000.0, 3000.0, "Tc"), "Tc2700": (2700.0, 2700.0, "Tc")}   # (soglia ideale, soglia vdW, criterio)
g3 = lambda x: ("-" if not np.isfinite(x) else f"{x:.3g}")  # noqa: E731


def row_stats(cs, model, gas, PA, f, key, radii):
    a = select(cs, model, gas, PA, f, radii)
    s = stats([c[key] for c in a])
    return a, s


def main():
    cs = load_cases()
    allc = [c for c in cs]
    print("# WP18b - stabilita' di Fig. 9b e Fig. 10b con 14 raggi\n")
    for m in MODELS:
        for gas, pa in (("Ar", 1.2), ("Ar", 2.0), ("N2", 2.0)):
            n = sum(1 for c in cs if c["model"] == m and c["gas"] == gas and abs(c["PA"] - pa) < 1e-9)
            print(f"- casi {m} {gas} {pa:g} atm: {n} (attesi {len(F_ALL if pa == 2.0 else F_A) * len(ALL_R)})")
    # ---------------- Fig. 9b
    rows9, rowsT = [], []
    for scen, (ti, tv, cr) in SCEN.items():
        flag_active(cs, ti, tv, cr)
        for radii, rlab in ((OLD_R, "6"), (R12, "12"), (ALL_R, "14")):
            for m in MODELS:
                for f in F_A:
                    a, s = row_stats(cs, m, "Ar", 1.2, f, "E_fixed", radii) if True else (None, None)
                    # tutti i nuclei (anche non attivi) per Tmax
                    allr = select(cs, m, "Ar", 1.2, f, radii, active=False)
                    rec = dict(scenario=scen, n_radii=rlab, model=m, f_kHz=f, n_nuclei=len(allr), Tmax_max=max([c["Tmax"] for c in allr] or [NAN]),
                               n_ge2700=sum(c["Tmax"] >= 2700 for c in allr), n_ge3000=sum(c["Tmax"] >= 3000 for c in allr), n_Tc_ge3000=sum(c["Tc"] >= 3000 for c in allr), n_Tc_ge2700=sum(c["Tc"] >= 2700 for c in allr), valid=s["n"] >= 3)
                    rec.update(s)
                    rows9.append(rec)
    write_csv(OUT / "stats_fig9b.csv", rows9)
    print("\n## Fig. 9b: E_AC (Iac = 10 W/mL, nb = 3500, frozen) a 1.2 atm, Ar-CO2 y = 0.2; mediana [q25-q75] (min-max); n = nuclei attivi su 14 (o 6)\n")
    for scen in SCEN:
        print(f"\n### scenario soglia {scen} (ideale / vdW): ideale {SCEN[scen][0]:g} K, vdW {SCEN[scen][1]:g} K, criterio {SCEN[scen][2]}\n")
        print("| f (kHz) | n nuclei con Tmax>=2700 / >=3000 (vdW V, 14) | max Tmax vdW V (K) | ideale 6 raggi | ideale 14 raggi | vdW V 6 raggi | vdW V 14 raggi | vdW P 14 raggi |\n|---|---|---|---|---|---|---|---|")
        for f in F_A:
            def cell(m, rl):
                r = [x for x in rows9 if x["scenario"] == scen and x["model"] == m and x["f_kHz"] == f and x["n_radii"] == rl][0]
                if r["n"] < 3:
                    return f"- (n={r['n']})"
                return f"{r['median']:.3g} [{r['q25']:.3g}-{r['q75']:.3g}] ({r['vmin']:.3g}-{r['vmax']:.3g}); n={r['n']}"
            rv = [x for x in rows9 if x["scenario"] == scen and x["model"] == "vdW_V" and x["f_kHz"] == f and x["n_radii"] == "14"][0]
            print(f"| {f:g} | {rv['n_ge2700']} / {rv['n_ge3000']} (Tc: {rv['n_Tc_ge2700']} / {rv['n_Tc_ge3000']}) | {rv['Tmax_max']:.0f} | {cell('ideal', '6')} | {cell('ideal', '14')} | {cell('vdW_V', '6')} | {cell('vdW_V', '14')} | {cell('vdW_P', '14')} |")
    flag_active(cs, 3000.0, 3000.0)
    # tabella Tmax per nucleo a 1.2 atm
    print("\n### Tmax (K) per nucleo a 1.2 atm, vdW (stato irrilevante), tutte le frequenze (R0 in um)\n")
    print("| f (kHz) | " + " | ".join(f"{R:g}" for R in ALL_R) + " |\n|" + "---|" * (len(ALL_R) + 1))
    for f in F_A:
        cells = []
        for R in ALL_R:
            a = [c for c in cs if c["model"] == "vdW_V" and c["gas"] == "Ar" and abs(c["PA"] - 1.2) < 1e-9 and c["f"] == f and c["R0"] == R]
            cells.append(f"{a[0]['Tmax']:.0f}" if a else "n.d.")
            if a:
                rowsT.append(dict(f_kHz=f, R0_um=R, Tmax_vdW=a[0]["Tmax"], Mach_vdW=a[0]["Mach"], W_vdW=a[0]["W"], n_V=a[0]["n"], phi=a[0]["phi"],
                                  Tmax_ideal=([x["Tmax"] for x in cs if x["model"] == "ideal" and x["gas"] == "Ar" and abs(x["PA"] - 1.2) < 1e-9 and x["f"] == f and x["R0"] == R] or [NAN])[0]))
        print(f"| {f:g} | " + " | ".join(cells) + " |")
    print("\n### Tmax (K) per nucleo a 1.2 atm, ideale\n")
    print("| f (kHz) | " + " | ".join(f"{R:g}" for R in ALL_R) + " |\n|" + "---|" * (len(ALL_R) + 1))
    for f in F_A:
        cells = []
        for R in ALL_R:
            a = [c for c in cs if c["model"] == "ideal" and c["gas"] == "Ar" and abs(c["PA"] - 1.2) < 1e-9 and c["f"] == f and c["R0"] == R]
            cells.append(f"{a[0]['Tmax']:.0f}" if a else "n.d.")
        print(f"| {f:g} | " + " | ".join(cells) + " |")
    write_csv(OUT / "tmax_1p2atm.csv", rowsT)
    print("\n### Nuclei attivi a 1.2 atm sopra 60 kHz (soglia 3000 K), con E_AC (kWh/kg)\n")
    for m in MODELS:
        a = sorted([c for c in cs if c["model"] == m and c["gas"] == "Ar" and abs(c["PA"] - 1.2) < 1e-9 and c["f"] > 60 and c["active"]], key=lambda c: (c["f"], c["R0"]))
        print(f"- {m}: " + ("; ".join(f"{c['f']:g} kHz R0 {c['R0']:g}: Tmax {c['Tmax']:.0f}, E {c['E_fixed']:.3g}" for c in a) or "nessuno"))
    # ---------------- Fig. 10b
    rows10 = []
    for scen, (ti, tv, cr) in SCEN.items():
        flag_active(cs, ti, tv, cr)
        for radii, rlab in ((OLD_R, "6"), (R12, "12"), (ALL_R, "14")):
            for gas in ("Ar", "N2"):
                for m in MODELS:
                    for f in F_ALL:
                        a, s = row_stats(cs, m, gas, 2.0, f, "E_coh", radii)
                        allr = select(cs, m, gas, 2.0, f, radii, active=False)
                        rec = dict(scenario=scen, n_radii=rlab, gas=gas, model=m, f_kHz=f, n_nuclei=len(allr), Tmax_max=max([c["Tmax"] for c in allr] or [NAN]), valid=s["n"] >= 3)
                        rec.update(s)
                        rows10.append(rec)
    # rapporti N2/Ar
    for r in rows10:
        if r["gas"] == "N2":
            ar = [x for x in rows10 if x["scenario"] == r["scenario"] and x["n_radii"] == r["n_radii"] and x["gas"] == "Ar" and x["model"] == r["model"] and x["f_kHz"] == r["f_kHz"]][0]
            r["ratio_N2_over_Ar"] = r["median"] / ar["median"] if r["n"] >= 3 and ar["n"] >= 3 else NAN
            r["ratio_q25"] = r["q25"] / ar["q75"] if r["n"] >= 3 and ar["n"] >= 3 else NAN       # estremi prudenziali: q25(N2)/q75(Ar)
            r["ratio_q75"] = r["q75"] / ar["q25"] if r["n"] >= 3 and ar["n"] >= 3 else NAN
            r["n_Ar"] = ar["n"]
    write_csv(OUT / "stats_fig10b.csv", rows10)
    for scen in SCEN:
        print(f"\n## Fig. 10b, scenario {scen} (ideale {SCEN[scen][0]:g} K, vdW {SCEN[scen][1]:g} K, criterio {SCEN[scen][2]}): E_AC coerente a 2 atm, mediana [q25-q75] (min-max); n\n")
        for gas in ("Ar", "N2"):
            print(f"\n### {gas}\n")
            print("| f (kHz) | ideale 6 | ideale 14 | vdW V 6 | vdW V 14 | vdW P 14 | max Tmax vdW V 14 (K) |\n|---|---|---|---|---|---|---|")
            for f in F_ALL:
                def cell(m, rl):
                    r = [x for x in rows10 if x["scenario"] == scen and x["gas"] == gas and x["model"] == m and x["f_kHz"] == f and x["n_radii"] == rl][0]
                    if r["n"] < 3:
                        return f"- (n={r['n']})"
                    return f"{r['median']:.3g} [{r['q25']:.3g}-{r['q75']:.3g}] ({r['vmin']:.3g}-{r['vmax']:.3g}); n={r['n']}"
                rv = [x for x in rows10 if x["scenario"] == scen and x["gas"] == gas and x["model"] == "vdW_V" and x["f_kHz"] == f and x["n_radii"] == "14"][0]
                print(f"| {f:g} | {cell('ideal', '6')} | {cell('ideal', '14')} | {cell('vdW_V', '6')} | {cell('vdW_V', '14')} | {cell('vdW_P', '14')} | {rv['Tmax_max']:.0f} |")
        print(f"\n### rapporto N2/Ar (mediane), scenario {scen}\n")
        print("| f (kHz) | ideale 6 | ideale 14 | vdW V 6 | vdW V 14 [q25(N2)/q75(Ar) - q75(N2)/q25(Ar)] (n N2 / n Ar) | vdW P 6 | vdW P 14 |\n|---|---|---|---|---|---|---|")
        for f in F_ALL:
            def rr(m, rl, ext=False):
                r = [x for x in rows10 if x["scenario"] == scen and x["gas"] == "N2" and x["model"] == m and x["f_kHz"] == f and x["n_radii"] == rl][0]
                if not np.isfinite(r["ratio_N2_over_Ar"]):
                    return f"- (n N2 {r['n']}, n Ar {r['n_Ar']})"
                s = f"{r['ratio_N2_over_Ar']:.3g}"
                if ext:
                    s += f" [{r['ratio_q25']:.2g}-{r['ratio_q75']:.2g}] ({r['n']}/{r['n_Ar']})"
                return s
            print(f"| {f:g} | {rr('ideal', '6')} | {rr('ideal', '14')} | {rr('vdW_V', '6')} | {rr('vdW_V', '14', True)} | {rr('vdW_P', '6')} | {rr('vdW_P', '14')} |")
        for m in MODELS:
            v = [(r["f_kHz"], r["ratio_N2_over_Ar"]) for r in rows10 if r["scenario"] == scen and r["gas"] == "N2" and r["model"] == m and r["n_radii"] == "14" and np.isfinite(r["ratio_N2_over_Ar"])]
            if v:
                print(f"\n- N2/Ar {m}, 14 raggi: {min(x[1] for x in v):.3g}-{max(x[1] for x in v):.3g} su {len(v)} frequenze; mediana {np.median([x[1] for x in v]):.3g}")
    flag_active(cs, 3000.0, 3000.0)
    # ---------------- numeri del manoscritto
    print("\n## (d) Numeri citati nel manoscritto\n")
    chk = []
    for scen in ("3000", "2700"):
        ti, tv, cr = SCEN[scen]
        flag_active(cs, ti, tv, cr)
        for radii, rlab in ((OLD_R, "6"), (R12, "12"), (ALL_R, "14")):
            for m in MODELS:
                a = select(cs, m, "Ar", 1.2, 30.0, radii)
                s = stats([c["E_fixed"] for c in a])
                pts = [(f, stats([c["E_fixed"] for c in select(cs, m, "Ar", 1.2, f, radii)])) for f in F_A]
                pts = [(f, s_["median"]) for f, s_ in pts if s_["n"] >= 3]
                fmin, emin = min(pts, key=lambda t: t[1])
                chk.append(dict(scenario=scen, n_radii=rlab, model=m, item="Fig9b median at 30 kHz", value=s.get("median", NAN), n=s["n"], extra=f"min of median {emin:.4g} at {fmin:g} kHz"))
                print(f"- Fig. 9b, soglia {scen}, {rlab} raggi, {m}: mediana a 30 kHz {s.get('median', NAN):.4g} (n {s['n']}); minimo della mediana {emin:.4g} a {fmin:g} kHz")
    for scen in ("3000", "2700"):
        ti, tv, cr = SCEN[scen]
        flag_active(cs, ti, tv, cr)
        for radii, rlab in ((OLD_R, "6"), (R12, "12"), (ALL_R, "14")):
            print(f"\n### cella 2 atm, E_coh (Ar), soglia {scen}, {rlab} raggi\n")
            print("| f (kHz) | " + " | ".join(MODELS) + " |\n|---|---|---|---|")
            for f in (80.0, 100.0, 150.0, 200.0, 250.0, 300.0):
                cells = []
                for m in MODELS:
                    s = stats([c["E_coh"] for c in select(cs, m, "Ar", 2.0, f, radii)])
                    cells.append(f"{s['median']:.4g} (n={s['n']})" if s["n"] >= 3 else f"- (n={s['n']})")
                print(f"| {f:g} | " + " | ".join(cells) + " |")
    flag_active(cs, 3000.0, 3000.0)
    print("\n### Miglior singolo nucleo e minimo della mediana, Ar 2 atm (E_coh), 14 raggi, soglia 3000 K\n")
    for m in MODELS:
        a = [c for c in cs if c["model"] == m and c["gas"] == "Ar" and abs(c["PA"] - 2.0) < 1e-9 and c["active"]]
        b = min(a, key=lambda c: c["E_coh"])
        print(f"- {m}: miglior nucleo {b['E_coh']:.3g} (f {b['f']:g}, R0 {b['R0']:g}, Mach {b['Mach']:.2f}); n attivi {len(a)}")

    # ---------------- mappa 10a: celle rielaborate con 14 raggi (blocchi C e D)
    print("\n## Mappa Fig. 10a: mediana E_coh (kWh/kg) delle celle ricalcolate a 14 raggi (soglia 3000 K, criterio Tmax); 6 raggi -> 14 raggi (12 raggi 3-10 um)\n")
    cells = [(1.5, f) for f in (100.0, 150.0, 200.0, 250.0)] + [(2.0, f) for f in F_ALL if f >= 80] + [(2.5, f) for f in (150.0, 200.0, 250.0, 300.0)] + [(3.2, f) for f in (200.0, 250.0, 300.0)]
    flag_active(cs, 3000.0, 3000.0, "Tmax")
    print("| PA | f | " + " | ".join(f"{m} 6 / 12 / 14 (n 6, 14)" for m in MODELS) + " |\n|---|---|---|---|---|")
    best = {}
    for pa, f in cells:
        out = []
        for m in MODELS:
            v = {}
            for radii, rl in ((OLD_R, "6"), (R12, "12"), (ALL_R, "14")):
                a = select(cs, m, "Ar", pa, f, radii)
                st = stats([c["E_coh"] for c in a])
                v[rl] = (st.get("median", NAN) if st["n"] >= 3 else NAN, st["n"])
                if st["n"] >= 3:
                    best.setdefault((m, rl), []).append((st["median"], pa, f, st["n"]))
            out.append(" / ".join(g3(v[k][0]) for k in ("6", "12", "14")) + f" ({v['6'][1]}, {v['14'][1]})")
        print(f"| {pa:g} | {f:g} | " + " | ".join(out) + " |")
    print("\nMinimo della mediana tra queste celle (6 / 12 / 14 raggi):\n")
    for m in MODELS:
        for rl in ("6", "12", "14"):
            b = min(best[(m, rl)])
            print(f"- {m}, {rl} raggi: {b[0]:.4g} kWh/kg a {b[2]:g} kHz, {b[1]:g} atm (n {b[3]})")
    write_csv(OUT / "check_numbers.csv", chk)
    # N2 vdW: dettaglio dei nuclei attivi nelle frequenze critiche
    print("\n### Dettaglio nuclei N2 vdW V a 2 atm (soglia 3000 K): attivi con E_coh (kWh/kg)\n")
    for f in F_ALL:
        a = sorted(select(cs, "vdW_V", "N2", 2.0, f), key=lambda c: c["R0"])
        allr = select(cs, "vdW_V", "N2", 2.0, f, active=False)
        print(f"- {f:g} kHz: {len(a)}/{len(allr)} attivi; " + "; ".join(f"R0 {c['R0']:g}: {c['E_coh']:.3g} (Tmax {c['Tmax']:.0f})" for c in a))
    print("\n### Dettaglio nuclei Ar vdW V a 2 atm (soglia 3000 K) per 20, 50, 60 kHz\n")
    for f in (20.0, 50.0, 60.0):
        a = sorted(select(cs, "vdW_V", "Ar", 2.0, f), key=lambda c: c["R0"])
        print(f"- {f:g} kHz: " + "; ".join(f"R0 {c['R0']:g}: {c['E_coh']:.3g} (Tmax {c['Tmax']:.0f})" for c in a))


if __name__ == "__main__":
    main()
