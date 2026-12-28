"""WP17 blocco 1: pavimento H2 (Ar-H2O) con vdW sulla griglia completa di WP3 (646 punti: i 595 originali + 51 punti a 20 kHz, PA >= 2 atm, aggiunti dopo) e confronto con l'ideale.
Uscite: data/b1_h2_map.csv (un record per punto), data/b1_h2_minima.csv, stdout -> data/b1_analysis_out.md."""
import numpy as np

from wp17_common import KWH, M_H2, OUT, W12, W3B, WP3_DATA, read_csv, write_csv

NAN = float("nan")


def fin(x):
    return isinstance(x, float) and np.isfinite(x)


def Ecyc(r, mode, d):
    Ws = [r.get(f"W{k}") for k in (5, 6, 7)]
    ns = [r.get(f"H2_{mode}_{d}_c{k}") for k in (5, 6, 7)]
    Tc = [r.get(f"Tc_{d}_c{k}") for k in (5, 6, 7)]
    if any(not fin(x) for x in Ws + ns):
        return NAN
    n = sum(max(x, 0.0) for x in ns)
    Tm = max([t for t in Tc if fin(t)] or [0.0])
    return sum(Ws) / (n * M_H2 * KWH) if n > 0 and Tm > 400 else NAN


def load():
    ideal = {}
    for r in read_csv(WP3_DATA / "floor_h2.csv"):
        if r.get("error") or not fin(r.get("W_J")):
            continue
        k = (r["f_kHz"], r["PA_atm"], r["R0_um"])
        n, nr, Tc = r.get("H2_fz"), r.get("H2_rb"), r.get("Tc_K")
        ok = fin(n) and n > 0 and fin(Tc) and Tc > 400
        ideal[k] = dict(W_i=r["W_J"], Mach_i=r["max_Mach"], Wr_i=r["W_ratio"], Tmax_i=r["Tmax_K"],
                        E_naive_fz_i=r["W_J"] / (n * M_H2 * KWH) if ok else NAN, E_naive_rb_i=r["W_J"] / (nr * M_H2 * KWH) if ok and fin(nr) and nr > 0 else NAN)
    for r in read_csv(WP3_DATA / "refine.csv"):
        if r.get("error") or not fin(r.get("W5")) or not r["gas"].startswith("ArH2O"):
            continue
        d = ideal.setdefault((r["f_kHz"], r["PA_atm"], r["R0_um"]), {})
        Ws = [r["W5"], r["W6"], r["W7"]]
        d["Wr_i"] = max(Ws) / max(min(Ws), 1e-30)
        for m in ("fz", "rb"):
            ns = [r.get(f"n_{m}{k}") for k in (5, 6, 7)]
            Tm = max(x if fin(x) else 0 for x in [r.get(f"Tc{k}") for k in (5, 6, 7)])
            if all(fin(x) for x in ns) and sum(max(x, 0) for x in ns) > 0 and Tm > 400:
                d[f"E_cyc_{m}_i"] = sum(Ws) / (sum(max(x, 0) for x in ns) * M_H2 * KWH)
    for src in (W3B / "key.csv", W3B / "extra.csv", W12 / "cand_ideal.csv", OUT / "h2_seed_ideal.csv", OUT / "h2_new_ideal.csv", OUT / "h2_idsel.csv"):
        if not src.exists():
            continue
        for r in read_csv(src):
            if r.get("eos") == "ideal" and r.get("gas") == "ArH2O_y0" and r.get("T_liquid") == 300.0 and fin(r.get("W_J")):
                d = ideal.setdefault((r["f_kHz"], r["PA_atm"], r["R0_um"]), {})
                d["Wr_i"] = r["W_ratio"]
                for m in ("fz", "rb"):
                    e = Ecyc(r, m, "P")
                    if fin(e):
                        d[f"E_cyc_{m}_i"] = e
    vd = {}
    for src in (OUT / "h2_seed_vdw.csv", OUT / "h2_new_vdw.csv", OUT / "h2_rbsel.csv"):
        if not src.exists():
            continue
        for r in read_csv(src):
            if r.get("eos") != "vdw" or r.get("gas") != "ArH2O_y0" or str(r.get("err", "")).startswith("ERR") or not fin(r.get("W_J")):
                continue
            vd.setdefault((r["f_kHz"], r["PA_atm"], r["R0_um"]), {}).update({a: b for a, b in r.items() if b != ""})
    return ideal, vd


def records():
    ideal, vd = load()
    prev = {(r["f_kHz"], r["PA_atm"], r["R0_um"]) for r in read_csv(W12 / "h2_vdw.csv")}
    for nm in ("key", "extra"):
        prev |= {(r["f_kHz"], r["PA_atm"], r["R0_um"]) for r in read_csv(W3B / f"{nm}.csv") if r.get("eos") == "vdw" and r.get("gas") == "ArH2O_y0"}
    recs = []
    for k in sorted(set(ideal) | set(vd)):
        f, pa, R = k
        v, i = vd.get(k), ideal.get(k, {})
        if v is None:
            continue
        Tc = v.get("Tc_naive_K")

        def E(n):
            return v["W_J"] / (n * M_H2 * KWH) if fin(n) and n > 0 and fin(Tc) and Tc > 400 else NAN
        rec = dict(f_kHz=f, PA_atm=pa, R0_um=R, in595=int(not (f == 20 and pa >= 2.0)), in_wp12=int(k in prev), W_v=v["W_J"], W_i=i.get("W_i", NAN), Mach_v=v["max_Mach"], phi_v=v["packing_max"], Wr_v=v["W_ratio"],
                   Tmax_v=v["Tmax_K"], Tmax_i=i.get("Tmax_i", NAN), Mach_i=i.get("Mach_i", NAN),
                   E_naive_fz_i=i.get("E_naive_fz_i", NAN), E_naive_fz_V=E(v.get("H2_fz_V")), E_naive_fz_P=E(v.get("H2_fz_P")), E_naive_rb_i=i.get("E_naive_rb_i", NAN), E_naive_rb_V=E(v.get("H2_rb_V")),
                   E_cyc_fz_i=i.get("E_cyc_fz_i", NAN), E_cyc_fz_V=Ecyc(v, "fz", "V"), E_cyc_fz_P=Ecyc(v, "fz", "P"), E_cyc_rb_i=i.get("E_cyc_rb_i", NAN), E_cyc_rb_V=Ecyc(v, "rb", "V"), E_cyc_rb_P=Ecyc(v, "rb", "P"))
        rec["r_W"] = rec["W_v"] / rec["W_i"] if rec["W_i"] > 0 else NAN
        rec["r_naive_fz_V"] = rec["E_naive_fz_V"] / rec["E_naive_fz_i"]
        rec["r_naive_fz_P"] = rec["E_naive_fz_P"] / rec["E_naive_fz_i"]
        rec["r_cyc_fz_V"] = rec["E_cyc_fz_V"] / rec["E_cyc_fz_i"]
        recs.append(rec)
    return recs


def best(recs, key, cond=lambda r: True):
    s = [r for r in recs if fin(r[key]) and cond(r)]
    return min(s, key=lambda r: r[key]) if s else None


def main():
    recs = records()
    write_csv(OUT / "b1_h2_map.csv", recs)
    n595 = sum(r["in595"] for r in recs)
    print(f"# WP17 blocco 1 - pavimento H2 (Ar-H2O) con vdW sulla griglia completa\n\nPunti vdW: {len(recs)} (di cui nei 595 originali: {n595}; i 51 aggiunti sono a 20 kHz, PA >= 2 atm); "
          f"gia' in WP12/WP3b: {sum(r['in_wp12'] for r in recs)}; nuovi: {sum(1 - r['in_wp12'] for r in recs)}.\n"
          f"Con E per ciclo frozen V: {sum(fin(r['E_cyc_fz_V']) for r in recs)}; frozen P: {sum(fin(r['E_cyc_fz_P']) for r in recs)}; ideale per ciclo frozen: {sum(fin(r['E_cyc_fz_i']) for r in recs)}; "
          f"naive frozen V valido: {sum(fin(r['E_naive_fz_V']) for r in recs)}; naive ideale valido: {sum(fin(r['E_naive_fz_i']) for r in recs)}\n")
    mins = []
    print("| trattamento | contabilita' | EOS | insieme | criterio | minimo | posizione | Mach vdW | phi vdW | W max/min vdW |\n|---|---|---|---|---|---|---|---|---|---|")
    for mode, acc, eos, key in (("frozen", "naive", "ideale", "E_naive_fz_i"), ("frozen", "naive", "vdW V", "E_naive_fz_V"), ("frozen", "naive", "vdW P", "E_naive_fz_P"),
                                ("frozen", "per ciclo", "ideale", "E_cyc_fz_i"), ("frozen", "per ciclo", "vdW V", "E_cyc_fz_V"), ("frozen", "per ciclo", "vdW P", "E_cyc_fz_P"),
                                ("rebound", "naive", "ideale", "E_naive_rb_i"), ("rebound", "naive", "vdW V", "E_naive_rb_V"),
                                ("rebound", "per ciclo", "ideale", "E_cyc_rb_i"), ("rebound", "per ciclo", "vdW V", "E_cyc_rb_V"), ("rebound", "per ciclo", "vdW P", "E_cyc_rb_P")):
        for sname, pool in (("646", recs), ("595", [r for r in recs if r["in595"]])):
            for cname, c in (("tutti", lambda r: True), ("Mach<=1", lambda r: not r["Mach_v"] > 1), ("Mach<=1, phi<=0.5", lambda r: not r["Mach_v"] > 1 and not r["phi_v"] > 0.5),
                             ("periodico (W max/min<=1.5)", lambda r: r["Wr_v"] <= 1.5)):
                b = best(pool, key, c)
                if b:
                    mins.append(dict(mode=mode, accounting=acc, eos=eos, set=sname, criterion=cname, E_min=b[key], f_kHz=b["f_kHz"], PA_atm=b["PA_atm"], R0_um=b["R0_um"], Mach_v=b["Mach_v"], phi_v=b["phi_v"], Wr_v=b["Wr_v"]))
                    print(f"| {mode} | {acc} | {eos} | {sname} | {cname} | {b[key]:.4g} | {b['f_kHz']:g} kHz, {b['PA_atm']:g} atm, R0 {b['R0_um']:g} um | {b['Mach_v']:.2f} | {b['phi_v']:.2f} | {b['Wr_v']:.2f} |")
    write_csv(OUT / "b1_h2_minima.csv", mins)
    rel = [r for r in recs if (fin(r["E_naive_fz_V"]) and r["E_naive_fz_V"] < 1000) or (fin(r["E_naive_fz_i"]) and r["E_naive_fz_i"] < 1000)]
    for key in ("r_W", "r_naive_fz_V", "r_naive_fz_P", "r_cyc_fz_V"):
        for sname, pool in (("tutti", recs), ("rilevanti: naive frozen V o ideale < 1000", rel)):
            x = np.array([r[key] for r in pool if fin(r[key])])
            if len(x):
                q = np.percentile(x, [10, 50, 90])
                print(f"\nRapporto {key} [{sname}]: n {len(x)}, min {x.min():.3g}, 10% {q[0]:.3g}, mediana {q[1]:.3g}, 90% {q[2]:.3g}, max {x.max():.3g}")
    for key in ("E_cyc_fz_V", "E_cyc_fz_P", "E_naive_fz_V"):
        print(f"\nDieci migliori H2 ({key}): " + "; ".join(f"{r[key]:.3g} ({r['f_kHz']:g}/{r['PA_atm']:g}/{r['R0_um']:g}; ideale per ciclo {r['E_cyc_fz_i']:.3g}; naive ideale {r['E_naive_fz_i']:.3g}; Mach {r['Mach_v']:.2f}; phi {r['phi_v']:.2f}; Wr {r['Wr_v']:.1f})"
                                                           for r in sorted([r for r in recs if fin(r[key])], key=lambda r: r[key])[:10]))
    new = [r for r in recs if not r["in_wp12"]]
    print(f"\nMach>1: {sum(r['Mach_v'] > 1 for r in recs)}/{len(recs)} (nuovi {sum(r['Mach_v'] > 1 for r in new)}/{len(new)}); phi>0.5: {sum(r['phi_v'] > 0.5 for r in recs)} (nuovi {sum(r['phi_v'] > 0.5 for r in new)}); "
          f"non periodici W max/min>1.5: {sum(r['Wr_v'] > 1.5 for r in recs)}")
    nmin = best(new, "E_cyc_fz_V")
    if nmin:
        print(f"\nMinimo per ciclo frozen V sui soli punti NUOVI (fuori dai punti di WP12): {nmin['E_cyc_fz_V']:.4g} a {nmin['f_kHz']:g}/{nmin['PA_atm']:g}/{nmin['R0_um']:g}")
    nminn = best(new, "E_naive_fz_V")
    if nminn:
        print(f"Minimo naive frozen V sui soli punti NUOVI: {nminn['E_naive_fz_V']:.4g} a {nminn['f_kHz']:g}/{nminn['PA_atm']:g}/{nminn['R0_um']:g} (W max/min {nminn['Wr_v']:.1f})")
    print("\n| f kHz | min per ciclo frozen ideale | V | P | min naive frozen V (periodico) |\n|---|---|---|---|---|")
    for f in sorted({r["f_kHz"] for r in recs}):
        pl = [r for r in recs if r["f_kHz"] == f]
        a, b, c = best(pl, "E_cyc_fz_i"), best(pl, "E_cyc_fz_V"), best(pl, "E_cyc_fz_P")
        d = best(pl, "E_naive_fz_V", lambda r: r["Wr_v"] <= 1.5)

        def fmt(x, k):
            return f"{x[k]:.3g} ({x['PA_atm']:g}, {x['R0_um']:g})" if x else "-"
        print(f"| {f:g} | {fmt(a, 'E_cyc_fz_i')} | {fmt(b, 'E_cyc_fz_V')} | {fmt(c, 'E_cyc_fz_P')} | {fmt(d, 'E_naive_fz_V')} |")


if __name__ == "__main__":
    main()
