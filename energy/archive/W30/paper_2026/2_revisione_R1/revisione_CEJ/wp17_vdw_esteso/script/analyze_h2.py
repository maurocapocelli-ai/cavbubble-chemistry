"""WP12 analisi 3: pavimento H2 (Ar-H2O) con vdW sul sottoinsieme di griglia WP3 (naive ideale entro un fattore 5 dal minimo) e confronto con l'ideale.
Uscite: data/h2_map_vdw_vs_ideal.csv, data/h2_minima.csv, stdout -> data/analysis_h2_out.md."""
import numpy as np

from wp17_common import KWH, M_H2, OUT, REV, WP3_DATA, read_csv, write_csv

NAN = float("nan")
W3B = REV / "wp3b_pavimento_vdw" / "data"


def Ecyc_vdw(r, mode, d):
    Ws = [r.get(f"W{k}") for k in (5, 6, 7)]
    ns = [r.get(f"H2_{mode}_{d}_c{k}") for k in (5, 6, 7)]
    Tc = [r.get(f"Tc_{d}_c{k}") for k in (5, 6, 7)]
    if any(not isinstance(x, float) or not np.isfinite(x) for x in Ws + ns):
        return NAN
    n = sum(max(x, 0.0) for x in ns)
    Tm = max([t for t in Tc if isinstance(t, float)] or [0.0])
    return sum(Ws) / (n * M_H2 * KWH) if n > 0 and Tm > 400 else NAN


def main():
    ideal = {}
    for r in read_csv(WP3_DATA / "floor_h2.csv"):
        if r.get("error") or not isinstance(r.get("W_J"), float):
            continue
        k = (r["f_kHz"], r["PA_atm"], r["R0_um"])
        d = ideal.setdefault(k, {})
        n, nr, Tc = r.get("H2_fz"), r.get("H2_rb"), r.get("Tc_K")
        ok = isinstance(n, float) and n > 0 and isinstance(Tc, float) and Tc > 400
        d.update(W_i=r["W_J"], Mach_i=r["max_Mach"], Wr_i=r["W_ratio"], E_naive_fz_i=r["W_J"] / (n * M_H2 * KWH) if ok else NAN,
                 E_naive_rb_i=r["W_J"] / (nr * M_H2 * KWH) if ok and isinstance(nr, float) and nr > 0 else NAN)
    for r in read_csv(WP3_DATA / "refine.csv"):
        if r.get("error") or not isinstance(r.get("W5"), float) or not r["gas"].startswith("ArH2O"):
            continue
        d = ideal.setdefault((r["f_kHz"], r["PA_atm"], r["R0_um"]), {})
        Ws = [r["W5"], r["W6"], r["W7"]]
        for m in ("fz", "rb"):
            ns = [r.get(f"n_{m}{k}") for k in (5, 6, 7)]
            Tm = max(x if isinstance(x, float) else 0 for x in [r.get(f"Tc{k}") for k in (5, 6, 7)])
            if all(isinstance(x, float) for x in ns) and sum(max(x, 0) for x in ns) > 0 and Tm > 400:
                d[f"E_cyc_{m}_i"] = sum(Ws) / (sum(max(x, 0) for x in ns) * M_H2 * KWH)
    vd = {}
    for nm in [W3B / "key.csv", W3B / "extra.csv", OUT / "h2_vdw.csv", OUT / "h2_cand_vdw.csv"]:
        if not nm.exists():
            continue
        for r in read_csv(nm):
            if r.get("eos") != "vdw" or r.get("gas") != "ArH2O_y0" or float(r["T_liquid"]) != 300.0 or str(r.get("err", "")).startswith("ERR") or not isinstance(r.get("W_J"), float):
                continue
            k = (r["f_kHz"], r["PA_atm"], r["R0_um"])
            vd.setdefault(k, {}).update({a: b for a, b in r.items() if b != ""})
    # ideale per ciclo dai run wp3b (stato P)
    for nm in (W3B / "key.csv", W3B / "extra.csv"):
        for r in read_csv(nm):
            if r.get("eos") == "ideal" and r.get("gas") == "ArH2O_y0" and float(r["T_liquid"]) == 300.0 and isinstance(r.get("W_J"), float):
                d = ideal.setdefault((r["f_kHz"], r["PA_atm"], r["R0_um"]), {})
                for m in ("fz", "rb"):
                    e = Ecyc_vdw(r, m, "P")
                    if np.isfinite(e):
                        d[f"E_cyc_{m}_i"] = e
    recs = []
    for k, v in sorted(vd.items()):
        f, pa, R = k
        i = ideal.get(k, {})
        Tc = v.get("Tc_naive_K")

        def E(n):
            return v["W_J"] / (n * M_H2 * KWH) if isinstance(n, float) and n > 0 and isinstance(Tc, float) and Tc > 400 else NAN
        rec = dict(f_kHz=f, PA_atm=pa, R0_um=R, W_v=v["W_J"], W_i=i.get("W_i", NAN), Mach_v=v["max_Mach"], phi_v=v["packing_max"], Wr_v=v["W_ratio"], Tmax_v=v["Tmax_K"],
                   E_naive_fz_i=i.get("E_naive_fz_i", NAN), E_naive_fz_V=E(v.get("H2_fz_V")), E_naive_fz_P=E(v.get("H2_fz_P")), E_naive_rb_i=i.get("E_naive_rb_i", NAN), E_naive_rb_V=E(v.get("H2_rb_V")),
                   E_cyc_fz_i=i.get("E_cyc_fz_i", NAN), E_cyc_fz_V=Ecyc_vdw(v, "fz", "V"), E_cyc_fz_P=Ecyc_vdw(v, "fz", "P"), E_cyc_rb_i=i.get("E_cyc_rb_i", NAN),
                   E_cyc_rb_V=Ecyc_vdw(v, "rb", "V"), E_cyc_rb_P=Ecyc_vdw(v, "rb", "P"))
        rec["r_W"] = rec["W_v"] / rec["W_i"] if rec["W_i"] > 0 else NAN
        rec["r_naive_fz_V"] = rec["E_naive_fz_V"] / rec["E_naive_fz_i"]
        rec["r_cyc_fz_V"] = rec["E_cyc_fz_V"] / rec["E_cyc_fz_i"]
        recs.append(rec)
    write_csv(OUT / "h2_map_vdw_vs_ideal.csv", recs)
    print(f"# Analisi 3 - pavimento H2 (Ar-H2O) con vdW\n\nPunti vdW: {len(recs)}; con E_cyc frozen V: {sum(np.isfinite(r['E_cyc_fz_V']) for r in recs)}; con E_cyc rebound V: {sum(np.isfinite(r['E_cyc_rb_V']) for r in recs)}; "
          f"con ideale per ciclo frozen: {sum(np.isfinite(r['E_cyc_fz_i']) for r in recs)}\n")

    def best(key, cond=lambda r: True):
        s = [r for r in recs if np.isfinite(r[key]) and cond(r)]
        return min(s, key=lambda r: r[key]) if s else None
    print("| trattamento | contabilita' | EOS | criterio | minimo | posizione | Mach vdW | phi vdW | W max/min vdW |\n|---|---|---|---|---|---|---|---|---|")
    mins = []
    for mode, acc, eos, key in (("frozen", "naive", "ideale", "E_naive_fz_i"), ("frozen", "naive", "vdW V", "E_naive_fz_V"), ("frozen", "naive", "vdW P", "E_naive_fz_P"),
                                ("frozen", "per ciclo", "ideale", "E_cyc_fz_i"), ("frozen", "per ciclo", "vdW V", "E_cyc_fz_V"), ("frozen", "per ciclo", "vdW P", "E_cyc_fz_P"),
                                ("rebound", "naive", "ideale", "E_naive_rb_i"), ("rebound", "naive", "vdW V", "E_naive_rb_V"),
                                ("rebound", "per ciclo", "ideale", "E_cyc_rb_i"), ("rebound", "per ciclo", "vdW V", "E_cyc_rb_V"), ("rebound", "per ciclo", "vdW P", "E_cyc_rb_P")):
        for cname, c in (("all", lambda r: True), ("Mach<=1", lambda r: not r["Mach_v"] > 1), ("Mach<=1, phi<=0.5", lambda r: not r["Mach_v"] > 1 and not r["phi_v"] > 0.5),
                         ("periodic (W max/min<=1.5)", lambda r: r["Wr_v"] <= 1.5)):
            b = best(key, c)
            if b:
                mins.append(dict(mode=mode, accounting=acc, eos=eos, criterion=cname, E_min=b[key], f_kHz=b["f_kHz"], PA_atm=b["PA_atm"], R0_um=b["R0_um"], Mach_v=b["Mach_v"], phi_v=b["phi_v"], Wr_v=b["Wr_v"]))
                print(f"| {mode} | {acc} | {eos} | {cname} | {b[key]:.4g} | {b['f_kHz']:g} kHz, {b['PA_atm']:g} atm, R0 {b['R0_um']:g} um | {b['Mach_v']:.2f} | {b['phi_v']:.2f} | {b['Wr_v']:.2f} |")
    write_csv(OUT / "h2_minima.csv", mins)
    for key in ("r_W", "r_naive_fz_V", "r_cyc_fz_V"):
        x = np.array([r[key] for r in recs if np.isfinite(r[key])])
        if len(x):
            q = np.percentile(x, [10, 50, 90])
            print(f"\nRapporto {key}: n {len(x)}, min {x.min():.3g}, 10% {q[0]:.3g}, mediana {q[1]:.3g}, 90% {q[2]:.3g}, max {x.max():.3g}")
    print("\nDieci migliori H2 (frozen per ciclo, vdW V): " + "; ".join(f"{r['E_cyc_fz_V']:.3g} ({r['f_kHz']:g}/{r['PA_atm']:g}/{r['R0_um']:g}; ideale {r['E_cyc_fz_i']:.3g}; Mach {r['Mach_v']:.2f}; phi {r['phi_v']:.2f}; Wr {r['Wr_v']:.1f})"
                                                                     for r in sorted([r for r in recs if np.isfinite(r['E_cyc_fz_V'])], key=lambda r: r['E_cyc_fz_V'])[:10]))
    print("\nMach>1 nei punti: " + str(sum(r["Mach_v"] > 1 for r in recs)) + f"/{len(recs)}; phi>0.5: {sum(r['phi_v'] > 0.5 for r in recs)}")


if __name__ == "__main__":
    main()
