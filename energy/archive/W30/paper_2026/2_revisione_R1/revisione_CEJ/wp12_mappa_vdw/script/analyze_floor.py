"""WP12 analisi 1: mappa del pavimento CO2->CO (Ar-CO2) con vdW e confronto punto per punto con l'ideale di WP3.
Scrive data/map_vdw_vs_ideal.csv (un record per punto di griglia y = 0.2, 400 punti), data/floor_minima_vdw.csv, data/floor_by_frequency_vdw.csv, data/ratio_stats.csv,
data/near_min_region.csv, data/y_variants.csv e data/analysis_floor_out.md (stdout)."""
import numpy as np

from floor_data import E, E_cyc_vdw, F_GRID, PA_GRID, R_GRID, fnum, load_ideal, load_vdw
from wp12_common import KWH, M_CO2, OUT, finite_pos, write_csv

NAN = float("nan")


def build():
    V, I = load_vdw(), load_ideal()
    recs = []
    for f in F_GRID:
        for pa in PA_GRID:
            for R in R_GRID:
                y = 0.2
                v = V.get(("ArCO2_y0.2", y, float(f), float(pa), float(R)))
                i = I.get((y, float(f), float(pa), float(R)), {})
                rec = dict(f_kHz=f, PA_atm=pa, R0_um=R)
                # ideale
                rec.update(W_i=i.get("W_J", NAN), n_fz_i=i.get("CO_fz", NAN), n_rb_i=i.get("CO_rb", NAN), Mach_i=i.get("Mach", NAN), Wratio_i=i.get("W_ratio", NAN))
                rec["E_naive_fz_i"] = E(i.get("W_J"), i.get("CO_fz"), i.get("Tc_K"))
                rec["E_naive_rb_i"] = E(i.get("W_J"), i.get("CO_rb"), i.get("Tc_K"))
                rec["E_cyc_fz_i"] = i.get("E_cyc_fz", NAN)
                rec["E_cyc_rb_i"] = i.get("E_cyc_rb", NAN)
                if v is not None:
                    Tc = v.get("Tc_naive_K")
                    rec.update(W_v=v["W_J"], Tmax_v=v["Tmax_K"], Mach_v=v["max_Mach"], phi_v=v["packing_max"], Wratio_v=v["W_ratio"],
                               n_fz_V=fnum(v.get("CO_fz_V")), n_fz_P=fnum(v.get("CO_fz_P")), n_rb_V=fnum(v.get("CO_rb_V")), n_rb_P=fnum(v.get("CO_rb_P")))
                    rec["E_naive_fz_V"] = E(v["W_J"], v.get("CO_fz_V"), Tc)
                    rec["E_naive_fz_P"] = E(v["W_J"], v.get("CO_fz_P"), Tc)
                    rec["E_naive_rb_V"] = E(v["W_J"], v.get("CO_rb_V"), Tc)
                    rec["E_naive_rb_P"] = E(v["W_J"], v.get("CO_rb_P"), Tc)
                    for m in ("fz", "rb"):
                        for d in ("V", "P"):
                            rec[f"E_cyc_{m}_{d}"] = E_cyc_vdw(v, m, d)
                    rec["src"] = v.get("_src")
                else:
                    for k in ("W_v", "Tmax_v", "Mach_v", "phi_v", "Wratio_v", "n_fz_V", "n_fz_P", "n_rb_V", "n_rb_P", "E_naive_fz_V", "E_naive_fz_P", "E_naive_rb_V", "E_naive_rb_P",
                              "E_cyc_fz_V", "E_cyc_fz_P", "E_cyc_rb_V", "E_cyc_rb_P"):
                        rec[k] = NAN
                    rec["src"] = ""
                for a, b, nm in (("W_v", "W_i", "r_W"), ("n_fz_V", "n_fz_i", "r_n_fz_V"), ("n_fz_P", "n_fz_i", "r_n_fz_P"), ("n_rb_V", "n_rb_i", "r_n_rb_V"),
                                 ("E_naive_fz_V", "E_naive_fz_i", "r_E_naive_fz_V"), ("E_naive_fz_P", "E_naive_fz_i", "r_E_naive_fz_P"), ("E_naive_rb_V", "E_naive_rb_i", "r_E_naive_rb_V"),
                                 ("E_cyc_fz_V", "E_cyc_fz_i", "r_E_cyc_fz_V"), ("E_cyc_fz_P", "E_cyc_fz_i", "r_E_cyc_fz_P"), ("E_cyc_rb_V", "E_cyc_rb_i", "r_E_cyc_rb_V"), ("E_cyc_rb_P", "E_cyc_rb_i", "r_E_cyc_rb_P")):
                    x, z = rec.get(a, NAN), rec.get(b, NAN)
                    rec[nm] = x / z if np.isfinite(x) and np.isfinite(z) and z > 0 else NAN
                rec["flag_Mach_gt1_v"] = bool(rec["Mach_v"] > 1) if np.isfinite(rec["Mach_v"]) else ""
                rec["flag_phi_gt05_v"] = bool(rec["phi_v"] > 0.5) if np.isfinite(rec["phi_v"]) else ""
                rec["flag_Mach_gt1_i"] = bool(rec["Mach_i"] > 1) if np.isfinite(rec["Mach_i"]) else ""
                recs.append(rec)
    return recs, V, I


def where(r):
    return f"{r['f_kHz']:g} kHz, {r['PA_atm']:g} atm, R0 {r['R0_um']:g} um"


def best(recs, key, cond=lambda r: True):
    s = [r for r in recs if np.isfinite(r.get(key, NAN)) and cond(r)]
    return min(s, key=lambda r: r[key]) if s else None


CRITS = (("all", lambda r: True),
         ("Mach<=1", lambda r: not r["Mach_v"] > 1),
         ("Mach<=1, phi<=0.5", lambda r: (not r["Mach_v"] > 1) and (not r["phi_v"] > 0.5)),
         ("periodic (W max/min<=1.5)", lambda r: r["Wratio_v"] <= 1.5),
         ("Mach<=1, phi<=0.5, periodic", lambda r: (not r["Mach_v"] > 1) and (not r["phi_v"] > 0.5) and r["Wratio_v"] <= 1.5))


def main():
    recs, V, I = build()
    write_csv(OUT / "map_vdw_vs_ideal.csv", recs)
    nv = sum(1 for r in recs if np.isfinite(r["W_v"]))
    print(f"# Analisi 1 - mappa del pavimento CO2->CO, Ar-CO2 y = 0.2, vdW\n\nPunti di griglia: {len(recs)}; con run vdW: {nv}; con E_cyc frozen V: {sum(np.isfinite(r['E_cyc_fz_V']) for r in recs)}; "
          f"con E_cyc rebound V: {sum(np.isfinite(r['E_cyc_rb_V']) for r in recs)}; con E_cyc frozen ideale: {sum(np.isfinite(r['E_cyc_fz_i']) for r in recs)}\n")
    # --- minimi globali
    mins = []
    print("## 1. Minimi globali (kWh/kg di CO2): naive (W medio / resa del collasso piu' forte dei primi 5 cicli) e per ciclo\n")
    print("| trattamento | contabilita' | EOS / stato | criterio (flag da vdW) | minimo | posizione | Mach vdW | phi vdW | W max/min vdW | n punti validi |\n|---|---|---|---|---|---|---|---|---|---|")
    series = [("frozen", "naive", "ideale", "E_naive_fz_i"), ("frozen", "naive", "vdW V", "E_naive_fz_V"), ("frozen", "naive", "vdW P", "E_naive_fz_P"),
              ("frozen", "per ciclo", "ideale (candidati WP3/WP3b)", "E_cyc_fz_i"), ("frozen", "per ciclo", "vdW V", "E_cyc_fz_V"), ("frozen", "per ciclo", "vdW P", "E_cyc_fz_P"),
              ("rebound", "naive", "ideale", "E_naive_rb_i"), ("rebound", "naive", "vdW V", "E_naive_rb_V"),
              ("rebound", "per ciclo", "ideale (candidati WP3/WP3b)", "E_cyc_rb_i"), ("rebound", "per ciclo", "vdW V (candidati)", "E_cyc_rb_V"), ("rebound", "per ciclo", "vdW P (candidati)", "E_cyc_rb_P")]
    CRIT_I = (("all", lambda r: True), ("Mach<=1 (ideale)", lambda r: not r["Mach_i"] > 1), ("periodic (W max/min<=1.5, ideale)", lambda r: r["Wratio_i"] <= 1.5))
    for mode, acc, eos, key in series:
        for cname, cc in (CRIT_I if key.endswith("_i") else CRITS):
            b = best(recs, key, cc)
            if b is None:
                continue
            n = sum(1 for r in recs if np.isfinite(r[key]) and cc(r))
            mins.append(dict(mode=mode, accounting=acc, eos=eos, criterion=cname, E_min=b[key], f_kHz=b["f_kHz"], PA_atm=b["PA_atm"], R0_um=b["R0_um"], Mach_v=b["Mach_v"], phi_v=b["phi_v"],
                             Wratio_v=b["Wratio_v"], n_valid=n))
            print(f"| {mode} | {acc} | {eos} | {cname} | {b[key]:.4g} | {where(b)} | {b['Mach_v']:.2f} | {b['phi_v']:.2f} | {b['Wratio_v']:.2f} | {n} |")
    write_csv(OUT / "floor_minima_vdw.csv", mins)
    # --- per frequenza
    print("\n## 2. Minimo per frequenza (su PA, R0): kWh/kg, (PA atm, R0 um)\n")
    cols = [("ideale per ciclo", "E_cyc_fz_i"), ("vdW V per ciclo", "E_cyc_fz_V"), ("vdW P per ciclo", "E_cyc_fz_P"), ("ideale naive", "E_naive_fz_i"), ("vdW V naive", "E_naive_fz_V"),
            ("rebound ideale per ciclo", "E_cyc_rb_i"), ("rebound vdW V per ciclo", "E_cyc_rb_V"), ("rebound vdW P per ciclo", "E_cyc_rb_P"), ("rebound ideale naive", "E_naive_rb_i"), ("rebound vdW V naive", "E_naive_rb_V")]
    print("| f kHz | " + " | ".join(c[0] for c in cols) + " |\n|" + "---|" * (len(cols) + 1))
    byf = []
    for f in F_GRID:
        rec, line = dict(f_kHz=f), [f"{f:g}"]
        for lab, key in cols:
            b = best([r for r in recs if r["f_kHz"] == f], key)
            if b is None:
                line.append("-")
                continue
            line.append(f"{b[key]:.3g} ({b['PA_atm']:g}, {b['R0_um']:g}){'*' if b['Mach_v'] > 1 else ''}{'+' if b['phi_v'] > 0.5 else ''}")
            rec[key], rec[key + "_PA"], rec[key + "_R0"], rec[key + "_Mach_v"], rec[key + "_phi_v"] = b[key], b["PA_atm"], b["R0_um"], b["Mach_v"], b["phi_v"]
        byf.append(rec)
        print("| " + " | ".join(line) + " |")
    print("\n(* = Mach vdW > 1; + = phi = n b > 0.5 nel run vdW)\n")
    write_csv(OUT / "floor_by_frequency_vdw.csv", byf)
    # --- rapporti punto per punto
    print("## 3. Rapporti vdW/ideale punto per punto (400 punti; mediana e percentili 10-90%)\n")
    print("| grandezza | n punti | min | 10% | mediana | 90% | max |\n|---|---|---|---|---|---|---|")
    stats = []

    def stat(label, key, cond=lambda r: True):
        x = np.array([r[key] for r in recs if np.isfinite(r[key]) and cond(r)])
        if len(x) == 0:
            return
        q = np.percentile(x, [10, 50, 90])
        stats.append(dict(subset=label, quantity=key, n=len(x), min=x.min(), p10=q[0], median=q[1], p90=q[2], max=x.max()))
        print(f"| {label}: {key} | {len(x)} | {x.min():.3g} | {q[0]:.3g} | {q[1]:.3g} | {q[2]:.3g} | {x.max():.3g} |")
    for key in ("r_W", "r_n_fz_V", "r_n_fz_P", "r_E_naive_fz_V", "r_E_naive_fz_P", "r_n_rb_V", "r_E_naive_rb_V", "r_E_cyc_fz_V", "r_E_cyc_fz_P", "r_E_cyc_rb_V", "r_E_cyc_rb_P"):
        stat("all", key)
    rel = lambda r: (np.isfinite(r["E_naive_fz_i"]) and r["E_naive_fz_i"] < 100) or (np.isfinite(r["E_naive_fz_V"]) and r["E_naive_fz_V"] < 100)  # noqa: E731
    print("\nSolo punti rilevanti (E naive frozen < 100 kWh/kg in almeno uno dei due modelli):\n")
    for key in ("r_W", "r_n_fz_V", "r_n_fz_P", "r_E_naive_fz_V", "r_E_naive_fz_P", "r_E_naive_rb_V", "r_E_cyc_fz_V", "r_E_cyc_fz_P"):
        stat("E<100", key, rel)
    # Spearman
    def spear(a, b, cond=lambda r: True):
        s = [(r[a], r[b]) for r in recs if np.isfinite(r[a]) and np.isfinite(r[b]) and cond(r)]
        if len(s) < 5:
            return NAN, len(s)
        x, y = np.array(s).T
        rx, ry = np.argsort(np.argsort(x)), np.argsort(np.argsort(y))
        return float(np.corrcoef(rx, ry)[0, 1]), len(s)
    for a, b in (("E_naive_fz_i", "E_naive_fz_V"), ("E_naive_fz_i", "E_naive_fz_P"), ("E_naive_rb_i", "E_naive_rb_V"), ("W_i", "W_v")):
        rho, n = spear(a, b)
        print(f"\nSpearman {a} vs {b}: {rho:.3f} (n = {n})")
        stats.append(dict(subset="all", quantity=f"spearman {a} vs {b}", n=n, median=rho))
    write_csv(OUT / "ratio_stats.csv", stats)
    # --- regione vicina al minimo
    print("\n## 4. Regione vicina al minimo (per ciclo frozen, vdW V, y = 0.2)\n")
    near = []
    for lab, key in (("vdW V per ciclo", "E_cyc_fz_V"), ("vdW P per ciclo", "E_cyc_fz_P"), ("ideale per ciclo (candidati)", "E_cyc_fz_i"), ("vdW V naive", "E_naive_fz_V"), ("ideale naive", "E_naive_fz_i"),
                     ("rebound vdW V per ciclo (candidati)", "E_cyc_rb_V"), ("rebound ideale per ciclo (candidati)", "E_cyc_rb_i"), ("rebound vdW V naive", "E_naive_rb_V"), ("rebound ideale naive", "E_naive_rb_i")):
        b = best(recs, key)
        if b is None:
            continue
        for tol in (0.15, 0.30):
            s = sorted([r for r in recs if np.isfinite(r[key]) and r[key] <= (1 + tol) * b[key]], key=lambda r: r[key])
            fs, ps, rs = sorted({r["f_kHz"] for r in s}), sorted({r["PA_atm"] for r in s}), sorted({r["R0_um"] for r in s})
            nm = sum(1 for r in s if r["Mach_v"] > 1)
            npk = sum(1 for r in s if r["phi_v"] > 0.5)
            nper = sum(1 for r in s if r["Wratio_v"] <= 1.5)
            near.append(dict(series=lab, min=b[key], at=where(b), tol=tol, n_points=len(s), f_range=f"{fs[0]:g}-{fs[-1]:g}", PA_range=f"{ps[0]:g}-{ps[-1]:g}", R0_range=f"{rs[0]:g}-{rs[-1]:g}",
                             n_Mach_gt1=nm, n_phi_gt05=npk, n_periodic=nper))
            print(f"- {lab}: min {b[key]:.3g} ({where(b)}); entro +{int(tol * 100)}%: {len(s)} punti, f {fs[0]:g}-{fs[-1]:g} kHz, PA {ps[0]:g}-{ps[-1]:g} atm, R0 {rs[0]:g}-{rs[-1]:g} um; "
                  f"Mach vdW>1: {nm}, phi>0.5: {npk}, periodici: {nper}")
    write_csv(OUT / "near_min_region.csv", near)
    print("\nDieci migliori (frozen per ciclo, vdW V): " + "; ".join(f"{r['E_cyc_fz_V']:.3g} ({r['f_kHz']:g}/{r['PA_atm']:g}/{r['R0_um']:g}; M {r['Mach_v']:.2f}, phi {r['phi_v']:.2f}, Wr {r['Wratio_v']:.2f})"
                                                                for r in sorted([r for r in recs if np.isfinite(r['E_cyc_fz_V'])], key=lambda r: r['E_cyc_fz_V'])[:10]))
    print("\nDieci migliori (frozen per ciclo, vdW P): " + "; ".join(f"{r['E_cyc_fz_P']:.3g} ({r['f_kHz']:g}/{r['PA_atm']:g}/{r['R0_um']:g}; M {r['Mach_v']:.2f}, phi {r['phi_v']:.2f}, Wr {r['Wratio_v']:.2f})"
                                                                for r in sorted([r for r in recs if np.isfinite(r['E_cyc_fz_P'])], key=lambda r: r['E_cyc_fz_P'])[:10]))
    print("\nDieci migliori (frozen per ciclo, ideale; candidati): " + "; ".join(f"{r['E_cyc_fz_i']:.3g} ({r['f_kHz']:g}/{r['PA_atm']:g}/{r['R0_um']:g}; ratio vdW V {r['r_E_cyc_fz_V']:.2f})"
                                                                           for r in sorted([r for r in recs if np.isfinite(r['E_cyc_fz_i'])], key=lambda r: r['E_cyc_fz_i'])[:10]))
    # --- flag complessivi
    print("\n## 5. Flag (punti con run vdW)\n")
    ok = [r for r in recs if np.isfinite(r["W_v"])]
    print(f"- vdW: Mach>1 in {sum(r['Mach_v'] > 1 for r in ok)}/{len(ok)}; phi>0.5 in {sum(r['phi_v'] > 0.5 for r in ok)}/{len(ok)}; phi>0.7 in {sum(r['phi_v'] > 0.7 for r in ok)}; "
          f"W max/min>1.5 in {sum(r['Wratio_v'] > 1.5 for r in ok)}")
    oki = [r for r in recs if np.isfinite(r["Mach_i"])]
    print(f"- ideale (WP3): Mach>1 in {sum(r['Mach_i'] > 1 for r in oki)}/{len(oki)}")
    # --- varianti di y sui candidati
    yv = []
    for k, v in V.items():
        if k[1] != 0.2 and v.get("_src") == "cand_vdw.csv":
            f, pa, R = k[2], k[3], k[4]
            rec = dict(y=k[1], f_kHz=f, PA_atm=pa, R0_um=R, Mach_v=v["max_Mach"], phi_v=v["packing_max"], Wratio_v=v["W_ratio"])
            for m in ("fz", "rb"):
                for d in ("V", "P"):
                    rec[f"E_cyc_{m}_{d}"] = E_cyc_vdw(v, m, d)
            i = I.get((k[1], float(f), float(pa), float(R)), {})
            rec["E_cyc_fz_i"], rec["E_cyc_rb_i"] = i.get("E_cyc_fz", NAN), i.get("E_cyc_rb", NAN)
            yv.append(rec)
    if yv:
        write_csv(OUT / "y_variants.csv", sorted(yv, key=lambda r: (r["y"], r["f_kHz"], r["PA_atm"], r["R0_um"])))
        print("\n## 6. Varianti di y sui candidati (per ciclo)\n")
        print("| y | f | PA | R0 | frozen ideale | frozen vdW V | frozen vdW P | rebound ideale | rebound vdW V | rebound vdW P | Mach | phi |\n|---|---|---|---|---|---|---|---|---|---|---|---|")
        for r in sorted(yv, key=lambda r: (r["y"], r["E_cyc_fz_V"] if np.isfinite(r["E_cyc_fz_V"]) else 1e99)):
            g = lambda x: f"{x:.3g}" if np.isfinite(x) else "-"  # noqa: E731
            print(f"| {r['y']:g} | {r['f_kHz']:g} | {r['PA_atm']:g} | {r['R0_um']:g} | {g(r['E_cyc_fz_i'])} | {g(r['E_cyc_fz_V'])} | {g(r['E_cyc_fz_P'])} | {g(r['E_cyc_rb_i'])} | {g(r['E_cyc_rb_V'])} | {g(r['E_cyc_rb_P'])} | {r['Mach_v']:.2f} | {r['phi_v']:.2f} |")


if __name__ == "__main__":
    main()
