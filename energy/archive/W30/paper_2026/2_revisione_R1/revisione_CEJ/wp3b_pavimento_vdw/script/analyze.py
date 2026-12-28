"""Analisi WP3b: confronto vdW / ideale del pavimento di costo, del riferimento (scenario 10 W/mL, 3500 mL-1), dei punti chiave e della mini-griglia, di Henglein (Tab. 7/S13).
Legge data/key.csv, data/grid.csv, data/coupled.csv; scrive data/*.csv e stampa tabelle markdown (salvate in data/analysis_out.md da run_analysis.bat o con redirect)."""
import numpy as np

from wp3b_common import KWH, M_CO2, M_H2, OUT, WP3_DATA, eps_merouani, read_csv, write_csv

IAC, NB, F_REF = 10.0, 3500.0, 26.5e3


def is_h2(r):
    return str(r["gas"]).startswith("ArH2O")


def prod(r):
    return "H2" if is_h2(r) else "CO"


def nval(r, mode, d, k=None):
    """resa del prodotto (mol/bolla): naive (k=None) o del ciclo k."""
    key = f"{prod(r)}_{mode}_{d}" + ("" if k is None else f"_c{k}")
    v = r.get(key)
    return v if isinstance(v, float) and np.isfinite(v) else np.nan


def floor_cyc(r, mode, d):
    M = M_H2 if is_h2(r) else M_CO2
    ns = [nval(r, mode, d, k) for k in (5, 6, 7)]
    if any(np.isnan(n) for n in ns):
        return np.nan
    ns = [max(n, 0.0) for n in ns]
    Tc = max(r.get(f"Tc_{d}_c{k}") if isinstance(r.get(f"Tc_{d}_c{k}"), float) else 0.0 for k in (5, 6, 7))
    if sum(ns) <= 0 or Tc <= 400:
        return np.nan
    return (r["W5"] + r["W6"] + r["W7"]) / (sum(ns) * M * KWH)


def floor_naive(r, mode, d):
    M = M_H2 if is_h2(r) else M_CO2
    n = nval(r, mode, d)
    if np.isnan(n) or n <= 0 or not isinstance(r.get("W_J"), float):
        return np.nan
    return r["W_J"] / (n * M * KWH)


def nsum(r, mode, d):
    ns = [nval(r, mode, d, k) for k in (5, 6, 7)]
    return np.nan if any(np.isnan(n) for n in ns) else sum(max(n, 0.0) for n in ns)


def load():
    rows = []
    for fn in ("key.csv", "grid.csv", "extra.csv"):
        try:
            rr = read_csv(OUT / fn)
            for r in rr:
                r["src"] = fn[:-4]
            rows += rr
        except FileNotFoundError:
            pass
    rows = [r for r in rows if not r.get("err", "").startswith("ERR") and isinstance(r.get("W_J"), float)]
    # tag unici (key e grid non si sovrappongono per costruzione); in caso contrario vince il primo
    seen, out = set(), []
    for r in rows:
        if r["tag"] in seen:
            continue
        seen.add(r["tag"])
        out.append(r)
    return out


def point_key(r):
    return (r["gas"], r["f_kHz"], r["PA_atm"], r["R0_um"], r["T_liquid"])


def pairs(rows):
    """dict punto -> {'ideal': riga, 'vdw': riga}"""
    d = {}
    for r in rows:
        d.setdefault(point_key(r), {})[r["eos"]] = r
    return {k: v for k, v in d.items() if "ideal" in v and "vdw" in v}


def fmt(x, p=3):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return "-"
    return f"{x:.{p}g}"


def main():
    rows = load()
    P = pairs(rows)
    out = []
    # ---------------------------------------------------------------- tabella confronto per tutti i punti
    cmp_rows = []
    for k, v in P.items():
        i, w = v["ideal"], v["vdw"]
        rec = dict(src=w["src"], gas=k[0], f_kHz=k[1], PA_atm=k[2], R0_um=k[3], T_liquid=k[4], label=w.get("label", ""),
                   W_ideal=i["W_J"], W_vdw=w["W_J"], W_ratio_vdw_ideal=w["W_J"] / i["W_J"], Wspread_ideal=i["W_ratio"], Wspread_vdw=w["W_ratio"],
                   Mach_ideal=i["max_Mach"], Mach_vdw=w["max_Mach"], nb_ideal=i["packing_max"], nb_vdw=w["packing_max"], Tmax_ideal=i["Tmax_K"], Tmax_vdw=w["Tmax_K"],
                   Rmin_ideal_um=i["Rmin_um"], Rmin_vdw_um=w["Rmin_um"])
        for mode in ("fz", "rb"):
            ei, ev_V, ev_P = floor_cyc(i, mode, "P"), floor_cyc(w, mode, "V"), floor_cyc(w, mode, "P")
            rec[f"floor_cyc_{mode}_ideal"], rec[f"floor_cyc_{mode}_vdw_V"], rec[f"floor_cyc_{mode}_vdw_P"] = ei, ev_V, ev_P
            rec[f"floor_cyc_{mode}_ratio_V"], rec[f"floor_cyc_{mode}_ratio_P"] = ev_V / ei, ev_P / ei
            rec[f"floor_naive_{mode}_ideal"], rec[f"floor_naive_{mode}_vdw_V"], rec[f"floor_naive_{mode}_vdw_P"] = floor_naive(i, mode, "P"), floor_naive(w, mode, "V"), floor_naive(w, mode, "P")
            rec[f"nsum_{mode}_ratio_V"] = nsum(w, mode, "V") / nsum(i, mode, "P")
            rec[f"nsum_{mode}_ratio_P"] = nsum(w, mode, "P") / nsum(i, mode, "P")
            rec[f"nnaive_{mode}_ratio_V"] = nval(w, mode, "V") / nval(i, mode, "P")
            rec[f"nnaive_{mode}_ratio_P"] = nval(w, mode, "P") / nval(i, mode, "P")
        rec["flag_mach_vdw"] = w["max_Mach"] > 1
        rec["flag_dense_vdw"] = w["packing_max"] > 0.5
        rec["flag_mach_ideal"] = i["max_Mach"] > 1
        rec["flag_nonphys_ideal"] = (i["max_Mach"] > 1) or (i["packing_max"] >= 1)
        cmp_rows.append(rec)
    cmp_rows.sort(key=lambda r: (r["gas"], r["f_kHz"], r["PA_atm"], r["R0_um"]))
    write_csv(OUT / "compare_all_points.csv", cmp_rows)

    # ---------------------------------------------------------------- A. riferimento
    ref = [r for r in cmp_rows if r["label"].startswith("a:")]
    # ---------------------------------------------------------------- B. punti chiave
    keyc = [r for r in cmp_rows if r["label"][:2] in ("b:", "c:", "d:", "a:")]
    print("### Punti chiave: W, diagnostici, pavimento per ciclo (kWh/kg), rapporti vdW/ideale\n")
    print("| punto | gas | f kHz | PA atm | R0 um | W ideale (J) | W vdW | W v/i | Mach i / v | n*b i / v | floor fz ideale | fz vdW(V) | v/i | fz vdW(P) | P/i | floor rb ideale | rb vdW(V) | v/i | rb vdW(P) | P/i |")
    print("|" + "---|" * 21)
    for r in keyc:
        print(f"| {r['label']} | {r['gas']} | {r['f_kHz']:g} | {r['PA_atm']:.4g} | {r['R0_um']:g} | {fmt(r['W_ideal'])} | {fmt(r['W_vdw'])} | {r['W_ratio_vdw_ideal']:.3f} | {r['Mach_ideal']:.2f} / {r['Mach_vdw']:.2f} | "
              f"{r['nb_ideal']:.2f} / {r['nb_vdw']:.2f} | {fmt(r['floor_cyc_fz_ideal'])} | {fmt(r['floor_cyc_fz_vdw_V'])} | {fmt(r['floor_cyc_fz_ratio_V'], 3)} | {fmt(r['floor_cyc_fz_vdw_P'])} | {fmt(r['floor_cyc_fz_ratio_P'], 3)} | "
              f"{fmt(r['floor_cyc_rb_ideal'])} | {fmt(r['floor_cyc_rb_vdw_V'])} | {fmt(r['floor_cyc_rb_ratio_V'], 3)} | {fmt(r['floor_cyc_rb_vdw_P'])} | {fmt(r['floor_cyc_rb_ratio_P'], 3)} |")

    # ---------------------------------------------------------------- C. minimi sulla griglia CO2 (y = 0.2) e candidati, ideale e vdW
    def minima(sel, label, rowsrc):
        res = []
        for mode in ("fz", "rb"):
            for var, col in (("ideal", f"floor_cyc_{mode}_ideal"), ("vdW (V)", f"floor_cyc_{mode}_vdw_V"), ("vdW (P)", f"floor_cyc_{mode}_vdw_P")):
                for crit, c in (("all", lambda r: True),
                                ("Mach<=1", lambda r, v=var: not (r["flag_mach_ideal"] if v == "ideal" else r["flag_mach_vdw"])),
                                ("Mach<=1 and n*b<=0.5", lambda r, v=var: (r["Mach_ideal"] <= 1 and r["nb_ideal"] <= 0.5) if v == "ideal" else (r["Mach_vdw"] <= 1 and r["nb_vdw"] <= 0.5)),
                                ("periodic (W max/min<=1.5)", lambda r, v=var: (r["Wspread_ideal"] if v == "ideal" else r["Wspread_vdw"]) <= 1.5)):
                    s = [r for r in rowsrc if sel(r) and np.isfinite(r[col]) and c(r)]
                    if not s:
                        res.append(dict(group=label, mode=mode, eos=var, criterion=crit, n=0))
                        continue
                    b = min(s, key=lambda r: r[col])
                    res.append(dict(group=label, mode=mode, eos=var, criterion=crit, E_floor=b[col], f_kHz=b["f_kHz"], PA_atm=b["PA_atm"], R0_um=b["R0_um"], n_points=len(s),
                                    Mach_vdw=b["Mach_vdw"], nb_vdw=b["nb_vdw"], Mach_ideal=b["Mach_ideal"], nb_ideal=b["nb_ideal"],
                                    E_ideal_same_point=b[f"floor_cyc_{mode}_ideal"], E_vdwV_same_point=b[f"floor_cyc_{mode}_vdw_V"], E_vdwP_same_point=b[f"floor_cyc_{mode}_vdw_P"]))
        return res

    co2 = lambda r: r["gas"] == "ArCO2_y0.2" and r["T_liquid"] == 300.0 and 150 <= r["f_kHz"] <= 500 and r["src"] != "extra"  # noqa: E731  (mini-griglia: key + grid)
    co2_ext = lambda r: r["gas"] == "ArCO2_y0.2" and r["T_liquid"] == 300.0  # noqa: E731  (mini-griglia + punti extra)
    h2_all = lambda r: r["gas"] == "ArH2O_y0" and r["T_liquid"] == 300.0  # noqa: E731
    mins = minima(co2, "CO2->CO y=0.2 mini-grid", cmp_rows) + minima(co2_ext, "CO2->CO y=0.2 mini-grid + extra", cmp_rows) + minima(h2_all, "H2 (Ar-H2O) key + extra points, 300 K", cmp_rows)
    write_csv(OUT / "grid_minima.csv", mins)
    print("\n### Minimi del pavimento per ciclo (kWh/kg)\n")
    print("| gruppo | trattamento | EOS (stato chimico) | criterio | minimo | posizione | n punti | Mach vdW | n*b vdW | stesso punto: ideale / vdW(V) / vdW(P) |\n|---|---|---|---|---|---|---|---|---|---|")
    for m in mins:
        tm = 'frozen' if m['mode'] == 'fz' else 'rebound'
        if m.get("n", 1) == 0:
            print(f"| {m['group']} | {tm} | {m['eos']} | {m['criterion']} | - | nessun punto | 0 | | | |")
            continue
        print(f"| {m['group']} | {tm} | {m['eos']} | {m['criterion']} | {m['E_floor']:.3g} | {m['f_kHz']:g} kHz, {m['PA_atm']:g} atm, R0 {m['R0_um']:g} | {m['n_points']} | {m['Mach_vdw']:.2f} | {m['nb_vdw']:.2f} | "
              f"{fmt(m['E_ideal_same_point'])} / {fmt(m['E_vdwV_same_point'])} / {fmt(m['E_vdwP_same_point'])} |")

    # ---------------------------------------------------------------- D. classifica: 10 migliori per ideale e per vdW(V)
    g = [r for r in cmp_rows if co2(r)]
    gx = [r for r in cmp_rows if co2_ext(r)]
    print("\n### Dieci migliori punti per ciclo, mini-griglia + extra\n")
    for mode in ("fz", "rb"):
        for var, col in (("ideal", f"floor_cyc_{mode}_ideal"), ("vdW (V)", f"floor_cyc_{mode}_vdw_V")):
            s = sorted([r for r in gx if np.isfinite(r[col])], key=lambda r: r[col])[:10]
            print(f"**{'frozen' if mode == 'fz' else 'rebound'}, {var}**: " + "; ".join(f"{r[col]:.3g} ({r['f_kHz']:g}/{r['PA_atm']:g}/{r['R0_um']:g}; ideal {fmt(r[f'floor_cyc_{mode}_ideal'], 3)}, vdW(V) {fmt(r[f'floor_cyc_{mode}_vdw_V'], 3)})" for r in s) + "\n")
    gh = [r for r in cmp_rows if h2_all(r)]
    print("\n### H2: punti calcolati (pavimento per ciclo, kWh/kg)\n")
    print("| f kHz | PA atm | R0 um | W v/i | frozen ideale | frozen vdW(V) | v/i | frozen vdW(P) | rebound ideale | rebound vdW(V) | v/i | rebound vdW(P) | W max/min i / v | n*b vdW | Mach vdW |\n|" + "---|" * 15)
    for r in sorted(gh, key=lambda r: r["floor_cyc_fz_ideal"] if np.isfinite(r["floor_cyc_fz_ideal"]) else 1e99):
        print(f"| {r['f_kHz']:g} | {r['PA_atm']:g} | {r['R0_um']:g} | {r['W_ratio_vdw_ideal']:.3f} | {fmt(r['floor_cyc_fz_ideal'])} | {fmt(r['floor_cyc_fz_vdw_V'])} | {fmt(r['floor_cyc_fz_ratio_V'])} | {fmt(r['floor_cyc_fz_vdw_P'])} | {fmt(r['floor_cyc_rb_ideal'])} | {fmt(r['floor_cyc_rb_vdw_V'])} | {fmt(r['floor_cyc_rb_ratio_V'])} | {fmt(r['floor_cyc_rb_vdw_P'])} | {r['Wspread_ideal']:.2f} / {r['Wspread_vdw']:.2f} | {r['nb_vdw']:.2f} | {r['Mach_vdw']:.2f} |")
    # distribuzione dei rapporti vdW(V)/ideale e vdW(P)/ideale sulla mini-griglia
    print("\n### Distribuzione dei rapporti vdW/ideale sulla mini-griglia (punti con valore finito)\n")
    print("| grandezza | n | min | 10% | mediana | 90% | max |\n|---|---|---|---|---|---|---|")
    stats = []
    for lab, col in (("W", "W_ratio_vdw_ideal"), ("resa per ciclo frozen, vdW(V)/ideale", "nsum_fz_ratio_V"), ("resa per ciclo frozen, vdW(P)/ideale", "nsum_fz_ratio_P"), ("resa per ciclo rebound, vdW(V)/ideale", "nsum_rb_ratio_V"), ("resa per ciclo rebound, vdW(P)/ideale", "nsum_rb_ratio_P"),
                     ("pavimento frozen, vdW(V)/ideale", "floor_cyc_fz_ratio_V"), ("pavimento frozen, vdW(P)/ideale", "floor_cyc_fz_ratio_P"),
                     ("pavimento rebound, vdW(V)/ideale", "floor_cyc_rb_ratio_V"), ("pavimento rebound, vdW(P)/ideale", "floor_cyc_rb_ratio_P")):
        x = np.array([r[col] for r in g if np.isfinite(r[col])])
        if len(x):
            q = np.percentile(x, [10, 50, 90])
            stats.append(dict(quantity=lab, n=len(x), min=x.min(), p10=q[0], median=q[1], p90=q[2], max=x.max()))
            print(f"| {lab} | {len(x)} | {x.min():.3f} | {q[0]:.3f} | {q[1]:.3f} | {q[2]:.3f} | {x.max():.3f} |")
    write_csv(OUT / "grid_ratio_stats.csv", stats)
    # correlazione di rango tra pavimento ideale e vdW(V)
    from scipy.stats import spearmanr
    for mode in ("fz", "rb"):
        s = [r for r in g if np.isfinite(r[f"floor_cyc_{mode}_ideal"]) and np.isfinite(r[f"floor_cyc_{mode}_vdw_V"])]
        if len(s) > 3:
            rho = spearmanr([r[f"floor_cyc_{mode}_ideal"] for r in s], [r[f"floor_cyc_{mode}_vdw_V"] for r in s])[0]
            print(f"\nCorrelazione di rango (Spearman) pavimento ideale-vdW(V), {mode}: {rho:.3f} su {len(s)} punti")
    # quanti punti hanno Mach>1 / n*b>0.5
    print("\n### Flag sulla mini-griglia (n punti: %d)\n" % len(g))
    print(f"- ideale: Mach>1 in {sum(r['flag_mach_ideal'] for r in g)}, n*b>=1 (non fisico) in {sum(r['nb_ideal'] >= 1 for r in g)}, n*b>0.5 in {sum(r['nb_ideal'] > 0.5 for r in g)}")
    print(f"- vdW: Mach>1 in {sum(r['flag_mach_vdw'] for r in g)}, n*b>0.5 in {sum(r['flag_dense_vdw'] for r in g)}, n*b>0.7 in {sum(r['nb_vdw'] > 0.7 for r in g)}; n*b min {min(r['nb_vdw'] for r in g):.2f}, max {max(r['nb_vdw'] for r in g):.2f}")

    # ---------------------------------------------------------------- E. tabella completa per cella (compatta)
    print("\n### Tabella completa della mini-griglia (frozen per ciclo, kWh/kg; ideale / vdW(V) / vdW(P)); * = Mach vdW>1, + = n*b vdW>0.5\n")
    print("| f kHz | PA atm | R0 um | W v/i | frozen ideale | frozen vdW(V) | frozen vdW(P) | rebound ideale | rebound vdW(V) | n*b vdW | Mach vdW |\n|---|---|---|---|---|---|---|---|---|---|---|")
    for r in g:
        fl = ("*" if r["flag_mach_vdw"] else "") + ("+" if r["flag_dense_vdw"] else "")
        print(f"| {r['f_kHz']:g} | {r['PA_atm']:g} | {r['R0_um']:g} | {r['W_ratio_vdw_ideal']:.3f} | {fmt(r['floor_cyc_fz_ideal'])} | {fmt(r['floor_cyc_fz_vdw_V'])} | {fmt(r['floor_cyc_fz_vdw_P'])} | {fmt(r['floor_cyc_rb_ideal'])} | {fmt(r['floor_cyc_rb_vdw_V'])} | {r['nb_vdw']:.2f}{fl} | {r['Mach_vdw']:.2f} |")

    print("\n### Punti extra CO2 y=0.2 (fuori dalla mini-griglia)\n")
    print("| f kHz | PA atm | R0 um | W v/i | frozen ideale | frozen vdW(V) | frozen vdW(P) | rebound ideale | rebound vdW(V) | n*b vdW | Mach vdW |\n|---|---|---|---|---|---|---|---|---|---|---|")
    for r in gx:
        if r["src"] != "extra":
            continue
        fl = ("*" if r["flag_mach_vdw"] else "") + ("+" if r["flag_dense_vdw"] else "")
        print(f"| {r['f_kHz']:g} | {r['PA_atm']:g} | {r['R0_um']:g} | {r['W_ratio_vdw_ideal']:.3f} | {fmt(r['floor_cyc_fz_ideal'])} | {fmt(r['floor_cyc_fz_vdw_V'])} | {fmt(r['floor_cyc_fz_vdw_P'])} | {fmt(r['floor_cyc_rb_ideal'])} | {fmt(r['floor_cyc_rb_vdw_V'])} | {r['nb_vdw']:.2f}{fl} | {r['Mach_vdw']:.2f} |")

    # ---------------------------------------------------------------- F. riferimento e scenario
    print("\n### Scenario di riferimento (26.5 kHz, 1.2 atm, R0 4.5 um, Ar-CO2 y=0.2; 10 W/mL, 3500 mL-1)\n")
    eps = IAC / (NB * F_REF)
    try:
        cp = {(r["label"], r["eos"]): r for r in read_csv(OUT / "coupled.csv")}
    except FileNotFoundError:
        cp = {}
    rr = [r for k, v in P.items() for r in [v] if v["ideal"].get("label", "").startswith("a:")]
    scen = []
    if rr:
        v = rr[0]
        for var, row, d in (("ideal", v["ideal"], "P"), ("vdW (V)", v["vdw"], "V"), ("vdW (P)", v["vdw"], "P")):
            W = row["W_J"]
            c = cp.get(("reference 26.5 kHz y0.2", "ideal" if var == "ideal" else "vdw"))
            rec = dict(eos=var, W_J=W, nb_max_mL=IAC / (W * F_REF), eta=NB * W * F_REF / IAC, eps_J=eps, Mach=row["max_Mach"], nb_packing=row["packing_max"], Tmax_K=row["Tmax_K"], Rmin_um=row["Rmin_um"], W_ratio_cycles=row["W_ratio"])
            for mode in ("fz", "rb"):
                n = nval(row, mode, d)
                rec[f"CO_{mode}"], rec[f"E_AC_{mode}"] = n, eps / (n * M_CO2 * KWH)
                rec[f"floor_naive_{mode}"] = W / (n * M_CO2 * KWH)
                rec[f"floor_cyc_{mode}"] = floor_cyc(row, mode, d)
            if c and isinstance(c.get("CO_c1"), float):
                rec["CO_coupled_c1"], rec["E_AC_coupled_c1"] = c["CO_c1"], eps / (c["CO_c1"] * M_CO2 * KWH)
                rec["CO_coupled_c5"] = c["CO_c5"]
                rec["floor_coupled_c1"] = W / (c["CO_c1"] * M_CO2 * KWH)
            scen.append(rec)
        write_csv(OUT / "scenario_reference.csv", scen)
        print("| EOS (stato) | W (J) | n_b,max (mL-1) | eta (3500) | CO fz | CO rb | CO coupled c1 | E_AC fz | E_AC rb | E_AC coupled c1 | pavimento naive fz | naive rb | per ciclo fz | per ciclo rb | pav. coupled c1 | Mach | n*b | Tmax |\n|" + "---|" * 18)
        for s in scen:
            print(f"| {s['eos']} | {s['W_J']:.4g} | {s['nb_max_mL']:.3g} | {s['eta']:.3f} | {s['CO_fz']:.4g} | {s['CO_rb']:.4g} | {fmt(s.get('CO_coupled_c1'), 4)} | {s['E_AC_fz']:.4g} | {s['E_AC_rb']:.4g} | {fmt(s.get('E_AC_coupled_c1'), 4)} | "
                  f"{s['floor_naive_fz']:.4g} | {s['floor_naive_rb']:.4g} | {fmt(s['floor_cyc_fz'], 4)} | {fmt(s['floor_cyc_rb'], 4)} | {fmt(s.get('floor_coupled_c1'), 4)} | {s['Mach']:.2f} | {s['nb_packing']:.2f} | {s['Tmax_K']:.0f} |")
        i0 = scen[0]
        print("\nRapporti vdW/ideale al riferimento:\n")
        for s in scen[1:]:
            print(f"- {s['eos']}: W {s['W_J'] / i0['W_J']:.4f}; E_AC fz {s['E_AC_fz'] / i0['E_AC_fz']:.3f}; E_AC rb {s['E_AC_rb'] / i0['E_AC_rb']:.3f}; E_AC coupled c1 {fmt(s.get('E_AC_coupled_c1', np.nan) / i0.get('E_AC_coupled_c1', np.nan), 3)}; "
                  f"pavimento naive fz {s['floor_naive_fz'] / i0['floor_naive_fz']:.3f}, rb {s['floor_naive_rb'] / i0['floor_naive_rb']:.3f}; coupled c1 {fmt(s.get('floor_coupled_c1', np.nan) / i0.get('floor_coupled_c1', np.nan), 3)}")

    print("\n### Tetto di potenza (Iac = 10 W/mL, n_b = 3500 mL-1): n_b,max = Iac/(W f), eta = 3500 W f / Iac\n")
    print("| punto | f kHz | W ideale (J) | W vdW (J) | n_b,max ideale | n_b,max vdW | eta ideale | eta vdW | tetto |\n|---|---|---|---|---|---|---|---|---|")
    capr = []
    for r in keyc:
        f = r["f_kHz"] * 1e3
        ei, ev = NB * r["W_ideal"] * f / IAC, NB * r["W_vdw"] * f / IAC
        capr.append(dict(label=r["label"], gas=r["gas"], f_kHz=r["f_kHz"], PA_atm=r["PA_atm"], R0_um=r["R0_um"], W_ideal=r["W_ideal"], W_vdw=r["W_vdw"], nbmax_ideal=IAC / (r["W_ideal"] * f), nbmax_vdw=IAC / (r["W_vdw"] * f), eta_ideal=ei, eta_vdw=ev))
        print(f"| {r['label']} ({r['PA_atm']:.4g} atm, R0 {r['R0_um']:g}) | {r['f_kHz']:g} | {r['W_ideal']:.3g} | {r['W_vdw']:.3g} | {IAC / (r['W_ideal'] * f):.3g} | {IAC / (r['W_vdw'] * f):.3g} | {ei:.3g} | {ev:.3g} | {'violato' if ev > 1 else 'rispettato'} (ideale: {'violato' if ei > 1 else 'rispettato'}) |")
    write_csv(OUT / "power_cap_key_points.csv", capr)

    # ---------------------------------------------------------------- G. Henglein, Tab. 7 / S13 (frequenza abbinata)
    print("\n### Henglein (300 kHz, 3.18 atm, R0 5 um, 293.15 K): W, rese per bolla, E a frequenza abbinata (eps_M = %.3g J)\n" % eps_merouani(300))
    e300 = eps_merouani(300)
    heng = []
    for lab_tag, gas in (("d: Henglein CO y0.2", "ArCO2_y0.2"), ("c: H2 Henglein", "ArH2O_y0")):
        for k, v in P.items():
            if v["ideal"].get("label") == lab_tag:
                for var, row, d in (("ideal", v["ideal"], "P"), ("vdW (V)", v["vdw"], "V"), ("vdW (P)", v["vdw"], "P")):
                    pr = prod(row)
                    M = M_H2 if pr == "H2" else M_CO2
                    rec = dict(case=lab_tag, product=pr, eos=var, W_J=row["W_J"], Mach=row["max_Mach"], nb=row["packing_max"], Tmax_K=row["Tmax_K"], eps_J=e300)
                    for mode in ("fz", "rb"):
                        n = nval(row, mode, d)
                        rec[f"n_{mode}"], rec[f"E_matched_{mode}"] = n, e300 / (n * M * KWH)
                        rec[f"floor_naive_{mode}"] = row["W_J"] / (n * M * KWH)
                        rec[f"floor_cyc_{mode}"] = floor_cyc(row, mode, d)
                    c = cp.get(("Henglein y0.2" if pr == "CO" else "Henglein y0", "ideal" if var == "ideal" else "vdw"))
                    if c and isinstance(c.get(f"{pr}_c5"), float):
                        rec["n_coupled_c5"], rec["E_matched_coupled_c5"] = c[f"{pr}_c5"], e300 / (c[f"{pr}_c5"] * M * KWH)
                    rec["eta_matched"] = row["W_J"] / e300
                    heng.append(rec)
    write_csv(OUT / "henglein_tab7.csv", heng)
    print("| caso | EOS | W (J) | W/eps_M | n fz | n rb | n coupled(5 cicli) | E fz | E rb | E coupled | pavimento naive fz | per ciclo fz | per ciclo rb | Mach | n*b |\n|" + "---|" * 15)
    for h in heng:
        print(f"| {h['case']} | {h['eos']} | {h['W_J']:.4g} | {h['eta_matched']:.2e} | {h['n_fz']:.4g} | {h['n_rb']:.4g} | {fmt(h.get('n_coupled_c5'), 4)} | {h['E_matched_fz']:.4g} | {h['E_matched_rb']:.4g} | {fmt(h.get('E_matched_coupled_c5'), 4)} | {h['floor_naive_fz']:.4g} | {fmt(h['floor_cyc_fz'], 4)} | {fmt(h['floor_cyc_rb'], 4)} | {h['Mach']:.2f} | {h['nb']:.2f} |")


if __name__ == "__main__":
    main()
