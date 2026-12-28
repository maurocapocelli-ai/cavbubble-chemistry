"""WP17 blocco 2: Fig. 9 con vdW. (a) resa per collasso contro R0 (H2 15 e 26.5 kHz, CO y = 0.2 a 26.5 kHz, 1.2 atm; naive, collasso piu' forte dei primi 5 cicli), ideale / vdW V / vdW P, frozen e rebound;
(b) E_AC (Iac = 10 W/mL, nb = 3500 mL^-1, frozen) contro frequenza a 1.2 atm, mediana (e min-max) su R0 = 3-10 um dei nuclei attivi (Tmax >= 3000 K), ideale / vdW V / vdW P (dati WP12).
Uscite: data/b2_fig9a_table.csv, b2_fig9a_summary.csv, b2_fig9b_table.csv, b2_analysis_out.md (stdout), figs/fig9_vdw.png."""
import csv

import numpy as np

from analyze_fig10 import cases
from fig_common import *  # noqa: F401,F403
from wp17_common import KWH, M_CO2, M_H2, OUT, REV, read_csv as rd, write_csv as wr

IAC, NB = 10.0, 3500.0
SER = [("H2_15kHz", "H2", 15.0, "H$_2$, 15 kHz"), ("H2_26.5kHz", "H2", 26.5, "H$_2$, 26.5 kHz"), ("CO_y0.2_26.5kHz", "CO", 26.5, "CO, y = 0.2, 26.5 kHz")]


def fin(x):
    return isinstance(x, float) and np.isfinite(x)


def load_a():
    out = {}
    for eos in ("ideal", "vdw"):
        p = OUT / f"b2_fig9a_{eos}.csv"
        if not p.exists():
            continue
        for r in rd(p):
            if str(r.get("err", "")).startswith("ERR") or not fin(r.get("W_J")):
                continue
            ser = r["label"]
            sp = "CO" if ser.startswith("CO") else "H2"
            M = M_CO2 if sp == "CO" else M_H2
            R = r["R0_um"]
            Tc = r.get("Tc_naive_K")
            for st in (("P",) if eos == "ideal" else ("V", "P")):
                key = ("ideal" if eos == "ideal" else f"vdW_{st}")
                d = out.setdefault((ser, key, R), {})
                for m in ("fz", "rb"):
                    n = r.get(f"{sp}_{m}_{st}")
                    d[f"n_{m}"] = n if fin(n) else float("nan")
                    d[f"E_{m}"] = r["W_J"] / (n * M * KWH) if fin(n) and n > 0 and fin(Tc) and Tc > 1000 else float("nan")
                d.update(W=r["W_J"], Tc=Tc, Tmax=r["Tmax_K"], Mach=r["max_Mach"], phi=r["packing_max"], Wr=r["W_ratio"], active=int(fin(Tc) and Tc > 1000))
    return out


def main():
    A = load_a()
    # verifica dell'ideale contro i dati originali (new_rad_chem.csv, frozen)
    old = {r["case"]: r for r in csv.DictReader(open(REV.parent.parent / "3_dati_e_script_analisi" / "data" / "new_rad_chem.csv", encoding="utf-8")) if r["mode"] == "frozen"}
    print("# WP17 blocco 2 - Fig. 9 con vdW\n")
    print("## Verifica: ideale (stesso codice) contro new_rad_chem.csv (frozen), massimo scarto relativo sulla resa dove > 1e-60 mol\n")
    for ser, sp, f, lab in SER:
        reg = "Ar_y0p2" if sp == "CO" else "Ar_y0"
        dev = []
        for (s, e, R), d in A.items():
            if s != ser or e != "ideal":
                continue
            key = f"{reg}_f{f:g}_R{R:g}_PA1p2".replace(".", "p")
            if key in old and float(old[key]["mol_" + sp]) > 1e-60 and fin(d["n_fz"]):
                dev.append(abs(d["n_fz"] / float(old[key]["mol_" + sp]) - 1))
        print(f"- {ser}: n = {len(dev)}, max |dev| = {max(dev):.2e}" if dev else f"- {ser}: nessun confronto")
    rows = []
    for (ser, e, R), d in sorted(A.items(), key=lambda t: (t[0][0], t[0][1], t[0][2])):
        rows.append(dict(series=ser, eos=e, R0_um=R, **d))
    wr(OUT / "b2_fig9a_table.csv", rows)

    print("\n## (a) Resa per collasso (mol), frozen, ideale / vdW V / vdW P (attivo = T al collasso > 1000 K)\n")
    summ = []
    for ser, sp, f, lab in SER:
        print(f"\n### {lab}\n")
        print("| R0 (um) | ideale | vdW V | vdW P | V/ideale | P/ideale | Tc ideale / V (K) | Mach V | phi V |\n|---|---|---|---|---|---|---|---|---|")
        Rs = sorted({R for (s, e, R) in A if s == ser})
        for R in Rs:
            i, v, p = A.get((ser, "ideal", R)), A.get((ser, "vdW_V", R)), A.get((ser, "vdW_P", R))
            if not (i and v and p):
                continue
            act = i["active"] or v["active"]
            if not act:
                continue
            g = lambda x: f"{x:.3g}" if fin(x) and x > 0 else "-"  # noqa: E731
            r1 = v["n_fz"] / i["n_fz"] if fin(v["n_fz"]) and fin(i["n_fz"]) and i["n_fz"] > 0 else float("nan")
            r2 = p["n_fz"] / i["n_fz"] if fin(p["n_fz"]) and fin(i["n_fz"]) and i["n_fz"] > 0 else float("nan")
            print(f"| {R:g} | {g(i['n_fz'])} | {g(v['n_fz'])} | {g(p['n_fz'])} | {g(r1)} | {g(r2)} | {i['Tc']:.0f} / {v['Tc']:.0f} | {v['Mach']:.2f} | {v['phi']:.2f} |")
        # posizione del massimo e valori
        for m, mname in (("fz", "frozen"), ("rb", "rebound")):
            rec = dict(series=ser, treatment=mname)
            for e in ("ideal", "vdW_V", "vdW_P"):
                pts = [(R, A[(ser, e, R)][f"n_{m}"]) for R in Rs if (ser, e, R) in A and A[(ser, e, R)]["active"] and fin(A[(ser, e, R)][f"n_{m}"]) and A[(ser, e, R)][f"n_{m}"] > 0]
                if not pts:
                    continue
                Rm, nm = max(pts, key=lambda t: t[1])
                ract = min(R for R, n in pts)
                ref = A.get((ser, e, 4.5), {}).get(f"n_{m}", float("nan"))
                rec[f"{e}_Rmax_um"], rec[f"{e}_nmax_mol"], rec[f"{e}_R_first_active_um"], rec[f"{e}_n_at_4p5um"] = Rm, nm, ract, ref
                ef = [(R, A[(ser, e, R)][f"E_{m}"]) for R in Rs if (ser, e, R) in A and A[(ser, e, R)]["active"] and fin(A[(ser, e, R)][f"E_{m}"])]
                if ef:
                    rec[f"{e}_Rfloor_um"], rec[f"{e}_Efloor_kWh_kg"] = min(ef, key=lambda t: t[1])
                    rec[f"{e}_Efloor_at4p5"] = A[(ser, e, 4.5)][f"E_{m}"] if (ser, e, 4.5) in A else float("nan")
                    ep = [(R, v_) for R, v_ in ef if A[(ser, e, R)]["Wr"] <= 1.5]
                    if ep:
                        rec[f"{e}_Rfloor_per_um"], rec[f"{e}_Efloor_per_kWh_kg"] = min(ep, key=lambda t: t[1])
                if sp == "CO":
                    rec[f"{e}_Emin_kWh_kg"] = IAC / (NB * f * 1e3 * nm * M_CO2) / KWH
                    rec[f"{e}_E_at_4p5um_kWh_kg"] = IAC / (NB * f * 1e3 * ref * M_CO2) / KWH if fin(ref) and ref > 0 else float("nan")
            summ.append(rec)
    wr(OUT / "b2_fig9a_summary.csv", summ)
    print("\n### Sintesi: posizione del massimo di resa (R0 di massimo), valore massimo, primo R0 attivo, E_AC (Iac = 10 W/mL, nb = 3500) al minimo e a R0 = 4.5 um\n")
    print("| serie | trattamento | R0 max ideale / V / P (um) | n max ideale / V / P (mol) | primo R0 attivo i / V / P | E_AC min i / V / P | E_AC a 4.5 um i / V / P |\n|---|---|---|---|---|---|---|")
    for r in summ:
        g = lambda k: " / ".join((f"{r[f'{e}_{k}']:.3g}" if f"{e}_{k}" in r and fin(r[f"{e}_{k}"]) else "-") for e in ("ideal", "vdW_V", "vdW_P"))  # noqa: E731
        print(f"| {r['series']} | {r['treatment']} | {g('Rmax_um')} | {g('nmax_mol')} | {g('R_first_active_um')} | {g('Emin_kWh_kg')} | {g('E_at_4p5um_kWh_kg')} |")

    print("\n### Pavimento W/(n M) (kWh/kg, W medio cicli 5-7, resa naive) contro R0: valore minimo, R0 del minimo e valore a 4.5 um (ideale / vdW V / vdW P)\n")
    print("| serie | trattamento | R0 del minimo (um) | E_floor minimo | E_floor a 4.5 um |\n|---|---|---|---|---|")
    for r in summ:
        g = lambda k: " / ".join((f"{r[f'{e}_{k}']:.3g}" if f"{e}_{k}" in r and fin(r[f"{e}_{k}"]) else "-") for e in ("ideal", "vdW_V", "vdW_P"))  # noqa: E731
        print(f"| {r['series']} | {r['treatment']} | {g('Rfloor_um')} | {g('Efloor_kWh_kg')} | {g('Efloor_at4p5')} |")
    print("\nSolo risposte periodiche (W max/min <= 1.5):\n\n| serie | trattamento | R0 del minimo (um) | E_floor minimo |\n|---|---|---|---|")
    for r in summ:
        g = lambda k: " / ".join((f"{r[f'{e}_{k}']:.3g}" if f"{e}_{k}" in r and fin(r[f"{e}_{k}"]) else "-") for e in ("ideal", "vdW_V", "vdW_P"))  # noqa: E731
        print(f"| {r['series']} | {r['treatment']} | {g('Rfloor_per_um')} | {g('Efloor_per_kWh_kg')} |")
    print("\n### Flag vdW V sui punti attivi (Mach > 1; phi > 0.5)\n")
    for ser, sp, f, lab in SER:
        pts = [(R, A[(ser, "vdW_V", R)]) for (s_, e, R) in A if s_ == ser and e == "vdW_V" and A[(s_, e, R)]["active"]]
        print(f"- {lab}: attivi {len(pts)}; Mach>1 a R0 = {[R for R, d in sorted(pts) if d['Mach'] > 1]}; phi>0.5 a R0 = {[R for R, d in sorted(pts) if d['phi'] > 0.5]}; phi max {max(d['phi'] for R, d in pts):.2f}")
    # pannello (b): E_AC contro frequenza a 1.2 atm (dati WP12 + ideale storico)
    cs = [c for c in cases() if c["gas"] == "Ar" and abs(c["PA_atm"] - 1.2) < 1e-9]
    print("\n## (b) E_AC (Iac = 10 W/mL, nb = 3500) a 1.2 atm, mediana su nuclei attivi R0 = 3-10 um (Tmax >= 3000 K; >= 3 nuclei), kWh/kg di CO2\n")
    print("| f (kHz) | ideale mediana (min-max; n attivi) | vdW V | vdW P | V/ideale | P/ideale |\n|---|---|---|---|---|---|")
    tab = []
    for f in sorted({c["f_kHz"] for c in cs}):
        rec = dict(f_kHz=f)
        cells = []
        for m in ("ideal", "vdW_V", "vdW_P"):
            a = [c["E_fixed"] for c in cs if c["model"] == m and c["f_kHz"] == f and c["active"]]
            if len(a) >= 3:
                rec[f"{m}_median"], rec[f"{m}_min"], rec[f"{m}_max"], rec[f"{m}_n"] = float(np.median(a)), min(a), max(a), len(a)
                cells.append(f"{np.median(a):.3g} ({min(a):.3g}-{max(a):.3g}; {len(a)})")
            else:
                cells.append(f"- ({len(a)} attivi)")
        rv = rec.get("vdW_V_median", float("nan")) / rec["ideal_median"] if "ideal_median" in rec else float("nan")
        rp = rec.get("vdW_P_median", float("nan")) / rec["ideal_median"] if "ideal_median" in rec else float("nan")
        print(f"| {f:g} | " + " | ".join(cells) + f" | {rv:.2f} | {rp:.2f} |")
        tab.append(rec)
    wr(OUT / "b2_fig9b_table.csv", tab)
    for m in ("ideal", "vdW_V", "vdW_P"):
        pts = [(r["f_kHz"], r[f"{m}_median"]) for r in tab if f"{m}_median" in r]
        if pts:
            fm, em = min(pts, key=lambda t: t[1])
            print(f"\nMinimo della mediana ({m}): {em:.4g} kWh/kg a {fm:g} kHz")
        mins = [(c["E_fixed"], c["f_kHz"], c["R0_um"]) for c in cs if c["model"] == m and c["active"]]
        if mins:
            e0 = min(mins)
            print(f"Miglior singolo nucleo ({m}): {e0[0]:.4g} kWh/kg a {e0[1]:g} kHz, R0 {e0[2]:g} um")

    # figura
    fig, ax = plt.subplots(1, 2, figsize=(W, 3.4), gridspec_kw={"wspace": 0.36})
    a = ax[0]
    sty = {"H2_15kHz": C_AR, "H2_26.5kHz": C_CO2, "CO_y0.2_26.5kHz": C_BLK}
    for ser, sp, f, lab in SER:
        c = sty[ser]
        Rs = sorted({R for (s, e, R) in A if s == ser})
        for e, ls, mk in (("ideal", "--", "o"), ("vdW_V", "-", "o"), ("vdW_P", ":", "")):
            pts = [(R, A[(ser, e, R)]["n_fz"]) for R in Rs if (ser, e, R) in A and A[(ser, e, R)]["active"] and fin(A[(ser, e, R)]["n_fz"]) and A[(ser, e, R)]["n_fz"] > 0]
            if pts:
                a.plot(*zip(*pts), ls, color=c, marker=mk or None, ms=2.5, lw=1.2, mfc="white" if e == "ideal" else c, label=(f"{lab}" if e == "vdW_V" else None))
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xlim(1.5, 28)
    a.set_ylim(1e-18, 1e-13)
    a.set_xticks([2, 3, 5, 10, 25])
    a.set_xticklabels(["2", "3", "5", "10", "25"])
    a.xaxis.set_minor_formatter(mt.NullFormatter())
    a.set_xlabel("Initial radius, R$_0$ (μm)")
    a.set_ylabel("Product per collapse (mol)")
    logfmt(a)
    a.legend(loc="lower right", handlelength=1.8, fontsize=7)
    panel(a, "(a)")
    a = ax[1]
    for m, ls, mk, lab in (("ideal", "--", "o", "ideal gas"), ("vdW_V", "-", "o", "van der Waals, real density"), ("vdW_P", ":", "s", "van der Waals, ideal density")):
        x = [r["f_kHz"] for r in tab if f"{m}_median" in r]
        y = [r[f"{m}_median"] for r in tab if f"{m}_median" in r]
        if m == "vdW_V":
            lo = [r[f"{m}_min"] for r in tab if f"{m}_median" in r]
            hi = [r[f"{m}_max"] for r in tab if f"{m}_median" in r]
            a.fill_between(x, lo, hi, color=C_AR, alpha=0.18, lw=0)
        a.plot(x, y, ls, color=C_AR if m != "ideal" else C_GRAY, marker=mk, ms=3, lw=1.3, mfc="white" if m == "ideal" else None, label=lab)
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xticks([20, 50, 100, 300])
    a.set_xticklabels(["20", "50", "100", "300"])
    a.xaxis.set_minor_formatter(mt.NullFormatter())
    a.set_xlim(17, 125)
    a.set_ylim(10, 1e4)
    a.set_xlabel("Frequency (kHz)")
    a.set_ylabel("E$_{AC}$ (kWh kg$^{-1}$ of CO$_2$), P$_A$ = 1.2 atm")
    logfmt(a)
    a.legend(loc="upper right", handlelength=1.8, fontsize=7)
    panel(a, "(b)")
    save(fig, "fig9_vdw.png")


if __name__ == "__main__":
    main()
