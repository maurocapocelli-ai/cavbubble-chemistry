"""Markdown tables for report.md from data/coupled_floor_table.csv-equivalent rows (analyze.build). Writes data/report_tables.md."""
import analyze as A


def fl(x):
    return float("nan") if x is None else float(x)


def g(x, p=3):
    x = fl(x)
    return "-" if x != x else f"{x:.{p}g}"


rows = A.build(A.load("results_main.jsonl"))
out = []
hdr = ("| condition | eos | Mach | phi | W max/min | Tc (K) | Tmax cpl (K) | frozen naive | frozen cyc | rebound naive | cpl full | cpl fresh | cpl fresh cyc | fresh/frozen | full/frozen | fresh/rebound |\n"
       "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")


def line(t, name):
    return (f"| {name} | {t['eos']} | {g(t.get('Mach_max'), 2)} | {g(t.get('phi_max'), 2)} | {g(t.get('W_ratio'), 3)} | {g(t.get('Tc_K'), 4)} | {g(t.get('Tmax_cpl_K'), 4)}"
            f"{'*' if t.get('cap_active') else ''} | {g(t.get('E_naive_frozen'))} | {g(t.get('E_cyc_frozen'))} | {g(t.get('E_naive_rebound'))} | {g(t.get('E_cpl_full'))} | "
            f"{g(t.get('E_cpl_fresh'))} | {g(t.get('E_cpl_fresh_cyc'))} | {g(t.get('ratio_fresh_over_frozen'), 3)} | {g(t.get('ratio_full_over_frozen'), 3)} | {g(t.get('ratio_fresh_over_rebound'), 3)} |")


def cond(t):
    y = f", y={t['y_CO2']:.2f}" if t["product"] == "CO" else ""
    return f"{t['f_kHz']:g} kHz, {t['PA_atm']:.3g} atm, R0 {t['R0_um']:g}{y}"


for grp, title in (("a_top12", "Twelve best conditions of the vdW map (Ar-CO2, y = 0.2)"), ("a_yvar", "y variants at the best positions"), ("b_henglein", "Henglein (300 kHz, R0 5 um, 3.18 atm, 293.15 K)"),
                   ("c_h2", "H2 minimum conditions (Ar-H2O)"), ("d_reference", "Three reference bubbles (26.5 kHz, 1.2 atm, R0 4.5 um)")):
    for eos in ("vdw", "ideal"):
        sel = [t for t in rows if t["group"] == grp and t["eos"] == eos]
        if not sel:
            continue
        out.append(f"\n**{title}, {eos}**\n")
        out.append(hdr)
        for t in sel:
            name = cond(t) if grp not in ("d_reference", "b_henglein") else t["label"]
            if grp == "c_h2" and t["label"] != "H2":
                name += f" ({t['label'].replace('H2 ', '')})"
            out.append(line(t, name))
open(A.DATA / "report_tables.md", "w", encoding="utf-8").write("\n".join(out))
print("\n".join(out))
