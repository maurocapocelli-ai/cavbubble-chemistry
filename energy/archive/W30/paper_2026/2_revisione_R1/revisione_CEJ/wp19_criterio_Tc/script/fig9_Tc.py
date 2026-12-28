"""Fig. 9 con criterio Tc: (a) come fig9_v2 (resa per collasso contro R0, dati wp17); (b) E_AC (Iac fisso 10 W/mL, nb 3500, 1.2 atm, Ar-CO2 y = 0.2): mediana su 12 raggi 3-10 um dei nuclei con Tc >= 3000 K,
banda interquartile (vdW, densita' reale), ideale e vdW P; simboli vuoti dove i nuclei sono meno di sei. Dati: data/fig9b_Tc.csv (analyze_Tc.py). Uscita: figs/fig9_Tc.png."""
import csv
import sys
from pathlib import Path

HD = Path(__file__).resolve().parent
sys.path.insert(0, str(HD.parents[1] / "wp17_vdw_esteso" / "script"))
from analyze_b2 import SER, fin, load_a  # noqa: E402
from fig_common import *  # noqa: E402,F401,F403
from matplotlib.lines import Line2D  # noqa: E402

OUTF = HD.parent / "figs"
OUTF.mkdir(exist_ok=True)
A = load_a()
tab = [r for r in csv.DictReader(open(HD.parent / "data" / "fig9b_Tc.csv", encoding="utf-8"))]
fig, ax = plt.subplots(1, 2, figsize=(W, 3.4), gridspec_kw={"wspace": 0.30, "left": 0.09, "right": 0.985, "bottom": 0.16, "top": 0.93})
a = ax[0]
sty = {"H2_15kHz": C_AR, "H2_26.5kHz": C_CO2, "CO_y0.2_26.5kHz": C_BLK}
for ser, sp, f, lab in SER:
    c = sty[ser]
    Rs = sorted({R for (s, e, R) in A if s == ser})
    for e, ls, mk in (("ideal", "--", "o"), ("vdW_V", "-", "o"), ("vdW_P", ":", "")):
        pts = [(R, A[(ser, e, R)]["n_fz"]) for R in Rs if (ser, e, R) in A and A[(ser, e, R)]["active"] and fin(A[(ser, e, R)]["n_fz"]) and A[(ser, e, R)]["n_fz"] > 0]
        if pts:
            a.plot(*zip(*pts), ls, color=c, marker=mk or None, ms=2.5, lw=1.2, mfc="white" if e == "ideal" else c, label=(f"{lab}" if e == "vdW_V" else None))
a.set_xscale("log"); a.set_yscale("log")
a.set_xlim(1.7, 28); a.set_ylim(1e-18, 1e-13)
a.set_xticks([2, 3, 5, 10, 25]); a.set_xticklabels(["2", "3", "5", "10", "25"]); a.xaxis.set_minor_formatter(mt.NullFormatter())
a.set_xlabel("Initial radius, R$_0$ (μm)"); a.set_ylabel("Product per collapse (mol)")
logfmt(a)
a.legend(loc="lower right", handlelength=1.8, fontsize=7)
panel(a, "(a)", x=-0.20)

b = ax[1]
x = np.array([num(r["f_kHz"]) for r in tab])
b.fill_between(x, [num(r["vdW_V_q25"]) for r in tab], [num(r["vdW_V_q75"]) for r in tab], color=C_AR, alpha=0.16, lw=0)
for m, ls, mk, col in (("ideal", "--", "o", C_GRAY), ("vdW_P", ":", "s", C_AR), ("vdW_V", "-", "o", C_AR)):
    b.plot(x, [num(r[f"{m}_median"]) for r in tab], ls, color=col, marker=mk, ms=3.2, lw=1.3, mfc="white" if m == "ideal" else None, zorder=3)
for r in tab:
    n = int(num(r["vdW_V_n"]))
    if n < 6:
        b.plot([num(r["f_kHz"])], [num(r["vdW_V_median"])], "o", color=C_AR, mfc="white", ms=4.2, mew=1.0, zorder=5)
        b.annotate(f"n = {n}", (num(r["f_kHz"]), num(r["vdW_V_median"])), xytext=(0, -13), textcoords="offset points", ha="center", fontsize=6.5, color=C_GRAY)
b.set_xscale("log"); b.set_yscale("log")
b.set_xlim(17, 72); b.set_ylim(40, 5e3)
b.set_xticks([20, 30, 40, 50, 60]); b.set_xticklabels(["20", "30", "40", "50", "60"]); b.xaxis.set_minor_formatter(mt.NullFormatter())
b.set_yticks([100, 1000]); b.set_yticklabels(["10$^2$", "10$^3$"]); b.yaxis.set_minor_formatter(mt.NullFormatter())
b.set_xlabel("Frequency (kHz)"); b.set_ylabel("E$_{AC}$ (kWh/kg of CO$_2$)")
b.text(0.97, 0.04, "P$_A$ = 1.2 atm, Ar–CO$_2$ (y = 0.2)", transform=b.transAxes, ha="right", va="bottom", fontsize=7)
h = [Line2D([], [], color=C_GRAY, ls="--", marker="o", mfc="white", ms=3.2, label="ideal gas"),
     Line2D([], [], color=C_AR, ls="-", marker="o", ms=3.2, label="van der Waals, real density"),
     Line2D([], [], color=C_AR, ls=":", marker="s", ms=3.2, label="van der Waals, ideal density"),
     plt.Rectangle((0, 0), 1, 1, color=C_AR, alpha=0.16, lw=0, label="interquartile range (real density)"),
     Line2D([], [], color=C_AR, ls="", marker="o", mfc="white", ms=4.2, label="open: fewer than six nuclei")]
b.legend(handles=h, loc="upper center", handlelength=1.8, fontsize=6.8, bbox_to_anchor=(0.5, 1.0))
panel(b, "(b)", x=-0.20)
fig.savefig(OUTF / "fig9_Tc.png", bbox_inches="tight", pad_inches=0.04)
print("saved", OUTF / "fig9_Tc.png")
