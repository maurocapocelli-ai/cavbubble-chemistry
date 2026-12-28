"""Fig. 9 v2 (layout rivisto, stessi dati di fig9_vdw.png): pannello (b) con asse x limitato all'intervallo realmente calcolato (20-60 kHz, centrato), asse y 40-3000,
etichetta y breve (P_A = 1.2 atm come testo nel pannello), banda min-max con cerchi vuoti per l'ideale, n di nuclei attivi segnato sotto i punti con n < 6.
Dati: data/b2_fig9a_ideal.csv, b2_fig9a_vdw.csv (via analyze_b2.load_a), data/b2_fig9b_table.csv. Uscita: figs/fig9_vdw_v2.png."""
from analyze_b2 import SER, fin, load_a
from fig_common import *  # noqa: F401,F403
from wp17_common import OUT, read_csv as rd

A = load_a()
tab = []
for r in rd(OUT / "b2_fig9b_table.csv"):
    if fin(r.get("vdW_V_median")):
        tab.append(r)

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
for m, ls, mk, lab in (("ideal", "--", "o", "ideal gas"), ("vdW_V", "-", "o", "van der Waals, real density"), ("vdW_P", ":", "s", "van der Waals, ideal density")):
    y = np.array([num(r[f"{m}_median"]) for r in tab])
    if m == "vdW_V":
        b.fill_between(x, [num(r["vdW_V_min"]) for r in tab], [num(r["vdW_V_max"]) for r in tab], color=C_AR, alpha=0.16, lw=0, label="range over R$_0$ (vdW, real density)")
    b.plot(x, y, ls, color=C_AR if m != "ideal" else C_GRAY, marker=mk, ms=3.2, lw=1.3, mfc="white" if m == "ideal" else None, label=lab, zorder=3)
for r in tab:
    n = int(num(r["vdW_V_n"]))
    if n < 6:
        b.annotate(f"n = {n}", (num(r["f_kHz"]), num(r["vdW_V_median"])), xytext=(0, -13), textcoords="offset points", ha="center", fontsize=6.5, color=C_GRAY)
b.set_xscale("log"); b.set_yscale("log")
b.set_xlim(17, 72); b.set_ylim(40, 1.5e4)
b.set_xticks([20, 30, 40, 50, 60]); b.set_xticklabels(["20", "30", "40", "50", "60"]); b.xaxis.set_minor_formatter(mt.NullFormatter())
b.set_yticks([100, 1000, 10000]); b.set_yticklabels(["10$^2$", "10$^3$", "10$^4$"]); b.yaxis.set_minor_formatter(mt.NullFormatter())
b.set_xlabel("Frequency (kHz)")
b.set_ylabel("E$_{AC}$ (kWh/kg of CO$_2$)")
b.text(0.97, 0.04, "P$_A$ = 1.2 atm, Ar–CO$_2$ (y = 0.2)", transform=b.transAxes, ha="right", va="bottom", fontsize=7)
b.legend(loc="upper center", handlelength=1.8, fontsize=6.8, bbox_to_anchor=(0.5, 1.0))
panel(b, "(b)", x=-0.20)
save(fig, "fig9_vdw_v2.png")
