"""[v3] come v2, con (b): simboli vuoti dove il Mach mediano di parete (nuclei attivi) supera 1, e legende che dicono cosa sono barre, croci e trattini.
[v2] Fig. 10 finale. Dati e logica come wp19_criterio_Tc/script/fig10_Tc.py (data/fig10a_grid_Tc.csv, data/fig10b_Tc.csv). DATI INVARIATI.
Solo grafica/selezione: (a) mappa a una sola tinta (Blues, scala log) con x = Mach mediano > 1, trattino = meno di 3 nuclei attivi, riga 2 atm evidenziata (e' quella di (b)), legenda compatta;
(b) 2 atm, mediana con intervallo interquartile (barre), solo celle con >= 6 nuclei attivi (le altre non sono mostrate), N2 senza linea, Ar con linea sottile (12/12 frequenze); curve ideali non mostrate (sono nel supplementario).
Verifica a 1.5/2.5/3.2 atm: i casi N2 esistono solo a 2 atm, per cui 2 atm resta la pressione di (b) (vedi report)."""
from matplotlib.colors import LogNorm, ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib import colormaps
from fs import *  # noqa: F401,F403

DATA = REV / "wp19_criterio_Tc" / "data"
import copy, sys
sys.dont_write_bytecode = True
sys.path.insert(0, str(REV / "wp19_criterio_Tc" / "script"))
import analyze_Tc as AT  # noqa: E402
CASES = AT.flag_active(copy.deepcopy(AT.load_cases()), 3000.0, 3000.0, "Tc")
g = read_csv(DATA / "fig10a_grid_Tc.csv")
fs_ = sorted({num(r["f_kHz"]) for r in g}); pas = sorted({num(r["PA_atm"]) for r in g})
Z = np.full((len(pas), len(fs_)), np.nan); M = np.zeros_like(Z, dtype=bool)
for r in g:
    i, j = pas.index(num(r["PA_atm"])), fs_.index(num(r["f_kHz"]))
    Z[i, j] = num(r["vdW_V_E_coh_median"]) if r.get("vdW_V_E_coh_median", "") != "" else np.nan
    M[i, j] = num(r["vdW_V_Mach_median"]) > 1
PB = 2.0                                   # pressione del pannello (b)
NMIN = 6                                   # nuclei attivi minimi per mostrare una cella in (b)

fig = plt.figure(figsize=(W2, 3.2))
gs = fig.add_gridspec(1, 4, width_ratios=[1.0, 0.045, 0.30, 0.95], wspace=0.0, left=0.07, right=0.995, bottom=0.17, top=0.90)
a0, a1 = fig.add_subplot(gs[0]), fig.add_subplot(gs[3])
p0 = a0.get_position(); cax = fig.add_axes([p0.x1 + 0.012, p0.y0, 0.011, p0.height])
cmap = ListedColormap(colormaps["Blues"](np.linspace(0.16, 1.0, 256)))
norm = LogNorm(50, 3e5)
im = a0.imshow(np.ma.masked_invalid(Z), origin="lower", aspect="auto", cmap=cmap, norm=norm, interpolation="nearest")
for i in range(len(pas)):
    for j in range(len(fs_)):
        if np.isnan(Z[i, j]):
            a0.text(j, i, "–", ha="center", va="center", fontsize=7, color=C_GRAY)
        elif M[i, j]:
            a0.text(j, i, "×", ha="center", va="center", fontsize=8, color="white" if norm(Z[i, j]) > 0.55 else "black")
ib = pas.index(PB)
a0.add_patch(Rectangle((-0.5, ib - 0.5), len(fs_), 1, fill=False, ec="black", lw=0.9, zorder=5))
a0.set_xticks(range(len(fs_))); a0.set_xticklabels([f"{x:g}" for x in fs_], fontsize=7)
a0.set_yticks(range(len(pas))); a0.set_yticklabels([f"{p:g}" for p in pas])
a0.set_xlabel("Frequency (kHz)"); a0.set_ylabel("Pressure amplitude, P$_A$ (atm)")
a0.tick_params(top=False, right=False, length=2)
cb = fig.colorbar(im, cax=cax); cb.set_label("E$_{AC}$ (kWh/kg of CO$_2$)", labelpad=3); cb.ax.minorticks_off()
cb.ax.tick_params(length=2.5)
ha = [Line2D([], [], ls="none", marker="x", color="black", ms=4, mew=0.9, label="Mach > 1"),
      Line2D([], [], ls="none", marker="_", color=C_GRAY, ms=5, mew=0.9, label="< 3 active nuclei"),
      Rectangle((0, 0), 1, 1, fill=False, ec="black", lw=0.9, label="shown in (b)")]
a0.legend(handles=ha, loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=3, handlelength=1.2, columnspacing=1.0, borderaxespad=0.15)

rb = read_csv(DATA / "fig10b_Tc.csv")
FSL = [20.0, 26.5, 30.0, 40.0, 50.0, 60.0, 80.0, 100.0, 150.0, 200.0, 250.0, 300.0]
shown = {}
for lab, key, c, mk_ in (("Ar–CO$_2$ (y = 0.2)", "Ar", C_AR, "o"), ("N$_2$–CO$_2$ (y = 0.2)", "N2", C_N2, "s")):
    r_ = sorted([r for r in rb if r["gas"] == key], key=lambda r: num(r["f_kHz"]))
    r_ = [r for r in r_ if int(num(r["vdW_V_n"])) >= NMIN]
    x = np.array([num(r["f_kHz"]) for r in r_]); m = np.array([num(r["vdW_V_median"]) for r in r_])
    q1 = np.array([num(r["vdW_V_q25"]) for r in r_]); q3 = np.array([num(r["vdW_V_q75"]) for r in r_]); n = np.array([int(num(r["vdW_V_n"])) for r in r_])
    shown[key] = (x, m, q1, q3, n)
    if key == "Ar" and len(x) == len(FSL):                       # curva completa: linea sottile
        a1.plot(x, m, "-", color=c, lw=0.7, zorder=2)
    fast = []
    for f in x:
        act = [cc for cc in AT.sel(CASES, "vdW_V", key, PB, f, AT.R12) if cc["active"]]
        fast.append(float(np.median([cc["Mach"] for cc in act])) > 1)
    fast = np.array(fast)
    a1.errorbar(x, m, yerr=[m - q1, q3 - m], fmt="none", color=c, elinewidth=0.8, capsize=1.6, capthick=0.8, zorder=3)
    a1.plot(x[~fast], m[~fast], mk_, color=c, ms=3.6, mew=0.9, ls="none", zorder=4, label=lab)
    a1.plot(x[fast], m[fast], mk_, mfc="white", mec=c, ms=3.6, mew=0.9, ls="none", zorder=4)
    print("Mach mediano > 1:", key, list(x[fast]))
a1.set_xscale("log"); a1.set_yscale("log")
a1.set_xlim(16, 350); a1.set_xticks([20, 50, 100, 300]); a1.set_xticklabels(["20", "50", "100", "300"]); a1.xaxis.set_minor_formatter(mt.NullFormatter())
a1.set_ylim(40, 6e4); logticks(a1, "y", step=1)
a1.set_xlabel("Frequency (kHz)"); a1.set_ylabel("E$_{AC}$ (kWh/kg of CO$_2$)")
h1, l1 = a1.get_legend_handles_labels()
h1 += [Line2D([], [], ls="none", marker="o", mfc="white", color=C_GRAY, ms=3.6, mew=0.9), Line2D([], [], color=C_GRAY, marker="_", ls="-", lw=0, ms=0)]
h1[-1] = Line2D([], [], color=C_GRAY, lw=0, marker="|", ms=7, mew=0.9)
l1 += ["open: median Mach > 1", "bars: interquartile range over R$_0$"]
a1.legend(h1, l1, loc="upper right", title="P$_A$ = 2 atm, R$_0$ = 3–10 µm", title_fontsize=7, alignment="left")
panel(a0, "(a)", dx=-26, dy=2); panel(a1, "(b)", dx=0, dy=2)

# numeri per il testo
xa, ma, _, _, na = shown["Ar"]; xn, mn, _, _, nn = shown["N2"]
k = int(np.argmin(ma)); print(f"Ar: {len(xa)} frequenze; minimo mediano {ma[k]:.1f} kWh/kg a {xa[k]:g} kHz (n {na[k]})")
rat = [(f, mn[i] / ma[list(xa).index(f)]) for i, f in enumerate(xn)]
print(f"N2: {len(xn)} frequenze: {list(xn)}; n {list(nn)}; N2 mediane {[round(v) for v in mn]}")
print("N2/Ar:", [(f, round(r, 2)) for f, r in rat], "range", round(min(r for _, r in rat), 2), round(max(r for _, r in rat), 2))
save(fig, "fig10_final_v3.png")
