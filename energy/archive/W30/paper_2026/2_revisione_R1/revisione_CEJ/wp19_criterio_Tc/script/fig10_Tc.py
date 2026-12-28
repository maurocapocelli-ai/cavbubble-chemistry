"""Fig. 10 (a,b) con gas van der Waals (stato chimico V), scala coerente (Iac = 10 W/mL (PA/1.2 atm)^2; nb limitata a nb,max = Iac/(W f); E = max(E_scaled, E_floor)).
Stile e struttura identici a figure_R1/script/fig10_R1.py. (a) mediana su R0 = 3-10 um (celle con >= 3 nuclei attivi a Tmax >= 3000 K; x = Mach mediano > 1; - = meno di 3 nuclei attivi);
(b) 2 atm, mediana e intervallo min-max su R0, Ar e N2 (vdW, linee piene) con la mediana ideale di WP3 (tratteggio sottile).
Dati: data/fig10a_vdw_grid.csv, data/fig10b_vdw.csv (da analyze_fig10.py). Uscite: figs/fig10_vdw.png, data/fig10a_vdw_plotted.csv, data/fig10b_vdw_plotted.csv."""
from matplotlib.colors import LogNorm

from fig_common import *  # noqa: F401,F403

g = read_csv(DATA / "fig10a_grid_Tc.csv")
fs = sorted({num(r["f_kHz"]) for r in g})
pas = sorted({num(r["PA_atm"]) for r in g})
Z = np.full((len(pas), len(fs)), np.nan)
M = np.zeros_like(Z, dtype=bool)
rows_a = []
for r in g:
    i, j = pas.index(num(r["PA_atm"])), fs.index(num(r["f_kHz"]))
    z = num(r["vdW_V_E_coh_median"]) if r.get("vdW_V_E_coh_median", "") != "" else np.nan
    Z[i, j] = z
    M[i, j] = num(r["vdW_V_Mach_median"]) > 1
    rows_a.append(dict(PA_atm=pas[i], f_kHz=fs[j], n_active_vdW=int(num(r["vdW_V_n_active"])), E_AC_coherent_median_vdW_kWh_kg=z, E_AC_coherent_median_ideal_kWh_kg=num(r.get("ideal_E_coh_median", "")),
                       Mach_median_vdW=num(r["vdW_V_Mach_median"]), cross_Mach_gt1=bool(M[i, j] and not np.isnan(z)), dash_fewer_than_3_nuclei=bool(np.isnan(z))))
write_csv(rows_a, "fig10a_Tc_plotted.csv")
zmin = np.nanmin(Z)
i, j = np.unravel_index(np.nanargmin(Z), Z.shape)
print(f"minimo della mappa vdW: {zmin:.2f} kWh/kg a {fs[j]:g} kHz, {pas[i]:g} atm")

fig = plt.figure(figsize=(W, 3.5))
gs = fig.add_gridspec(1, 2, width_ratios=[1, 0.05], left=0.075, right=0.465, wspace=0.12, bottom=0.2, top=0.93)
gs2 = fig.add_gridspec(1, 1, left=0.645, right=0.995, bottom=0.2, top=0.93)
a0, cax, a1 = fig.add_subplot(gs[0]), fig.add_subplot(gs[1]), fig.add_subplot(gs2[0])
im = a0.imshow(np.ma.masked_invalid(Z), origin="lower", aspect="auto", cmap="viridis_r", norm=LogNorm(50, 3e5), interpolation="nearest")
for i in range(len(pas)):
    for j in range(len(fs)):
        if np.isnan(Z[i, j]):
            a0.text(j, i, "–", ha="center", va="center", fontsize=6, color=C_GRAY)
        elif M[i, j]:
            a0.text(j, i, "×", ha="center", va="center", fontsize=8, color="white")
a0.set_xticks(range(len(fs)))
a0.set_xticklabels([f"{x:g}" for x in fs], rotation=90, fontsize=6.5)
a0.set_yticks(range(len(pas)))
a0.set_yticklabels([f"{p:g}" for p in pas])
a0.set_xlabel("Frequency (kHz)")
a0.set_ylabel("Pressure amplitude, P$_A$ (atm)")
a0.tick_params(top=False, right=False)
cb = fig.colorbar(im, cax=cax)
cb.set_label("E$_{AC}$ (kWh/kg of CO$_2$)", labelpad=4, fontsize=8)
cb.ax.minorticks_off()

rb = read_csv(DATA / "fig10b_Tc.csv")
rows_b = []
XT = []
for lab, key, c in (("Ar–CO$_2$ (y = 0.2)", "Ar", C_AR), ("N$_2$–CO$_2$ (y = 0.2)", "N2", C_N2)):
    r_ = sorted([r for r in rb if r["gas"] == key], key=lambda r: num(r["f_kHz"]))
    x = np.array([num(r["f_kHz"]) for r in r_]); m = np.array([num(r["vdW_V_median"]) for r in r_])
    q1 = np.array([num(r["vdW_V_q25"]) for r in r_]); q3 = np.array([num(r["vdW_V_q75"]) for r in r_]); n = np.array([int(num(r["vdW_V_n"])) for r in r_])
    mi = np.array([num(r.get("ideal_median", "")) for r in r_])
    # banda interquartile solo tra punti consecutivi con n >= 3 (le frequenze mancanti interrompono la curva)
    FSL = [20.0, 26.5, 30.0, 40.0, 50.0, 60.0, 80.0, 100.0, 150.0, 200.0, 250.0, 300.0]
    idx = [FSL.index(v) for v in x]
    segs, cur = [], [0]
    for k in range(1, len(x)):
        if idx[k] == idx[k - 1] + 1:
            cur.append(k)
        else:
            segs.append(cur); cur = [k]
    segs.append(cur)
    for sg in segs:
        if len(sg) > 1:
            a1.fill_between(x[sg], q1[sg], q3[sg], color=c, alpha=0.16, lw=0)
            a1.plot(x[sg], m[sg], "-", color=c, lw=1.4)
            okk = np.isfinite(mi[sg])
            a1.plot(x[sg][okk], mi[sg][okk], "--", color=c, lw=0.8, alpha=0.85)
    a1.plot([], [], "-", color=c, lw=1.4, label=lab)
    for xx, mm, nn in zip(x, m, n):
        a1.plot([xx], [mm], "o", color=c, ms=3.4, mfc="white" if nn < 6 else c, mew=0.9, zorder=4)
    for r, nn in zip(r_, n):
        rows_b.append(dict(gas=key, f_kHz=r["f_kHz"], median_vdW_V=r["vdW_V_median"], q25=r["vdW_V_q25"], q75=r["vdW_V_q75"], n_active=nn, median_ideal=r.get("ideal_median", "")))
write_csv(rows_b, "fig10b_Tc_plotted.csv")
a1.set_xscale("log")
a1.set_yscale("log")
a1.set_xlim(16, 350)
a1.set_xticks([20, 50, 100, 300])
a1.set_xticklabels(["20", "50", "100", "300"])
a1.xaxis.set_minor_formatter(mt.NullFormatter())
a1.set_ylim(30, 1e5)
a1.set_xlabel("Frequency (kHz)")
a1.set_ylabel("E$_{AC}$ (kWh/kg of CO$_2$)")
a1.text(0.97, 0.52, "P$_A$ = 2 atm", transform=a1.transAxes, ha="right", va="bottom", fontsize=7.5)
logfmt(a1)
a1.plot([], [], "--", color=C_GRAY, lw=0.8, label="ideal gas")
a1.plot([], [], "o", color=C_GRAY, mfc="white", ms=3.4, lw=0, label="open: fewer than six nuclei")
a1.legend(loc="upper right", handlelength=1.4, fontsize=7.0, bbox_to_anchor=(1.0, 1.0))
panel(a0, "(a)", x=-0.22)
panel(a1, "(b)", x=-0.30)
save(fig, "fig10_Tc.png")
