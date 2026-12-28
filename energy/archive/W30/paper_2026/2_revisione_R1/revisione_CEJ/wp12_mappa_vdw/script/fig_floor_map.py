"""Mappa del pavimento CO2->CO con vdW (Ar-CO2 y = 0.2). (a) minimo su R0 del pavimento per ciclo (frozen, stato V) per ogni (f, PA), con R0 del minimo; x = Mach > 1, + = n b > 0.5 al punto del minimo;
(b) minimo per frequenza: vdW V e P (per ciclo, frozen), ideale (per ciclo sui candidati WP3) e rebound (vdW V per ciclo sui candidati; ideale); (c) confronto punto per punto del pavimento naive frozen,
vdW (V) contro ideale, con retta 1:1 e bande +-30%. Dati: data/map_vdw_vs_ideal.csv. Uscite: figs/fig_floor_map_vdw.png, data/fig_floor_map_a.csv, data/fig_floor_map_b.csv, data/fig_floor_map_c.csv."""
from fig_common import *  # noqa: F401,F403

rows = read_csv(DATA / "map_vdw_vs_ideal.csv")
for r in rows:
    for k in list(r):
        if k not in ("src",):
            r[k] = num(r[k]) if r[k] not in ("True", "False", "") else r[k]
fs = sorted({r["f_kHz"] for r in rows})
pas = sorted({r["PA_atm"] for r in rows})


def best(rs, key):
    s = [r for r in rs if np.isfinite(r[key])]
    return min(s, key=lambda r: r[key]) if s else None


Z = np.full((len(pas), len(fs)), np.nan)
ann = {}
rows_a = []
for i, pa in enumerate(pas):
    for j, f in enumerate(fs):
        b = best([r for r in rows if r["PA_atm"] == pa and r["f_kHz"] == f], "E_cyc_fz_V")
        if b:
            Z[i, j] = b["E_cyc_fz_V"]
            ann[(i, j)] = (b["R0_um"], b["Mach_v"] > 1, b["phi_v"] > 0.5)
            rows_a.append(dict(PA_atm=pa, f_kHz=f, E_floor_cyc_frozen_vdW_V=b["E_cyc_fz_V"], R0_of_min_um=b["R0_um"], Mach_vdW=b["Mach_v"], phi_vdW=b["phi_v"], W_ratio=b["Wratio_v"]))
write_csv(rows_a, "fig_floor_map_a.csv")

fig = plt.figure(figsize=(W, 3.2))
gs = fig.add_gridspec(1, 3, width_ratios=[1.1, 1, 0.9], left=0.06, right=0.995, wspace=0.62, bottom=0.2, top=0.92)
a0, a1, a2 = [fig.add_subplot(gs[k]) for k in range(3)]
from matplotlib.colors import LogNorm  # noqa: E402
im = a0.imshow(np.ma.masked_invalid(Z), origin="lower", aspect="auto", cmap="viridis_r", norm=LogNorm(20, 3000), interpolation="nearest")
for (i, j), (R, m, p) in ann.items():
    a0.text(j, i, (f"{Z[i, j]:.3g}" if Z[i, j] < 1000 else ">1e3") + f"\n{R:g}{'×' if m else ''}{'+' if p else ''}", ha="center", va="center", fontsize=5, color="white" if Z[i, j] < 200 else "black")
a0.set_xticks(range(len(fs)))
a0.set_xticklabels([f"{x:g}" for x in fs], fontsize=7)
a0.set_yticks(range(len(pas)))
a0.set_yticklabels([f"{p:g}" for p in pas])
a0.set_xlabel("Frequency (kHz)")
a0.set_ylabel(r"P$_A$ (atm)")
a0.tick_params(top=False, right=False)
cb = fig.colorbar(im, ax=a0, pad=0.02, fraction=0.06)
cb.set_label("E$_{floor}$ (kWh kg$^{-1}$)", fontsize=7.5, labelpad=2)
cb.ax.minorticks_off()

series = [("vdW, state V", "E_cyc_fz_V", C_AR, "-", "o"), ("vdW, state P", "E_cyc_fz_P", C_AR, ":", "s"), ("ideal", "E_cyc_fz_i", C_GRAY, "--", "^"),
          ("rebound, vdW V", "E_cyc_rb_V", C_N2, "-", "o"), ("rebound, ideal", "E_cyc_rb_i", C_N2, "--", "^")]
rows_b = []
for lab, key, c, ls, mk in series:
    x, y = [], []
    for f in fs:
        b = best([r for r in rows if r["f_kHz"] == f], key)
        if b:
            x.append(f)
            y.append(b[key])
            rows_b.append(dict(series=lab, f_kHz=f, E_floor=b[key], PA_atm=b["PA_atm"], R0_um=b["R0_um"]))
    a1.plot(x, y, ls, color=c, marker=mk, ms=3.5, lw=1.2, mfc="white" if "ideal" in lab else c, label=lab)
write_csv(rows_b, "fig_floor_map_b.csv")
a1.axhspan(3.6, 5.3, color=C_CO2, alpha=0.25, lw=0)
a1.text(22, 6.1, "chain 3.6–5.3", fontsize=6.5, color=C_CO2)
a1.set_xscale("log")
a1.set_yscale("log")
a1.set_xticks([20, 50, 100, 300, 1000])
a1.set_xticklabels(["20", "50", "100", "300", "1000"])
a1.xaxis.set_minor_formatter(mt.NullFormatter())
a1.set_ylim(2, 3e3)
a1.set_xlabel("Frequency (kHz)")
a1.set_ylabel("min E$_{floor}$ (kWh kg$^{-1}$)", fontsize=8.5)
logfmt(a1)
a1.legend(loc="upper center", fontsize=6.3, handlelength=1.6, ncol=1, bbox_to_anchor=(0.5, 1.0))

rows_c = []
xs, ys = [], []
for r in rows:
    if np.isfinite(r["E_naive_fz_i"]) and np.isfinite(r["E_naive_fz_V"]):
        xs.append(r["E_naive_fz_i"])
        ys.append(r["E_naive_fz_V"])
        rows_c.append(dict(f_kHz=r["f_kHz"], PA_atm=r["PA_atm"], R0_um=r["R0_um"], E_naive_ideal=xs[-1], E_naive_vdW_V=ys[-1]))
write_csv(rows_c, "fig_floor_map_c.csv")
a2.loglog(xs, ys, ".", color=C_AR, ms=3, alpha=0.6)
lim = np.array([10, 1e5])
a2.plot(lim, lim, "-", color=C_BLK, lw=0.7)
a2.plot(lim, 1.3 * lim, ":", color=C_GRAY, lw=0.7)
a2.plot(lim, lim / 1.3, ":", color=C_GRAY, lw=0.7)
a2.set_xlim(10, 1e4)
a2.set_ylim(10, 1e4)
a2.set_xlabel("E$_{floor}$, ideal gas (naive)")
a2.set_ylabel("E$_{floor}$, van der Waals (naive)")
logfmt(a2, "x")
logfmt(a2)
panel(a0, "(a)", x=-0.2)
panel(a1, "(b)", x=-0.22)
panel(a2, "(c)", x=-0.22)
save(fig, "fig_floor_map_vdw.png")
