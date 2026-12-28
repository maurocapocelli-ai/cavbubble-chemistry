"""Grafici di controllo del WP3 (non sono le figure del manoscritto): fig10a_coherent.png (mappa con Iac fisso e con Iac ~ PA^2 + tetto), fig10b_coherent.png,
floor_vs_frequency.png (minimo del pavimento per frequenza per CO2->CO e H2). Legge data/*.csv. Uso: python plot_figs.py"""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm

from wp3_common import HERE, OUT, read_csv

FIG = HERE / "figs"
FIG.mkdir(exist_ok=True)


def num(x):
    return x if isinstance(x, float) and np.isfinite(x) else np.nan


def fig10a():
    g = read_csv(OUT / "fig10a_coherent_grid.csv")
    fs = sorted({x["f_kHz"] for x in g})
    pas = sorted({x["PA_atm"] for x in g})
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    for a, key, ttl in zip(ax, ("E_fixed_median", "E_fixed_capped_median", "E_coh_median"),
                           ("fixed Iac = 10 W/mL (as submitted)", "fixed Iac = 10 W/mL, nb <= nb,max", "Iac = 10 (PA/1.2)^2 W/mL, nb <= nb,max (coherent)")):
        Z = np.full((len(pas), len(fs)), np.nan)
        for i, pa in enumerate(pas):
            for j, f in enumerate(fs):
                c = [x for x in g if x["PA_atm"] == pa and x["f_kHz"] == f][0]
                Z[i, j] = num(c[key])
                if np.isfinite(Z[i, j]):
                    mark = "x" if c["Mach_median"] > 1 else ""
                    cap = c["n_capped_fixed"] if key != "E_coh_median" else c["n_capped_scaled"]
                    a.text(j, i, f"{Z[i, j]:.3g}{mark}\n[{int(cap)}/{int(c['n_active'])}]", ha="center", va="center", fontsize=5.5, color="w")
        im = a.imshow(np.ma.masked_invalid(Z), origin="lower", aspect="auto", cmap="viridis_r", norm=LogNorm(20, 3e5))
        a.set_xticks(range(len(fs)))
        a.set_xticklabels([f"{x:g}" for x in fs], rotation=90, fontsize=7)
        a.set_yticks(range(len(pas)))
        a.set_yticklabels([f"{p:g}" for p in pas])
        a.set_xlabel("f (kHz)")
        a.set_ylabel("PA (atm)")
        a.set_title(ttl, fontsize=8)
        fig.colorbar(im, ax=a, label="median E_AC (kWh/kg CO2)")
    fig.text(0.5, 0.005, "cell: median E_AC over active nuclei R0 = 3-10 um [nuclei violating the cap / active nuclei]; x: median Mach > 1", ha="center", fontsize=7)
    fig.tight_layout()
    fig.savefig(FIG / "fig10a_coherent.png", dpi=150)
    plt.close(fig)


def fig10b():
    rows = read_csv(OUT / "fig10b_coherent.csv")
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for a, suf, ttl in zip(ax, ("fixed", "coh"), ("fixed Iac = 10 W/mL (as submitted)", "coherent (Iac ~ PA^2 and cap)")):
        for lab, c in (("Ar", "tab:blue"), ("N2", "tab:orange")):
            f = [r["f_kHz"] for r in rows if isinstance(r.get(f"{lab}_{suf}"), float)]
            m = [r[f"{lab}_{suf}"] for r in rows if isinstance(r.get(f"{lab}_{suf}"), float)]
            lo = [r[f"{lab}_{suf}_min"] for r in rows if isinstance(r.get(f"{lab}_{suf}"), float)]
            hi = [r[f"{lab}_{suf}_max"] for r in rows if isinstance(r.get(f"{lab}_{suf}"), float)]
            a.fill_between(f, lo, hi, color=c, alpha=0.2)
            a.plot(f, m, "-o", color=c, label=lab + ", y=0.2", ms=3)
        a.set_xscale("log")
        a.set_yscale("log")
        a.set_xlabel("f (kHz)")
        a.set_ylabel("E_AC (kWh/kg CO2), 2 atm")
        a.set_title(ttl, fontsize=9)
        a.legend()
    fig.tight_layout()
    fig.savefig(FIG / "fig10b_coherent.png", dpi=150)
    plt.close(fig)


def floor_plot():
    p = OUT / "floor_by_frequency.csv"
    if not p.exists():
        return
    r = read_csv(p)
    f = [x["f_kHz"] for x in r]
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for key, lab, st in (("co2_y0.2_frozen", "frozen, y=0.2", "o-"), ("co2_yfree_frozen", "frozen, y free", "s--"), ("co2_y0.2_rebound", "rebound, y=0.2", "^-")):
        ax[0].plot(f, [num(x[key]) for x in r], st, label=lab, ms=4)
    ax[0].axhspan(3.6, 5.3, color="gray", alpha=0.3, label="practical chain")
    ax[0].axhline(2.4, color="k", ls="--", lw=1, label="chain minimum")
    ax[0].set_title("CO2 -> CO: naive E_floor (strongest collapse), min over PA, R0 (kWh/kg CO2)", fontsize=9)
    for key, lab, st in (("h2_frozen", "frozen", "o-"), ("h2_rebound", "rebound", "^-")):
        ax[1].plot(f, [num(x[key]) for x in r], st, label=lab, ms=4)
    ax[1].axhspan(47, 83, color="gray", alpha=0.3, label="electrolysis 47-83")
    ax[1].axhline(39.4, color="k", ls="--", lw=1, label="39.4 (enthalpy)")
    ax[1].set_title("H2: naive E_floor (strongest collapse), min over PA, R0 (kWh/kg H2)", fontsize=9)
    for a in ax:
        a.set_xscale("log")
        a.set_yscale("log")
        a.set_xlabel("f (kHz)")
        a.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(FIG / "floor_vs_frequency.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    fig10a()
    fig10b()
    floor_plot()
