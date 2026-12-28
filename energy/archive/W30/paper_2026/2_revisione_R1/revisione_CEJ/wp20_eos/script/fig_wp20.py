"""WP20: figure di confronto delle EOS. fig_eos_comparison.png (Tmax, Pmax, Rmin delle tre bolle di riferimento + pavimento di costo minimo frozen/rebound),
fig_henglein_eos.png (CO e H2 frozen/rebound contro y, quattro EOS). 600 dpi, palette Okabe-Ito."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
DATA, FIGS = BASE / "data", BASE / "figs"
FIGS.mkdir(exist_ok=True)
fams = {f.name for f in font_manager.fontManager.ttflist}
plt.rcParams["font.family"] = "Arial" if "Arial" in fams else "DejaVu Sans"
plt.rcParams.update({"font.size": 9, "axes.linewidth": 0.8, "axes.spines.top": False, "axes.spines.right": False})
EOSL = ("ideal", "vdw", "cs", "pr")
EN = {"ideal": "ideal gas", "vdw": "van der Waals", "cs": "Carnahan-Starling", "pr": "Peng-Robinson"}
COL = {"ideal": "#999999", "vdw": "#0072B2", "cs": "#D55E00", "pr": "#009E73"}
MRK = {"ideal": "o", "vdw": "s", "cs": "^", "pr": "D"}


def load(g):
    return [json.loads(l) for l in open(DATA / f"{g}.jsonl", encoding="utf-8") if l.strip()]


def fl(x):
    try:
        return float(x)
    except Exception:  # noqa: BLE001
        return np.nan


def bars(ax, A, key, ylabel, scale=1.0, cases=None, logy=False):
    cases = cases or list(dict.fromkeys(r["label"] for r in A))
    w = 0.19
    for j, e in enumerate(EOSL):
        v = [fl(next(r for r in A if r["label"] == c and r["eos"] == e)[key]) * scale for c in cases]
        ax.bar(np.arange(len(cases)) + (j - 1.5) * w, v, w, color=COL[e], label=EN[e], edgecolor="white", linewidth=0.4)
    ax.set_xticks(range(len(cases)))
    ax.set_xticklabels(["Ar\ny = 0.2", "N$_2$\ny = 0.2", "CO$_2$-rich\ny = 0.9"][:len(cases)])
    ax.set_ylabel(ylabel)
    if logy:
        ax.set_yscale("log")


def E_cyc(r, mode, d):
    Ws = [fl(r.get(f"W{k}")) for k in (5, 6, 7)]
    ns = [fl(r.get(f"CO_{mode}_{d}_c{k}")) for k in (5, 6, 7)]
    Tc = [fl(r.get(f"Tc_{d}_c{k}")) for k in (5, 6, 7)]
    if not all(np.isfinite(Ws + ns)):
        return np.nan
    n = sum(max(x, 0.0) for x in ns)
    if n <= 0 or max([t for t in Tc if np.isfinite(t)] or [0.0]) <= 400:
        return np.nan
    return sum(Ws) / (n * 44.0095e-3 * 3.6e6)


def main():
    A, C = load("A"), load("C")
    fig, axs = plt.subplots(2, 2, figsize=(7.4, 6.2))
    bars(axs[0, 0], A, "Tmax_K", "T$_{max}$ (K)")
    axs[0, 0].set_title("(a) maximum temperature", loc="left", fontsize=9)
    axs[0, 0].legend(frameon=False, fontsize=7.5, loc="upper right")
    bars(axs[0, 1], A, "Pmax_GPa", "P$_{max}$ (GPa)")
    axs[0, 1].set_title("(b) maximum gas pressure", loc="left", fontsize=9)
    bars(axs[1, 0], A, "Rmin_um", "R$_{min}$ (µm)")
    axs[1, 0].set_title("(c) minimum radius", loc="left", fontsize=9)
    # pavimento minimo
    ax = axs[1, 1]
    conds = list(dict.fromkeys((r["f_kHz"], r["PA_atm"], r["R0_um"]) for r in C))
    x0 = {"fz": 0.0, "rb": 1.0}
    for j, e in enumerate(EOSL):
        for m in ("fz", "rb"):
            for s in (("P",) if e == "ideal" else ("V", "P")):
                vals = [E_cyc(next(r for r in C if (r["f_kHz"], r["PA_atm"], r["R0_um"]) == cd and r["eos"] == e), m, s) for cd in conds if any((r["f_kHz"], r["PA_atm"], r["R0_um"]) == cd and r["eos"] == e for r in C)]
                vals = [v for v in vals if np.isfinite(v)]
                if not vals:
                    continue
                xo = x0[m] + (j - 1.5) * 0.19
                if s == "P" and e != "ideal":
                    ax.plot([xo], [min(vals)], marker=MRK[e], mfc="white", mec=COL[e], ms=6, ls="none")
                else:
                    ax.plot([xo], [min(vals)], marker=MRK[e], color=COL[e], ms=6, ls="none")
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["frozen", "rebound"])
    ax.set_yscale("log")
    ax.set_yticks([20, 30, 40, 60, 80])
    ax.set_yticklabels(["20", "30", "40", "60", "80"])
    ax.minorticks_off()
    ax.set_ylabel("floor W/(nM) (kWh/kg CO$_2$)")
    ax.set_title("(d) minimum floor of the 24 conditions", loc="left", fontsize=9)
    ax.text(0.98, 0.04, "filled: chemistry from N/V;\nopen: ideal-gas density at P", transform=ax.transAxes, ha="right", fontsize=7)
    ax.set_xlim(-0.6, 1.6)
    for a in axs.ravel():
        a.tick_params(width=0.8)
    fig.tight_layout()
    fig.savefig(FIGS / "fig_eos_comparison.png", dpi=600)
    plt.close(fig)

    # Henglein
    B = load("B")
    fig, axs = plt.subplots(2, 2, figsize=(7.4, 6.0), sharex=True)
    for (i, m), ml in zip(enumerate(("fz", "rb")), ("frozen", "rebound")):
        for e in EOSL:
            rr = sorted([r for r in B if r["eos"] == e], key=lambda r: r["y_CO2"])
            y = np.array([r["y_CO2"] for r in rr])
            d = "P" if e == "ideal" else "V"
            co = np.array([fl(r.get(f"CO_{m}_{d}")) for r in rr])
            h2 = np.array([fl(r.get(f"H2_{m}_{d}")) for r in rr])
            axs[i, 0].plot(y[1:], co[1:] / np.nanmax(co[1:]), color=COL[e], marker=MRK[e], ms=3.2, lw=1.1, label=EN[e])
            axs[i, 1].plot(y, h2 / h2[0], color=COL[e], marker=MRK[e], ms=3.2, lw=1.1)
        axs[i, 0].set_ylabel(f"CO {ml} / its maximum")
        axs[i, 1].set_ylabel(f"H$_2$ {ml} / H$_2$(y = 0)")
        axs[i, 1].axhline(0.5, color="k", lw=0.5, ls=":")
    axs[1, 0].set_xlabel("CO$_2$ fraction y in the nucleus")
    axs[1, 1].set_xlabel("CO$_2$ fraction y in the nucleus")
    axs[0, 0].legend(frameon=False, fontsize=7.5)
    axs[0, 0].set_title("(a) CO, frozen", loc="left", fontsize=9)
    axs[0, 1].set_title("(b) H$_2$, frozen", loc="left", fontsize=9)
    axs[1, 0].set_title("(c) CO, rebound", loc="left", fontsize=9)
    axs[1, 1].set_title("(d) H$_2$, rebound", loc="left", fontsize=9)
    fig.tight_layout()
    fig.savefig(FIGS / "fig_henglein_eos.png", dpi=600)
    plt.close(fig)


if __name__ == "__main__":
    main()
