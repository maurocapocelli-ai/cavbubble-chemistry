"""Fig. 5a,b: comparison with Merouani et al. (first collapse, Ar-saturated water at 20 C, 1 W/cm2, frequency 20-1100 kHz, the radii of their Table 1).
For each frequency the initial radius is varied by +/-10% around their value (band). Prints the ratio to their T_max and water fraction.
Run from the repository folder:  python examples/fig5_merouani.py     (about 1 min). Writes data/results/fig5_merouani.csv and fig5_merouani.png."""
import numpy as np

from common import RESULTS, LITERATURE, Bubble, first_collapse, pa_from_intensity, pmap, pyplot, read_csv, write_csv

AR = [0.9999, 1e-4, 0.0, 0.0]
FACTORS = [0.90, 0.95, 1.0, 1.05, 1.10]


def run(job):
    f, R0, fac = job
    res = Bubble(AR, R0 * fac * 1e-6, f_kHz=f, PA_atm=pa_from_intensity(1.0), T_liquid=293.15).solve(n_cycles=2)
    return dict(f_kHz=f, R0_um=R0 * fac, factor=fac, **first_collapse(res.profile()))


if __name__ == "__main__":
    ref = read_csv(LITERATURE / "merouani_first_collapse.csv")
    rows = pmap(run, [(float(r["f_kHz"]), float(r["R0_um"]), fac) for r in ref for fac in FACTORS])
    write_csv(RESULTS / "fig5_merouani.csv", rows)
    print(f"{'f kHz':>6s} {'R0 um':>6s} | {'Rmax/R0':>8s} {'(M16)':>6s} | {'Tmax K':>7s} {'band':>13s} {'(M16)':>6s} {'ratio':>6s} | {'x(H2O)':>7s} {'(M16)':>6s}")
    for r in ref:
        f, R0 = float(r["f_kHz"]), float(r["R0_um"])
        c = next(x for x in rows if x["f_kHz"] == f and x["factor"] == 1.0)
        band = [x["Tmax_K"] for x in rows if x["f_kHz"] == f]
        print(f"{f:6.0f} {R0:6.2f} | {c['Rmax_R0']:8.2f} {float(r['Rmax_over_R0']):6.2f} | {c['Tmax_K']:7.0f} {min(band):6.0f}-{max(band):<6.0f} {float(r['Tmax_K']):6.0f} "
              f"{c['Tmax_K'] / float(r['Tmax_K']):6.2f} | {c['yH2O']:7.2f} {float(r['x_H2O_at_Rmin']):6.2f}")
    plt = pyplot()
    fig, ax = plt.subplots(1, 2, figsize=(6.4, 2.6))
    fk = [float(r["f_kHz"]) for r in ref]
    for a, key, mkey, sc, lab in ((ax[0], "Tmax_K", "Tmax_K", 1e3, "T$_{max}$ (10$^3$ K)"), (ax[1], "yH2O", "x_H2O_at_Rmin", 1.0, "H$_2$O mole fraction at collapse")):
        lo = [min(x[key] for x in rows if x["f_kHz"] == f) / sc for f in fk]; hi = [max(x[key] for x in rows if x["f_kHz"] == f) / sc for f in fk]
        a.fill_between(fk, lo, hi, alpha=0.35, label="this work, R$_0$ +/- 10%"); a.plot(fk, [float(r[mkey]) / sc for r in ref], "ko", mfc="none", label="Merouani et al.")
        a.set_xscale("log"); a.set_xlabel("frequency (kHz)"); a.set_ylabel(lab)
    ax[0].legend(frameon=False, fontsize=7); fig.tight_layout(); fig.savefig(RESULTS / "fig5_merouani.png", dpi=200)
    print("written", RESULTS)
