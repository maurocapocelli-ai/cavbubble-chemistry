"""Calibration on the experiment of Henglein (300 kHz, 3.18 atm, 20 C, R0 = 5 um): Fig. 3 and Fig. 4b.
(a) CO and H2 per collapse versus the CO2 fraction y in the bubble, frozen and rebound chemistry, compared with the digitized data of Henglein
    mapped with the CO2/Ar solubility ratio S = 26;
(b) ratio of the CO maximum to the H2 yield without CO2 versus the vapour-supply factor beta; the measured ratio is 1.72 (+/- 7%).
Ideal gas, and van der Waals gas with the chemistry started from the actual density of the bubble.  (about 2 min)
Run from the repository folder:  python examples/fig3_fig4_henglein.py
Writes data/results/fig3_henglein_scan.csv, fig4b_beta_ratio.csv and fig3_fig4_henglein.png. The coupled kinetics (dash-dotted in the article) is not run here."""
import numpy as np

from common import RESULTS, Bubble, bubble_composition_from_gas, literature, mix, pmap, post_collapse, pyplot, write_csv

S = 26.0
Y_SCAN = [0, 0.005, 0.01, 0.02, 0.03, 0.05, 0.07, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5]
Y_MAX = [0.1, 0.15, 0.2, 0.25, 0.3]                 # grid on which the CO maximum is taken in the beta scan
BETAS = [0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0]
MEASURED_RATIO = 1.72


def run(job):
    eos, y, beta = job
    res = Bubble(mix(y), 5e-6, f_kHz=300, PA_atm=3.18, T_liquid=293.15, beta=beta, eos=eos).solve(n_cycles=5)
    dens = "P" if eos == "ideal" else "V"
    out = dict(eos=eos, y=y, beta=beta, Tmax_K=res.T.max())
    for mode in ("frozen", "rebound"):
        r = post_collapse(res.profile(), mode, density_from=dens)
        out[f"CO_{mode}"], out[f"H2_{mode}"] = max(r["mol_CO"], 0.0), r["mol_H2"]
    return out


if __name__ == "__main__":
    eos_list = ("ideal", "vdw")
    scan = pmap(run, [(e, y, 1.0) for e in eos_list for y in Y_SCAN])
    write_csv(RESULTS / "fig3_henglein_scan.csv", scan)
    bs = pmap(run, [(e, y, b) for e in eos_list for b in BETAS if b != 1.0 for y in [0] + Y_MAX])
    bs += [r for r in scan if r["y"] in [0] + Y_MAX]
    rows = []
    print("ratio CO_max / H2(y = 0), measured 1.72 +/- 7%")
    print(f"{'beta':>5s} " + " ".join(f"{e + '-' + m:>14s}" for e in eos_list for m in ("frozen", "rebound")))
    for b in BETAS:
        row = dict(beta=b)
        for e in eos_list:
            sel = [r for r in bs if r["eos"] == e and r["beta"] == b]
            h2 = {m: next(r[f"H2_{m}"] for r in sel if r["y"] == 0) for m in ("frozen", "rebound")}
            for m in ("frozen", "rebound"):
                row[f"{e}_{m}"] = max(r[f"CO_{m}"] for r in sel if r["y"] > 0) / h2[m]
        rows.append(row)
        print(f"{b:5.1f} " + " ".join(f"{row[f'{e}_{m}']:14.2f}" for e in eos_list for m in ("frozen", "rebound")))
    write_csv(RESULTS / "fig4b_beta_ratio.csv", rows)
    for e in eos_list:
        sel = [r for r in scan if r["eos"] == e]
        co = {m: np.array([r[f"CO_{m}"] for r in sel]) for m in ("frozen", "rebound")}
        ys = np.array([r["y"] for r in sel])
        h2 = {m: np.array([r[f"H2_{m}"] for r in sel]) for m in ("frozen", "rebound")}
        def half(m):
            hn = h2[m] / h2[m][0]; i = int(np.argmax(hn < 0.5)); return np.interp(0.5, [hn[i], hn[i - 1]], [ys[i], ys[i - 1]])
        print(f"{e:5s}: CO maximum at y = {ys[np.argmax(co['frozen'])]:.2f} (frozen), {ys[np.argmax(co['rebound'])]:.2f} (rebound); "
              f"H2 halved at y = {half('frozen'):.3f} (frozen), {half('rebound'):.3f} (rebound)")
    plt = pyplot()
    fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.7))
    xg, vg = literature("Henglein", "CO yield"); xh, vh = literature("Henglein", "H2 yield")
    for k, (m, ls) in enumerate((("frozen", "-"), ("rebound", "--"))):
        for e, c in (("ideal", "C0"), ("vdw", "C3")):
            sel = [r for r in scan if r["eos"] == e]
            ys = [r["y"] for r in sel]; co = np.array([r[f"CO_{m}"] for r in sel]); h2 = np.array([r[f"H2_{m}"] for r in sel])
            ax[0].plot(ys, co / co.max(), ls, color=c, lw=1, label=f"{e}, {m}" if True else None); ax[1].plot(ys, h2 / h2[0], ls, color=c, lw=1)
    for a, x, v in ((ax[0], xg, vg), (ax[1], xh, vh)):
        a.errorbar(bubble_composition_from_gas(x, S), v, yerr=0.05 * v, fmt="ko", mfc="none", ms=4)
        a.set_xlabel("CO$_2$ fraction in the bubble, y"); a.set_xlim(0, 0.5)
    ax[0].set_ylabel("CO per collapse / maximum"); ax[1].set_ylabel("H$_2$ per collapse / H$_2$(y = 0)"); ax[0].legend(frameon=False, fontsize=7)
    for e, c in (("ideal", "C0"), ("vdw", "C3")):
        for m, ls in (("frozen", "-"), ("rebound", "--")):
            ax[2].semilogx(BETAS, [r[f"{e}_{m}"] for r in rows], ls, color=c, lw=1)
    ax[2].axhspan(MEASURED_RATIO * 0.93, MEASURED_RATIO * 1.07, color="0.8"); ax[2].set_xlabel("beta"); ax[2].set_ylabel("CO max / H$_2$(y = 0)")
    fig.tight_layout(); fig.savefig(RESULTS / "fig3_fig4_henglein.png", dpi=200)
    print("written", RESULTS)
