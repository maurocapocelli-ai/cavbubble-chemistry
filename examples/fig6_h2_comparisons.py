"""Fig. 6: H2 production against published models (Ar-saturated water, 20 C).
(a) optimum initial radius for H2 at 1.727 atm and 140, 355, 1000 kHz against Merouani and Hamdaoui (H2 per collapse, frozen and rebound chemistry);
(b) H2 per bubble accumulated over 50 us against Kerboua et al. (0.48 W/cm2; R0 = 20, 5, 3, 2.7 um at 20, 210, 326, 488 kHz) and (c) at 20 kHz versus intensity.
In (b, c) the chemistry is applied at every collapse that ends within the 50 us and the moles of H2 are summed. Values of Kerboua et al. are results of their model.
Run from the repository folder:  python examples/fig6_h2_comparisons.py     (about 3 min). Writes data/results/fig6a_optimum_radius.csv, fig6bc_kerboua.csv, fig6_h2_comparisons.png."""
import numpy as np

from common import RESULTS, Bubble, literature, pa_from_intensity, pmap, post_collapse, pyplot, write_csv

AR = [0.9999, 1e-4, 0.0, 0.0]
R0_GRID = [0.5, 0.8, 1, 1.25, 1.5, 1.75, 2, 2.25, 2.5, 3, 3.5, 4, 4.5, 5, 5.5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 18, 20, 25]
KERBOUA = [(20, 20, 0.48), (210, 5, 0.48), (326, 3, 0.48), (488, 2.7, 0.48), (20, 20, 0.333), (20, 20, 0.403)]
T_WIN = 50e-6


def run_radius(job):
    f, R0 = job
    out = dict(f_kHz=f, R0_um=R0, H2_frozen=np.nan, H2_rebound=np.nan)
    try:
        res = Bubble(AR, R0 * 1e-6, f_kHz=f, PA_atm=1.727, T_liquid=293.15).solve(n_cycles=5)
        for m in ("frozen", "rebound"):
            out[f"H2_{m}"] = post_collapse(res.profile(), m)["mol_H2"]
    except Exception:  # noqa: BLE001  (the chemistry cannot be integrated at the highest temperatures)
        pass
    return out


def run_kerboua(job):
    f, R0, I = job
    res = Bubble(AR, R0 * 1e-6, f_kHz=f, PA_atm=pa_from_intensity(I), T_liquid=293.15).solve(t_end=T_WIN + 0.3e-6, rtol=1e-8)
    a = res.profile(); t, R, T = a[:, 0], a[:, 1], a[:, 2]
    mins = [i for i in range(1, len(R) - 1) if R[i] <= R[i - 1] and R[i] < R[i + 1] and t[i] <= T_WIN and T[i] >= 1000.0]
    out = dict(f_kHz=f, R0_um=R0, I_Wcm2=I, n_collapses=len(mins), Tmax_K=T[t <= T_WIN].max())
    for m in ("frozen", "rebound"):
        ys = []
        for i in mins:
            try:
                ys.append(post_collapse(a, m, index=i)["mol_H2"])
            except Exception:  # noqa: BLE001
                ys.append(np.nan)
        out[f"H2_50us_{m}"] = float(np.nansum(ys)) if ys else 0.0
    return out


if __name__ == "__main__":
    fa = (140, 355, 1000)
    rad = pmap(run_radius, [(f, R) for f in fa for R in R0_GRID])
    fm, rm = literature("Merouani and Hamdaoui", "Optimum")
    rows = []
    print("optimum radius (um): this work frozen / rebound, Merouani and Hamdaoui")
    for f in fa:
        sel = [r for r in rad if r["f_kHz"] == f]
        row = dict(f_kHz=f, R0_opt_MH2016=float(rm[list(fm).index(f)]))
        for m in ("frozen", "rebound"):
            h = np.array([r[f"H2_{m}"] for r in sel]); row[f"R0_opt_{m}"] = sel[int(np.nanargmax(h))]["R0_um"]
        rows.append(row); print(f"{f:5d} kHz: {row['R0_opt_frozen']:6.2f} / {row['R0_opt_rebound']:6.2f}   {row['R0_opt_MH2016']:6.2f}")
    write_csv(RESULTS / "fig6a_optimum_radius.csv", rad)
    ker = pmap(run_kerboua, KERBOUA)
    fk, vk = literature("Kerboua", "H2 per bubble (accumulated over 50 us)")
    ik, vik = literature("Kerboua", "H2 per bubble (accumulated over 50 us), 20 kHz")
    pub = {(float(f), 0.48): v for f, v in zip(fk, vk)}; pub.update({(20.0, float(i)): v for i, v in zip(ik, vik)})
    print("H2 per bubble in 50 us (mol): this work frozen / rebound, Kerboua et al.")
    for r in ker:
        r["H2_Kerboua"] = pub.get((float(r["f_kHz"]), r["I_Wcm2"]), np.nan)
        print(f"{r['f_kHz']:5.0f} kHz R0 = {r['R0_um']:4.1f} um I = {r['I_Wcm2']:5.3f} W/cm2: {r['H2_50us_frozen']:9.2e} / {r['H2_50us_rebound']:9.2e}   {r['H2_Kerboua']:9.2e}   ({r['n_collapses']} collapses)")
    write_csv(RESULTS / "fig6bc_kerboua.csv", ker)
    plt = pyplot()
    fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.7))
    for m, mk in (("frozen", "o"), ("rebound", "s")):
        ax[0].plot(fa, [r[f"R0_opt_{m}"] for r in rows], mk, mfc="none", label=m)
    ax[0].plot(fa, [r["R0_opt_MH2016"] for r in rows], "k^", label="Merouani and Hamdaoui"); ax[0].set_xscale("log"); ax[0].set_yscale("log")
    ax[0].set_xlabel("frequency (kHz)"); ax[0].set_ylabel("optimum R$_0$ (um)"); ax[0].legend(frameon=False, fontsize=7)
    b = [r for r in ker if r["I_Wcm2"] == 0.48]; c = sorted([r for r in ker if r["f_kHz"] == 20], key=lambda r: r["I_Wcm2"])
    for a, rr, xk in ((ax[1], b, "f_kHz"), (ax[2], c, "I_Wcm2")):
        for m, mk in (("frozen", "o"), ("rebound", "s")):
            a.semilogy(np.array([r[xk] for r in rr]), np.maximum([r[f"H2_50us_{m}"] for r in rr], 1e-30), mk, mfc="none", label=m)
        a.semilogy([r[xk] for r in rr], [r["H2_Kerboua"] for r in rr], "k^", label="Kerboua et al."); a.set_ylim(1e-27, 1e-12)
    ax[1].set_xlabel("frequency (kHz)"); ax[2].set_xlabel("intensity at 20 kHz (W/cm$^2$)"); ax[1].set_ylabel("H$_2$ in 50 us (mol)"); ax[1].legend(frameon=False, fontsize=7)
    fig.tight_layout(); fig.savefig(RESULTS / "fig6_h2_comparisons.png", dpi=200)
    print("written", RESULTS)
