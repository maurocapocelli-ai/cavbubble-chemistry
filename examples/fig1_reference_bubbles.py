"""Fig. 1 and Table 3: the three reference bubbles (26.5 kHz, 1.2 atm, R0 = 4.5 um, 300 K, five cycles), ideal and van der Waals gas.
Run from the repository folder:  python examples/fig1_reference_bubbles.py     (about 1 min)
Writes data/results/fig1_reference_dynamics.csv (R, T, P of the last two cycles), table3_reference.csv and fig1_reference_bubbles.png."""
from common import RESULTS, Bubble, collapse_flags, mix, pmap, pyplot, write_csv

CASES = {"Ar, y = 0.2": mix(0.2, "Ar"), "N2, y = 0.2": mix(0.2, "N2"), "CO2-rich, y = 0.9": [0.05, 0.05, 0.0, 0.9]}
# Table 3 of the article: (T_max K, P_max GPa, gas density at R_min kg/m3)
TABLE3 = {("Ar, y = 0.2", "ideal"): (5123, 2.11, 1793), ("Ar, y = 0.2", "vdw"): (4879, 1.62, 630),
          ("N2, y = 0.2", "ideal"): (3403, 3.36, 3403), ("N2, y = 0.2", "vdw"): (3135, 2.02, 572),
          ("CO2-rich, y = 0.9", "ideal"): (2376, 4.20, 7711), ("CO2-rich, y = 0.9", "vdw"): (2185, 2.14, 776)}


def run(job):
    name, eos = job
    res = Bubble(CASES[name], 4.5e-6, f_kHz=26.5, PA_atm=1.2, T_liquid=300.0, eos=eos).solve(n_cycles=5)
    cf = collapse_flags(res)
    last2 = res.t >= res.t[-1] - 2 / 26.5e3
    return dict(name=name, eos=eos, Tmax=res.T.max(), Pmax=res.P.max() / 1e9, rho=cf["rho_min_kgm3"], rmin=cf["Rmin_um"], nb=cf["packing_max"],
                mach=cf["mach_max"], nonphysical=bool(cf["nonphysical"]), t=res.t[last2], R=res.R[last2], T=res.T[last2], P=res.P[last2])


if __name__ == "__main__":
    out = pmap(run, [(n, e) for n in CASES for e in ("ideal", "vdw")])
    rows, dyn = [], []
    print(f"{'case':18s} {'gas':6s} {'Tmax K':>7s} {'Pmax GPa':>9s} {'rho kg/m3':>10s} {'n*b':>5s} {'Mach':>5s}   Table 3 of the article")
    for o in out:
        ref = TABLE3[(o["name"], o["eos"])]
        ok = abs(o["Tmax"] - ref[0]) < 1 and abs(o["Pmax"] - ref[1]) < 0.0101 and abs(o["rho"] - ref[2]) < 1.5
        print(f"{o['name']:18s} {o['eos']:6s} {o['Tmax']:7.0f} {o['Pmax']:9.2f} {o['rho']:10.0f} {o['nb']:5.2f} {o['mach']:5.2f}   {ref}  {'matches' if ok else 'DIFFERS'}")
        rows.append(dict(case=o["name"], eos=o["eos"], Tmax_K=o["Tmax"], Pmax_GPa=o["Pmax"], rho_Rmin_kgm3=o["rho"], Rmin_um=o["rmin"], n_b_max=o["nb"],
                         mach_max=o["mach"], nonphysical=o["nonphysical"], matches_article=ok))
        dyn += [dict(case=o["name"], eos=o["eos"], t_us=1e6 * (t - o["t"][0]), R_um=1e6 * R, T_K=T, P_GPa=P / 1e9)
                for t, R, T, P in zip(o["t"][::4], o["R"][::4], o["T"][::4], o["P"][::4])]
    write_csv(RESULTS / "table3_reference.csv", rows)
    write_csv(RESULTS / "fig1_reference_dynamics.csv", dyn)
    plt = pyplot()
    fig, ax = plt.subplots(3, 3, figsize=(7.2, 5.6), sharex=True)
    for j, name in enumerate(CASES):
        for o in out:
            if o["name"] != name:
                continue
            ls = "-" if o["eos"] == "ideal" else "--"
            t = 1e6 * (o["t"] - o["t"][0])
            ax[0, j].plot(t, 1e6 * o["R"], ls, lw=1); ax[1, j].plot(t, o["T"], ls, lw=1, label=o["eos"]); ax[2, j].semilogy(t, o["P"] / 1e9, ls, lw=1)
        ax[0, j].set_title(name); ax[2, j].set_xlabel("t (us)")
    ax[0, 0].set_ylabel("R (um)"); ax[1, 0].set_ylabel("T (K)"); ax[2, 0].set_ylabel("P (GPa)"); ax[1, 0].legend(frameon=False)
    fig.tight_layout(); fig.savefig(RESULTS / "fig1_reference_bubbles.png", dpi=200)
    print("written", RESULTS)
