"""Lists of conditions of WP23.
(a) the twelve best conditions of the van der Waals cost-floor map (wp20_eos/data/C_conditions.csv, group 'top12'; Ar-CO2 y = 0.2), ideal and vdW; plus the y variants at the
    two best positions (y = 0.1 and 0.4: the minimum over y is at 0.1; wp17 b4_y_minima.csv).
(b) Henglein: 300 kHz, R0 = 5 um, 3.18 atm, 293.15 K, beta = 1: CO (Ar-CO2 y = 0.2) and H2 (Ar-H2O).
(c) H2 minima (Ar-H2O): Supplementary Table S21 / wp3b / wp12 / wp17 positions.
(d) the three reference bubbles: 26.5 kHz, 1.2 atm, R0 = 4.5 um, 300 K (Ar y = 0.2, N2 y = 0.2, CO2-rich y = 0.9)."""
import wp23_common as w
from cavbubble import mix

TOP12 = [(150, 1.5, 6), (500, 2.0, 3), (300, 2.0, 6), (150, 1.5, 3), (300, 2.0, 5), (200, 1.5, 8), (500, 2.0, 2), (200, 1.5, 5),
         (500, 2.5, 3), (300, 2.0, 3), (200, 3.2, 9), (300, 2.5, 6)]
# H2: (f kHz, PA atm, R0 um, T liquid K, label)
PA_H = 3.22e5 / 101325.0                  # Henglein 3.22 bar = 3.1779 atm (the "3.18 atm" of the text; same value as in wp3/wp3b)
H2_CONDS = [(200, 3.2, 16, 300.0, "H2 min (non-periodic)"), (150, 3.2, 20, 300.0, "H2"), (200, 3.2, 14, 300.0, "H2"),
            (300, 2.0, 6, 300.0, "H2"), (200, 1.5, 8, 300.0, "H2 periodic min"), (150, 1.5, 6, 300.0, "H2 periodic"),
            (200, 2.0, 8, 300.0, "H2 periodic"), (300, PA_H, 5, 293.15, "H2 Henglein"), (140, 1.727, 14, 293.15, "H2 Merouani-Hamdaoui")]


def make_jobs(eos_list=("vdw", "ideal"), groups=("a", "b", "c", "d"), rtol=1e-8, save_traj=True):
    jobs = []
    for eos in eos_list:
        if "a" in groups:
            for i, (f, PA, R0) in enumerate(TOP12):
                jobs.append(dict(tag=f"a|{eos}|{f}|{PA}|{R0}|y0.2", group="a_top12", label=f"top12 #{i + 1}", eos=eos, product="CO", R0_um=R0, f_kHz=f,
                                 PA_atm=PA, comp=w.comp_ar_co2(0.2)))
            for y, (f, PA, R0) in [(0.1, (300, 2.0, 6)), (0.1, (150, 1.5, 6)), (0.4, (150, 1.5, 6))]:
                jobs.append(dict(tag=f"a|{eos}|{f}|{PA}|{R0}|y{y}", group="a_yvar", label=f"y variant {y}", eos=eos, product="CO", R0_um=R0, f_kHz=f,
                                 PA_atm=PA, comp=w.comp_ar_co2(y)))
        if "b" in groups:
            jobs.append(dict(tag=f"b|{eos}|300|3.18|5|CO", group="b_henglein", label="Henglein CO (y 0.2)", eos=eos, product="CO", R0_um=5, f_kHz=300,
                             PA_atm=PA_H, T=293.15, comp=w.comp_ar_co2(0.2)))
            jobs.append(dict(tag=f"b|{eos}|300|3.18|5|H2", group="b_henglein", label="Henglein H2 (Ar-H2O)", eos=eos, product="H2", R0_um=5, f_kHz=300,
                             PA_atm=PA_H, T=293.15, comp=w.AR_H2O))
        if "c" in groups:
            for (f, PA, R0, T, lab) in H2_CONDS:
                if f == 300 and PA == PA_H:
                    continue                                  # Henglein H2 is in group b
                jobs.append(dict(tag=f"c|{eos}|{f}|{PA}|{R0}|H2", group="c_h2", label=lab, eos=eos, product="H2", R0_um=R0, f_kHz=f, PA_atm=PA, T=T,
                                 comp=w.AR_H2O))
        if "d" in groups:
            for name, comp in (("Ar y0.2", mix(0.2, "Ar")), ("N2 y0.2", mix(0.2, "N2")), ("CO2-rich y0.9", [0.05, 0.05, 0.0, 0.9])):
                jobs.append(dict(tag=f"d|{eos}|ref|{name}", group="d_reference", label="reference " + name, eos=eos, product="CO", R0_um=4.5, f_kHz=26.5,
                                 PA_atm=1.2, comp=comp))
    for j in jobs:
        j["rtol"] = rtol
        j["save_traj"] = save_traj
    return jobs


def grid_jobs(eos="vdw"):
    """Coupled mini-map of CO2 -> CO (the mini-grid of wp3b: f = 150, 200, 300, 500 kHz x PA = 1.5, 2, 2.5, 3.2 atm x R0 = 3, 4, 5, 6, 8 um, Ar-CO2 y = 0.2), without the
    rebound chemistry (not needed for the coupled minimum)."""
    out = []
    done = {(f, PA, R0) for f, PA, R0 in TOP12}
    for f in (150, 200, 300, 500):
        for PA in (1.5, 2.0, 2.5, 3.2):
            for R0 in (3, 4, 5, 6, 8):
                if (f, PA, R0) in done:
                    continue
                out.append(dict(tag=f"g|{eos}|{f}|{PA}|{R0}|y0.2", group="g_grid", label="grid", eos=eos, product="CO", R0_um=R0, f_kHz=f, PA_atm=PA,
                                comp=w.comp_ar_co2(0.2), skip_rebound=True, rtol=1e-8, save_traj=False))
    return out


def yvar_jobs(eos="vdw"):
    out = []
    for (f, PA, R0) in [(150, 1.5, 6), (300, 2.0, 6), (500, 2.0, 3)]:
        for y in (0.05, 0.1, 0.3, 0.4):
            if (y, (f, PA, R0)) in [(0.1, (300, 2.0, 6)), (0.1, (150, 1.5, 6)), (0.4, (150, 1.5, 6))]:
                continue
            out.append(dict(tag=f"a|{eos}|{f}|{PA}|{R0}|y{y}", group="a_yvar", label=f"y variant {y}", eos=eos, product="CO", R0_um=R0, f_kHz=f, PA_atm=PA,
                            comp=w.comp_ar_co2(y), rtol=1e-8, save_traj=False))
    return out
