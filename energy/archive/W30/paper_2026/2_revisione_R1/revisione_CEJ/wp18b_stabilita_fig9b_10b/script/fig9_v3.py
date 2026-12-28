"""Fig. 9 v3. (a) invariato rispetto a fig9_vdw_v2.png (dati WP17, letti in sola lettura). (b) E_AC (Iac = 10 W/mL, nb = 3500 mL^-1, frozen) contro frequenza a 1.2 atm, Ar-CO2 y = 0.2,
con 14 raggi R0 = 2-12 um: vdW (stato V) mediana con banda interquartile 25-75%, puntini = singoli nuclei attivi (Tmax >= 3000 K), ideale (tratteggio) e vdW P (puntinato) solo mediana;
simboli vuoti e n annotato dove i nuclei attivi sono n < 6. Asse x fino a 300 kHz (frequenze calcolate: nessun nucleo attivo dove la curva finisce).
Uscite: figs/fig9_vdw_v3.png, data/fig9b_v3_plotted.csv."""
import csv

from fig_common import *  # noqa: F401,F403
from stab_common import ALL_R, F_ALL, flag_active, load_cases, select
from wp18b_common import KWH, M_CO2, M_H2, REV

W17 = REV / "wp17_vdw_esteso" / "data"
SER = [("H2_15kHz", "H2", 15.0, "H$_2$, 15 kHz"), ("H2_26.5kHz", "H2", 26.5, "H$_2$, 26.5 kHz"), ("CO_y0.2_26.5kHz", "CO", 26.5, "CO, y = 0.2, 26.5 kHz")]
NMIN = 6


def fin(x):
    return isinstance(x, float) and np.isfinite(x)


def load_a():
    out = {}
    for eos in ("ideal", "vdw"):
        for r in csv.DictReader(open(W17 / f"b2_fig9a_{eos}.csv", encoding="utf-8")):
            r = {k: num(v) if k not in ("tag", "label", "eos", "gas", "err") else v for k, v in r.items()}
            if str(r.get("err", "")).startswith("ERR") or not fin(r.get("W_J")):
                continue
            ser = r["label"]; sp = "CO" if ser.startswith("CO") else "H2"; R = r["R0_um"]; Tc = r.get("Tc_naive_K")
            for st in (("P",) if eos == "ideal" else ("V", "P")):
                key = "ideal" if eos == "ideal" else f"vdW_{st}"
                d = out.setdefault((ser, key, R), {})
                n = r.get(f"{sp}_fz_{st}")
                d["n_fz"] = n if fin(n) else float("nan")
                d["active"] = int(fin(Tc) and Tc > 1000)
    return out


A = load_a()
cs = flag_active(load_cases(), 3000.0, 3000.0)
fig, ax = plt.subplots(1, 2, figsize=(W, 3.4), gridspec_kw={"wspace": 0.30, "left": 0.09, "right": 0.985, "bottom": 0.16, "top": 0.93})
a = ax[0]
sty = {"H2_15kHz": C_AR, "H2_26.5kHz": C_CO2, "CO_y0.2_26.5kHz": C_BLK}
for ser, sp, f, lab in SER:
    c = sty[ser]
    Rs = sorted({R for (s, e, R) in A if s == ser})
    for e, ls, mk in (("ideal", "--", "o"), ("vdW_V", "-", "o"), ("vdW_P", ":", "")):
        pts = [(R, A[(ser, e, R)]["n_fz"]) for R in Rs if (ser, e, R) in A and A[(ser, e, R)]["active"] and fin(A[(ser, e, R)]["n_fz"]) and A[(ser, e, R)]["n_fz"] > 0]
        if pts:
            a.plot(*zip(*pts), ls, color=c, marker=mk or None, ms=2.5, lw=1.2, mfc="white" if e == "ideal" else c, label=(f"{lab}" if e == "vdW_V" else None))
a.set_xscale("log"); a.set_yscale("log")
a.set_xlim(1.7, 28); a.set_ylim(1e-18, 1e-13)
a.set_xticks([2, 3, 5, 10, 25]); a.set_xticklabels(["2", "3", "5", "10", "25"]); a.xaxis.set_minor_formatter(mt.NullFormatter())
a.set_xlabel("Initial radius, R$_0$ (μm)"); a.set_ylabel("Product per collapse (mol)")
logfmt(a)
a.legend(loc="lower right", handlelength=1.8, fontsize=7)
panel(a, "(a)", x=-0.20)

b = ax[1]
F_A = [f for f in F_ALL if f != 250.0]
rows = []
fmax_valid = {}
for m, ls, mk, lab, col in (("ideal", "--", "o", "ideal gas", C_GRAY), ("vdW_V", "-", "o", "van der Waals, real density", C_AR), ("vdW_P", ":", "s", "van der Waals, ideal density", C_AR)):
    xs, med, lo, hi, nn = [], [], [], [], []
    for f in F_A:
        v = [x["E_fixed"] for x in select(cs, m, "Ar", 1.2, f, ALL_R)]
        rows.append(dict(model=m, f_kHz=f, n_active=len(v), median=float(np.median(v)) if len(v) >= 3 else np.nan, q25=float(np.percentile(v, 25)) if len(v) >= 3 else np.nan,
                         q75=float(np.percentile(v, 75)) if len(v) >= 3 else np.nan, vmin=min(v) if v else np.nan, vmax=max(v) if v else np.nan))
        if v and m == "vdW_V":
            b.plot([f] * len(v), v, ".", color=C_AR, ms=1.8, alpha=0.4, mew=0, zorder=1)
        if len(v) >= 3:
            q = np.percentile(v, [25, 50, 75])
            xs.append(f); med.append(q[1]); lo.append(q[0]); hi.append(q[2]); nn.append(len(v))
    fmax_valid[m] = max(xs)
    if m == "vdW_V":
        b.fill_between(xs, lo, hi, color=C_AR, alpha=0.18, lw=0, zorder=2, label="interquartile range (vdW, real density)")
    b.plot(xs, med, ls, color=col, lw=1.3, zorder=3, label=lab)
    for xx, mm, n in zip(xs, med, nn):
        b.plot([xx], [mm], mk, color=col, ms=3.2, mfc="white" if (m == "ideal" or n < NMIN) else col, mew=0.9, zorder=4)
        if m == "vdW_V" and n < NMIN:
            b.annotate(f"n = {n}", (xx, mm), xytext=(0, -13), textcoords="offset points", ha="center", fontsize=6.3, color=C_GRAY)
write_csv(rows, "fig9b_v3_plotted.csv")
b.set_xscale("log"); b.set_yscale("log")
b.set_xlim(17, 350); b.set_ylim(15, 3e4)
b.set_xticks([20, 30, 50, 100, 200, 300]); b.set_xticklabels(["20", "30", "50", "100", "200", "300"]); b.xaxis.set_minor_formatter(mt.NullFormatter())
b.set_yticks([100, 1000, 10000]); b.set_yticklabels(["10$^2$", "10$^3$", "10$^4$"]); b.yaxis.set_minor_formatter(mt.NullFormatter())
b.set_xlabel("Frequency (kHz)"); b.set_ylabel("E$_{AC}$ (kWh/kg of CO$_2$)")
b.text(0.97, 0.60, "P$_A$ = 1.2 atm, Ar–CO$_2$ (y = 0.2)\nR$_0$ = 2–12 μm (14 radii)", transform=b.transAxes, ha="right", va="top", fontsize=6.8)
b.text(0.97, 0.36, "above 80 kHz:\nfewer than 3 nuclei\nreach 3000 K\n(dots: single nuclei)", transform=b.transAxes, ha="right", va="top", fontsize=6.5, color=C_GRAY)
b.plot([], [], ".", color=C_AR, ms=3, alpha=0.6, ls="", label="single active nuclei (vdW)")
b.legend(loc="upper left", handlelength=1.8, fontsize=6.6, bbox_to_anchor=(0.0, 1.0))
panel(b, "(b)", x=-0.20)
print("ultima frequenza con >= 3 nuclei attivi:", fmax_valid)
save(fig, "fig9_vdw_v3.png")
