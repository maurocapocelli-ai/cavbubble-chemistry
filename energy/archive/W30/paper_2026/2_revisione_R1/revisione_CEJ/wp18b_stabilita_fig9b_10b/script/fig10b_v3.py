"""Fig. 10b v3 (14 raggi R0 = 2-12 um; soglia 3000 K; coerente: Iac ~ PA^2, tetto di potenza), 2 atm.
(a) E_AC contro frequenza per Ar e N2 (y = 0.2): vdW (stato V) mediana (linea piena) con banda interquartile 25-75% (non min-max); puntini = singoli nuclei attivi; ideale = mediana tratteggiata.
Simboli vuoti dove i nuclei attivi sono n < 6 (n annotato). (b) Rapporto N2/Ar delle mediane (vdW V pieno, ideale tratteggiato; simboli vuoti se n < 6 in uno dei due gas).
Dati: casi di stab_common. Criterio di attivazione: Tmax >= 3000 K (default, come manoscritto) oppure CRIT=Tc (Tc del collasso della resa naive >= 3000 K).
Uscite: figs/fig10b_vdw_v3.png (CRIT=Tmax) o fig10b_vdw_v3_Tc.png (CRIT=Tc), data/fig10b_v3_plotted[_Tc].csv."""
import copy
import os

from fig_common import *  # noqa: F401,F403
from stab_common import ALL_R, F_ALL, flag_active, load_cases, select

CRIT = os.environ.get("CRIT", "Tmax")            # "Tmax" (criterio del manoscritto) oppure "Tc" (temperatura del collasso che porta la resa)
SUF = "" if CRIT == "Tmax" else "_Tc"
base = load_cases()
cs = flag_active(copy.deepcopy(base), 3000.0, 3000.0, CRIT)
alt = flag_active(copy.deepcopy(base), 3000.0, 3000.0, "Tc" if CRIT == "Tmax" else "Tmax")   # criterio alternativo, per il test di robustezza
CRIT_FACTOR = 10.0


def unstable(gas, f, n, med):
    """simbolo vuoto se: n < 6 nuclei attivi, oppure la mediana cambia di piu' di un fattore 10 (o diventa indefinita, n < 3) con il criterio di attivazione alternativo (Tmax <-> Tc)"""
    a = [x["E_coh"] for x in select(alt, "vdW_V", gas, 2.0, f, ALL_R)]
    if n < NMIN or len(a) < 3:
        return True
    r = np.median(a) / med
    return not (1 / CRIT_FACTOR < r < CRIT_FACTOR)

NMIN = 6
fig, ax = plt.subplots(1, 2, figsize=(W, 3.4), gridspec_kw={"wspace": 0.34, "left": 0.095, "right": 0.985, "bottom": 0.16, "top": 0.93})
a, r = ax
rows = []
data = {}
for gas, lab, c in (("Ar", "Ar–CO$_2$ (y = 0.2)", C_AR), ("N2", "N$_2$–CO$_2$ (y = 0.2)", C_N2)):
    xs, med, lo, hi, nn, ideal_x, ideal_med, ideal_n, uns = [], [], [], [], [], [], [], [], []
    for f in F_ALL:
        v = [x["E_coh"] for x in select(cs, "vdW_V", gas, 2.0, f, ALL_R)]
        i = [x["E_coh"] for x in select(cs, "ideal", gas, 2.0, f, ALL_R)]
        if len(v) >= 3:
            q = np.percentile(v, [25, 50, 75])
            xs.append(f); med.append(q[1]); lo.append(q[0]); hi.append(q[2]); nn.append(len(v)); uns.append(unstable(gas, f, len(v), q[1]))
            a.plot([f] * len(v), v, ".", color=c, ms=1.6, alpha=0.35, zorder=1, mew=0)
        if len(i) >= 3:
            ideal_x.append(f); ideal_med.append(float(np.median(i))); ideal_n.append(len(i))
        rows.append(dict(gas=gas, f_kHz=f, n_vdW_V=len(v), median_vdW_V=float(np.median(v)) if len(v) >= 3 else np.nan, q25_vdW_V=float(np.percentile(v, 25)) if len(v) >= 3 else np.nan,
                         q75_vdW_V=float(np.percentile(v, 75)) if len(v) >= 3 else np.nan, n_ideal=len(i), median_ideal=float(np.median(i)) if len(i) >= 3 else np.nan))
    data[gas] = dict(uns=uns, x=np.array(xs), med=np.array(med), lo=np.array(lo), hi=np.array(hi), n=np.array(nn), ix=np.array(ideal_x), im=np.array(ideal_med), inn=np.array(ideal_n))
    d = data[gas]
    a.fill_between(d["x"], d["lo"], d["hi"], color=c, alpha=0.18, lw=0, zorder=2)
    a.plot(d["x"], d["med"], "-", color=c, lw=1.4, label=lab, zorder=3)
    for xx, mm, n, u in zip(d["x"], d["med"], d["n"], d["uns"]):
        a.plot([xx], [mm], "o", color=c, ms=3.4, mfc="white" if u else c, mew=0.9, zorder=4)
        if n < NMIN:
            a.annotate(f"{n}", (xx, mm), xytext=(0, 5 if gas == "N2" else -9), textcoords="offset points", ha="center", fontsize=6, color=c)
    a.plot(d["ix"], d["im"], "--", color=c, lw=0.8, alpha=0.85, zorder=3)
a.set_xscale("log"); a.set_yscale("log")
a.set_xlim(16, 350); a.set_ylim(30, 3e7)
a.set_xticks([20, 50, 100, 300]); a.set_xticklabels(["20", "50", "100", "300"]); a.xaxis.set_minor_formatter(mt.NullFormatter())
a.set_xlabel("Frequency (kHz)"); a.set_ylabel("E$_{AC}$ (kWh/kg of CO$_2$)")
a.text(0.97, 0.52, "P$_A$ = 2 atm", transform=a.transAxes, ha="right", va="bottom", fontsize=7.5)
logfmt(a)
a.plot([], [], "--", color=C_GRAY, lw=0.8, label="ideal gas (median)")
a.plot([], [], "o", color=C_GRAY, mfc="white", ms=3.4, mew=0.9, ls="", label="open: n < 6 or unstable")
a.legend(loc="upper right", handlelength=1.4, fontsize=6.5, bbox_to_anchor=(1.0, 1.0), borderaxespad=0.3)
panel(a, "(a)", x=-0.22)

# (b) rapporto N2/Ar
for m, ls, c in (("ideal", "--", C_GRAY), ("vdW_V", "-", C_N2)):
    xs, ys, lo, hi, op = [], [], [], [], []
    for f in F_ALL:
        n2 = [x["E_coh"] for x in select(cs, m, "N2", 2.0, f, ALL_R)]
        ar = [x["E_coh"] for x in select(cs, m, "Ar", 2.0, f, ALL_R)]
        if len(n2) >= 3 and len(ar) >= 3:
            xs.append(f); ys.append(np.median(n2) / np.median(ar))
            lo.append(np.percentile(n2, 25) / np.percentile(ar, 75)); hi.append(np.percentile(n2, 75) / np.percentile(ar, 25)); op.append(min(len(n2), len(ar)) < NMIN or (m != "ideal" and (unstable("N2", f, len(n2), np.median(n2)) or unstable("Ar", f, len(ar), np.median(ar)))))
            rows.append(dict(gas="N2/Ar", f_kHz=f, model=m, ratio=ys[-1], open_marker=bool(op[-1]), ratio_lo=lo[-1], ratio_hi=hi[-1], n_N2=len(n2), n_Ar=len(ar)))
    if m == "vdW_V":
        r.fill_between(xs, lo, hi, color=C_N2, alpha=0.16, lw=0, zorder=2)
    r.plot(xs, ys, ls, color=c, lw=1.4 if m == "vdW_V" else 0.9, label="vdW, real density" if m == "vdW_V" else "ideal gas", zorder=3)
    if m == "vdW_V":
        for xx, yy, o in zip(xs, ys, op):
            r.plot([xx], [yy], "o", color=C_N2, ms=3.4, mfc="white" if o else C_N2, mew=0.9, zorder=4)
r.axhline(1, color="k", lw=0.5, zorder=0)
r.set_xscale("log"); r.set_yscale("log")
r.set_xlim(16, 350)
r.set_xticks([20, 50, 100, 300]); r.set_xticklabels(["20", "50", "100", "300"]); r.xaxis.set_minor_formatter(mt.NullFormatter())
r.set_xlabel("Frequency (kHz)"); r.set_ylabel("E$_{AC}$(N$_2$) / E$_{AC}$(Ar)")
r.text(0.97, 0.04, "P$_A$ = 2 atm", transform=r.transAxes, ha="right", va="bottom", fontsize=7.5)
logfmt(r)
r.legend(loc="upper left", handlelength=1.4, fontsize=6.8)
panel(r, "(b)", x=-0.22)
write_csv(rows, f"fig10b_v3_plotted{SUF}.csv")
save(fig, f"fig10b_vdw_v3{SUF}.png")
