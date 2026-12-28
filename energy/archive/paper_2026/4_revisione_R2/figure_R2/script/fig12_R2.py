"""Fig. 12 R2 (commento 5 di R2): come la Fig. 12 della R1 (W30 figure_R1/final/script/fig14_final_v4.py, grafica invariata) ma con il gas di van der Waals
(chimica dalla densita' reale): curve e scenario dalla resa vdW della bolla di riferimento, fascia del pavimento dal minimo vdW (cicli 6-8, W30 wp23 gruppo a,
beta = 1) al pavimento vdW di questa bolla. Dati: W30 wp23_coupled_floor/data/results_main.jsonl e results_yvar2.jsonl."""
import json
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from fs_r2 import *  # noqa: F401,F403
import ccu_chain as CC  # noqa: E402
BEST = 3.1e6 / 3.6e6 + CC.COMP_PRACT[0] + CC.H2_PER_CO2 * CC.H2_PRACT[0] + CC.RWGS_H   # migliore tecnologia dimostrata: rigenerazione 3.1 MJ/kg (Benquet et al., TCM)
CURVES = {1: "#8DBFE3", 10: "#3A8CC8", 100: "#0A3F6E"}   # [v2] un solo blu in tre toni (Iac crescente = piu scuro); verde -> grigio per la catena CCU
ST_CH = dict(fc="#8C8C8C", ec="none", alpha=0.55, lw=0)

WP23 = W30REV / "wp23_coupled_floor" / "data"
R = {}
for fn in ("results_main.jsonl", "results_yvar2.jsonl"):
    for ln in open(WP23 / fn, encoding="utf-8"):
        x = json.loads(ln); R[x["tag"]] = x
ref = R["d|vdw|ref|Ar y0.2"]
Wj, n_fz, f_Hz = ref["W_J"], ref["n_fz_V"], 26.5e3
kg = n_fz * 44.0095e-3
floor_ref = Wj / (kg * KWH)
FLOOR_MIN = min(x["E_cyc_fz_V"] for t, x in R.items() if t.startswith("a|vdw|") and isinstance(x.get("E_cyc_fz_V"), float) and x["E_cyc_fz_V"] == x["E_cyc_fz_V"])
print("vdW: W = %.4g J, n = %.4g mol, floor bolla %.1f, minimo %.1f" % (Wj, n_fz, floor_ref, FLOOR_MIN))

fig, (sa, a) = plt.subplots(2, 1, figsize=(W1, 4.1), sharex=True, gridspec_kw={"height_ratios": [0.2, 1.0], "hspace": 0.03})
for iac, c in ((1, CURVES[1]), (10, CURVES[10]), (100, CURVES[100])):
    nbmax = iac / (Wj * f_Hz)
    nb = np.logspace(-4, np.log10(nbmax), 200)
    E = iac / (nb * f_Hz * kg * KWH)
    a.loglog(nb, E, color=c, lw=1.4)
    a.plot([nbmax], [E[-1]], "o", color=c, ms=3.2, mfc="white", mew=0.9, zorder=5)
a.axhspan(BEST, CC.PRACT_HI, **ST_CH)
a.axhspan(FLOOR_MIN, floor_ref, fc="none", ec=C_N2, hatch="//////", lw=0, alpha=0.8)
a.text(10 ** -4.1, floor_ref * 1.35, f"model floor (frozen, van der Waals), {FLOOR_MIN:.0f}–{floor_ref:.0f}", color=C_N2, fontsize=6.5, va="bottom", ha="left")
a.text(10 ** -4.1, BEST / 1.35, f"integrated CCU chain, {BEST:.1f}–{CC.PRACT_HI:.1f}", color="#555555", fontsize=6.5, va="top", ha="left")
E_SC = 10.0 / (3500.0 * f_Hz * kg * KWH)   # scenario: 10 W/mL, 3500 bolle/mL
a.plot([3500], [E_SC], "*", color=C_BLK, ms=6)
a.set_xlabel("Bubble density, n$_b$ (mL$^{-1}$)"); a.set_ylabel("E$_{AC}$ (kWh kg$^{-1}$ of CO$_2$), 26.5 kHz, 1.2 atm")
a.set_xlim(10 ** -4.3, 10 ** 6.3); a.set_ylim(0.5, 1e11)
a.set_yticks([10.0 ** k for k in range(0, 12, 2)]); a.yaxis.set_major_formatter(mt.LogFormatterSciNotation(base=10)); a.yaxis.set_minor_locator(mt.LogLocator(base=10, subs=np.arange(2, 10), numticks=100)); a.yaxis.set_minor_formatter(mt.NullFormatter())
a.set_xticks([10.0 ** k for k in range(-4, 7, 2)]); a.xaxis.set_major_formatter(mt.LogFormatterSciNotation(base=10)); a.xaxis.set_minor_locator(mt.LogLocator(base=10, subs=np.arange(2, 10), numticks=100)); a.xaxis.set_minor_formatter(mt.NullFormatter())
h = [Line2D([], [], color=CURVES[1], lw=1.4), Line2D([], [], color=CURVES[10], lw=1.4), Line2D([], [], color=CURVES[100], lw=1.4),
     Line2D([], [], color=C_BLK, marker="o", mfc="white", ms=3.2, mew=0.9, ls="none"), Line2D([], [], color=C_BLK, marker="*", ms=6, ls="none")]
l = ["I$_{ac}$ = 1 W mL$^{-1}$", "I$_{ac}$ = 10 W mL$^{-1}$", "I$_{ac}$ = 100 W mL$^{-1}$", "n$_{b,max}$ = I$_{ac}$/(W f)", f"scenario of this work, E$_{{AC}}$ = {E_SC:.0f}"]
lg = a.legend(h, l, loc="upper right", handlelength=1.6, borderaxespad=0.3)

for lo, hi, lab, yy in ((3.6e-4, 0.08, "Merouani et al.", 2), (19, 5e5, "Kerboua et al.", 1), (30, 30, "Authier et al.", 0)):
    if lo == hi:
        sa.plot([lo], [yy], "o", color=C_N2, ms=3.2)
        sa.text(lo * 2.2, yy, lab, color=C_N2, va="center", ha="left")
    else:
        sa.plot([lo, hi], [yy, yy], "|-", color=C_N2, lw=1.3, ms=4.5)
        if lab.startswith("Merouani"):
            sa.text(hi * 2.2, yy, lab, color=C_N2, va="center", ha="left")
        else:
            sa.text(lo / 2.2, yy, lab, color=C_N2, va="center", ha="right")
sa.set_ylim(-0.7, 2.7); sa.set_yticks([])
sa.tick_params(axis="x", which="both", bottom=False, top=False, labelbottom=False)
for s_ in ("top", "right", "left", "bottom"):
    sa.spines[s_].set_visible(False)
sa.text(0.0, 1.02, "published bubble densities", transform=sa.transAxes, va="bottom", ha="left", fontsize=7, color=C_BLK)
print("scenario E_AC = %.0f" % E_SC)
save(fig, "Fig12_R2.png")
