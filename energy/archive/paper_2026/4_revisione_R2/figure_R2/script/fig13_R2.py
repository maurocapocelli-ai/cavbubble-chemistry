"""Fig. 13 R2 (commenti 3 e 5 di R2): come la Fig. 13 della R1 (W30 figure_R1/final/script/fig15_final_v4.py, grafica invariata), con:
(1) fasce del pavimento con il gas di van der Waals (chimica dalla densita' reale), come chiesto;
(2) barre blu (gas ideale come nella R1: sotto 100 kHz i collassi di 2 atm sono supersonici e densi, phi > 0.8, e il rebound vdW diventa erratico) dal frozen
    (beta = 1) a rebound e cinetica accoppiata ai loro beta calibrati (estremi delle finestre ideali: rebound 0.45-0.62, accoppiata 0.45-0.73),
    stessi casi della R1, ricalcolati con lo stesso codice e le stesse definizioni di Tab. 5 / Tab. S8 (calcoli/c3_beta_calibrato: results_fig13.jsonl, results_main.jsonl);
(3) fasce del modello: pavimento frozen vdW (minimo 19.5 e bordo alto della fascia piatta 100-500 kHz, W30 wp17 floor_by_frequency_vdw.csv) e pavimento con la
    cinetica accoppiata al beta calibrato (minimo su tutte le condizioni calcolate, agli estremi della finestra); per H2 frozen vdW 261-417 (Tab. S8 R1).
Misure (Henglein, Kerboua) da energy_matched.csv come nella R1."""
import json
import math
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.colors import to_rgb
from fs_r2 import *  # noqa: F401,F403
import beta_win as BW
import ccu_chain as CC  # noqa: E402
BEST = 3.1e6 / 3.6e6 + CC.COMP_PRACT[0] + CC.H2_PER_CO2 * CC.H2_PRACT[0] + CC.RWGS_H   # migliore tecnologia dimostrata: rigenerazione 3.1 MJ/kg (Benquet et al., TCM)

M_CO2, M_H2 = 44.01e-3, 2.016e-3
MEA_LO, MEA_HI = BEST, CC.PRACT_HI
EM = read_csv(DATA_OLD / "energy_matched.csv")


def em(cond, prod, treat=None, treat_start=None):
    return [r for r in EM if r["cond"] == cond and r["product"] == prod and (treat is None or r["treat"] == treat)
            and (treat_start is None or r["treat"].startswith(treat_start))]


def eps_M(f_kHz):
    F_ = np.array([20.0, 200.0, 500.0, 800.0]); E_ = np.array([13.755e-3, 19.157e-6, 2.681e-6, 1.565e-6])
    return float(np.exp(np.interp(np.log(f_kHz), np.log(F_), np.log(E_))))


EPS_JIANG20 = 8.753e-3
EOS = "ideal"                       # barre; i pavimenti usano EOS_FL
EOS_FL = "vdw"
DK = "P"
F13 = {}
for ln in open(CALC / "c3_beta_calibrato" / "data" / "results_fig13.jsonl", encoding="utf-8"):
    x = json.loads(ln); t, bb = x["tag"].rsplit("|b", 1); F13.setdefault(float(bb), {})[t] = x
BETAS13 = sorted(F13)
RM = BW.A.rows                       # gruppi a-d (main, grid, yvar), beta = 0.35-1 (1 da W30 wp23)


def rows_of(tag):
    return F13 if tag.startswith("f|") else RM


def yields(tag):
    """frozen (beta = 1) e gli estremi delle finestre di rebound e accoppiata; W del ciclo e Mw."""
    S = rows_of(tag); bs = BETAS13 if S is F13 else BW.A.BETAS
    fz = S[1.0][tag]["n_fz_" + DK]
    rb = BW.window(lambda b: S[b][tag]["n_rb_" + DK], EOS, "rb", bs)[1:]
    cp = BW.window(lambda b: S[b][tag]["fr_n"] if S[b][tag].get("fr_ok") else float("nan"), EOS, "c1", bs)[1:]
    return fz, list(rb), list(cp), S[1.0][tag]["W_J"]


OUT = []


def bar(tag, f, Mw, eps_list, label):
    fz, rb, cp, Wj = yields(tag)
    E = [e / (n * Mw * KWH) for e in eps_list for n in [fz] + rb + cp]
    cap = Wj / (fz * Mw * KWH)
    OUT.append(dict(case=label, tag=tag, f_kHz=f, E_frozen=min(e / (fz * Mw * KWH) for e in eps_list), E_lo=min(E), E_hi=max(E), E_cap=cap,
                    rebound_lo_hi="%.3g-%.3g" % tuple(sorted(e / (n * Mw * KWH) for n in rb for e in eps_list[:1])),
                    coupled_lo_hi="%.3g-%.3g" % tuple(sorted(e / (n * Mw * KWH) for n in cp for e in eps_list[:1]))))
    return min(E), max(E), cap


# pavimenti
_vdwf = read_csv(REV / "wp17_vdw_esteso" / "data" / "floor_by_frequency_vdw.csv")
F_CO_FZ_MIN = min(num(r["E_cyc_fz_V"]) for r in _vdwf)
F_CO_FZ_HI = max(num(r["E_cyc_fz_V"]) for r in _vdwf if 100 <= num(r["f_kHz"]) <= 500)


def cpl_min(prod):
    def f(b):
        v = [x["E_cpl_fresh"] for t, x in RM[b].items() if x.get("eos") == EOS_FL and x.get("product") == prod and not t.startswith("d|")
             and isinstance(x.get("E_cpl_fresh"), float) and math.isfinite(x["E_cpl_fresh"])]
        return min(v)
    w = BW.window(f, EOS_FL, "c1")
    return min(w[1:]), max(w[1:])


F_CO_CP_LO, F_CO_CP_HI = cpl_min("CO")
F_H2_FZ_LO, F_H2_FZ_HI = 261.0, 417.0          # Tab. S8 R1, van der Waals: tutti i casi / solo periodici
F_H2_CP_LO, F_H2_CP_HI = cpl_min("H2")
print("pavimenti vdW: CO2 frozen %.1f-%.1f, accoppiata %.0f-%.0f; H2 frozen %.0f-%.0f, accoppiata %.0f-%.0f" % (F_CO_FZ_MIN, F_CO_FZ_HI, F_CO_CP_LO, F_CO_CP_HI,
      F_H2_FZ_LO, F_H2_FZ_HI, F_H2_CP_LO, F_H2_CP_HI))
C_THIS, C_DENS = C_AR, C_GRAY


def tint(c, f):
    return tuple((1 - f) * a + f for a in to_rgb(c))


plt.rcParams["hatch.linewidth"] = 0.6
ST_FZ = dict(fc=tint(C_N2, 0.7), ec=C_N2, hatch="//////", lw=0)              # floor frozen: rosso tratteggiato
ST_RB = dict(fc=tint(C_N2, 0.9), ec=tint(C_N2, 0.35), hatch="\\\\\\\\", lw=0)  # floor rebound: rosso piu' chiaro, tratteggio opposto
ST_CH = dict(fc="#8C8C8C", ec="none", alpha=0.55, lw=0)                      # catena CCU / elettrolisi: grigio

fig, ax = plt.subplots(1, 2, figsize=(W2, 3.15), gridspec_kw={"wspace": 0.27})
# ------------------------------------------------ (a)
a = ax[0]
fk = [20, 26.5, 30, 40, 50, 60, 80, 100, 150, 200, 250, 300]
bb_ = np.array([bar(f"f|{EOS}|{k:g}|2.0|4.5|y0.2", k, M_CO2, [eps_M(k)], "curve 2 atm, 4.5 um") for k in fk])
eM_lo, eM_hi, cap_lo = bb_[:, 0], bb_[:, 1], bb_[:, 2]
a.fill_between(fk, cap_lo, eM_hi, color=C_DENS, alpha=0.2, lw=0)
a.fill_between(fk, eM_lo, eM_hi, color=C_THIS, alpha=0.3, lw=0)
a.plot(fk, np.sqrt(eM_lo * eM_hi), "-", color=C_THIS, lw=1.3)
lo_h, hi_h, cap_h = bar(f"b|{EOS}|300|3.18|5|CO", 300, M_CO2, [eps_M(300)], "Henglein CO")
Eh = [lo_h, hi_h]
a.plot([300, 300], [min(Eh), max(Eh)], "-", color=C_THIS, lw=1.8, solid_capstyle="butt")
a.plot([300], [np.sqrt(min(Eh) * max(Eh))], "o", color=C_THIS, ms=4.2)
a.plot([300, 300], [cap_h, hi_h], "-", color=C_DENS, lw=1.8, alpha=0.4, solid_capstyle="butt")
ms_ = [num(r["E"]) for r in em("Henglein 300 kHz", "CO2->CO", treat_start="measured")]
a.plot([300, 300], [min(ms_), max(ms_)], "-", color=C_BLK, lw=0.8)
a.plot([300], [np.sqrt(min(ms_) * max(ms_))], "s", mfc="white", color=C_BLK, ms=4.6, mew=1.0)
a.axhspan(F_CO_FZ_MIN, F_CO_FZ_HI, **ST_FZ)
a.axhspan(F_CO_CP_LO, F_CO_CP_HI, **ST_RB)
a.axhspan(MEA_LO, MEA_HI, **ST_CH)
a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(15, 450); a.set_ylim(0.7, 3e10)
a.set_xticks([20, 50, 100, 300]); a.set_xticklabels(["20", "50", "100", "300"]); a.xaxis.set_minor_formatter(mt.NullFormatter())
a.set_xlabel("Frequency (kHz)"); a.set_ylabel("E$_{AC}$ (kWh kg$^{-1}$ of CO$_2$)")
logticks(a, "y", step=2)
panel(a, "(a)")
a.text(52, 3e9, "line: R$_0$ = 4.5 µm, 2 atm", fontsize=6.5, color=C_THIS, ha="left", va="center")
a.annotate("R$_0$ = 5 µm,\n3.2 atm", xy=(300, np.sqrt(min(Eh) * max(Eh))), xytext=(165, 2.2e3), fontsize=6.5, color=C_THIS, ha="center", va="center", linespacing=1.1,
           arrowprops=dict(arrowstyle="-", color=C_THIS, lw=0.5, shrinkA=1, shrinkB=3))

# ------------------------------------------------ (b)
b = ax[1]


PTS = []


def band(f0, lo, hi, cap_lo_):
    PTS.append((f0, lo, hi))
    b.plot([f0] * 2, [cap_lo_, hi], "-", color=C_DENS, lw=4.0, alpha=0.25, solid_capstyle="butt")
    b.plot([f0] * 2, [lo, hi], "-", color=C_THIS, lw=1.8, solid_capstyle="butt")
    b.plot([f0], [np.sqrt(lo * hi)], "o", color=C_THIS, ms=4.2)


for tag, f0, dx, lab in ((f"c|{EOS}|140|1.727|14|H2", 140, 1.0, "optimum radius 140 kHz"), (f"f|{EOS}|355|1.727|5|H2", 355, 1.0, "optimum radius 355 kHz"),
                         (f"b|{EOS}|300|3.18|5|H2", 300, 0.9, "Henglein H2")):
    lo_, hi_, cap_ = bar(tag, f0, M_H2, [eps_M(f0)], lab)
    band(f0 * dx, lo_, hi_, cap_)
lo_, hi_, cap_ = bar(f"f|{EOS}|20|5.618|20|H2", 20, M_H2, [13.755e-3, EPS_JIANG20], "Kerboua 20 kHz")
band(20 / 1.15, lo_, hi_, cap_)
m = [num(r["E"]) for r in em("Henglein 300 kHz", "H2", treat_start="measured")]
b.plot([330] * 2, [min(m), max(m)], "-", color=C_BLK, lw=0.8)
b.plot([330], [np.sqrt(min(m) * max(m))], "s", mfc="white", color=C_BLK, ms=4.6, mew=1.0)
for fk_ in (20, 488):
    for tr, mk, ms2, ddx in (("measured (acoustic)", "D", 4.4, 1.0), ("measured (electric)", "v", 4.4, 1.15 if fk_ == 20 else 1.0)):
        e = num(em(f"Kerboua {fk_} kHz", "H2", treat=tr)[0]["E"])
        xx = fk_ * ddx
        b.plot([xx], [e], mk, mfc="white", color=C_BLK, ms=ms2, mew=1.0)
# interpolazione (log f, log E) fra i punti blu pieni, solo fra il primo e l'ultimo, con fascia min-max come in (a)
PTS.sort(); pf = np.log([q[0] for q in PTS]); xi = np.linspace(pf[0], pf[-1], 200)
lo_i = np.exp(np.interp(xi, pf, np.log([q[1] for q in PTS]))); hi_i = np.exp(np.interp(xi, pf, np.log([q[2] for q in PTS])))
b.fill_between(np.exp(xi), lo_i, hi_i, color=C_THIS, alpha=0.3, lw=0, zorder=1.5)
b.plot(np.exp(xi), np.sqrt(lo_i * hi_i), "-", color=C_THIS, lw=1.3, zorder=1.6)
b.axhspan(F_H2_CP_LO, F_H2_CP_HI, **ST_RB)
b.axhspan(F_H2_FZ_LO, F_H2_FZ_HI, **ST_FZ)
b.axhspan(50, 83, **ST_CH)
b.set_xscale("log"); b.set_yscale("log"); b.set_xlim(15, 600); b.set_ylim(1, 3e10)
b.set_xticks([20, 50, 100, 300]); b.set_xticklabels(["20", "50", "100", "300"]); b.xaxis.set_minor_formatter(mt.NullFormatter())
b.set_xlabel("Frequency (kHz)"); b.set_ylabel("E$_{AC}$ for H$_2$ (kWh kg$^{-1}$ of H$_2$)")
logticks(b, "y", step=2)
panel(b, "(b)")
b.text(16.2, 3.0e7, "20 µm,"+chr(10)+"5.6 atm", fontsize=6.5, color=C_THIS, ha="left", va="center", linespacing=1.1)
for x_, t_ in ((140, "14 µm, 1.7 atm"), (270, "5 µm, 3.2 atm"), (355, "5 µm, 1.7 atm")):
    b.text(x_, 1.2e7, t_, rotation=90, fontsize=6.5, color=C_THIS, ha="center", va="bottom")

handles = [Line2D([], [], color=C_THIS, marker="o", lw=1.3, ms=4, label="this work, matched frequency (line: interpolation)"),
           Patch(facecolor=C_DENS, alpha=0.3, label="bubble density: power cap to Merouani et al."),
           Patch(**ST_FZ, label="model floor, frozen: (a) %.0f–%.0f, (b) %.1f×10$^2$–%.1f×10$^2$" % (F_CO_FZ_MIN, F_CO_FZ_HI, F_H2_FZ_LO / 100, F_H2_FZ_HI / 100)),
           Patch(**ST_RB, label="model floor, coupled kinetics: (a) %.0f–%.0f, (b) %.1f×10$^2$–%.1f×10$^2$" % (F_CO_CP_LO, F_CO_CP_HI, F_H2_CP_LO / 100, F_H2_CP_HI / 100)),
           Patch(**ST_CH, label="(a) integrated CCU chain, 3.5–5.3; (b) water electrolysis, 50–83"),
           Line2D([], [], color=C_BLK, marker="s", mfc="white", ls="none", ms=4.6, mew=1.0, label="Henglein"),
           Line2D([], [], color=C_BLK, marker="D", mfc="white", ls="none", ms=4.4, mew=1.0, label="Kerboua et al., acoustic energy"),
           Line2D([], [], color=C_BLK, marker="v", mfc="white", ls="none", ms=4.4, mew=1.0, label="Kerboua et al., electric energy")]
fig.legend(handles=handles, loc="upper center", ncol=2, bbox_to_anchor=(0.5, 0.0), handlelength=1.8, columnspacing=1.8, borderaxespad=0)
import csv
with open(DATA_R2 / "fig13_R2_data.csv", "w", newline="", encoding="utf-8") as fh:
    wr = csv.DictWriter(fh, fieldnames=list(OUT[0])); wr.writeheader(); wr.writerows(OUT)
for r in OUT:
    print("%-24s %6g kHz  frozen %.3g  bar %.3g-%.3g  rebound %s  coupled %s  cap %.3g" % (r["case"], r["f_kHz"], r["E_frozen"], r["E_lo"], r["E_hi"], r["rebound_lo_hi"], r["coupled_lo_hi"], r["E_cap"]))
save(fig, "Fig13_R2.png")
