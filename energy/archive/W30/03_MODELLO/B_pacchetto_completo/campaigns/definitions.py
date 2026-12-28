"""Definizione delle campagne di simulazione del manoscritto (stessi casi, stessi identificativi delle simulazioni MATLAB di riferimento).
Ogni caso e' un dict: id, comp [Ar,N2,H2O,CO2], R0 (m), kind ('ac' acustico, 'hc2' codice originale, 'hc3' profilo parametrico) e i parametri del forzante."""
import numpy as np

from cavbubble.properties import acoustic_amplitude_from_intensity as pa_I
from cavbubble.properties import vapour_pressure

PA_HENGLEIN = 3.22e5 / 101325.0
P_ANTOINE_300 = 133.322 * 10 ** (8.07131 - 1730.63 / (233.426 + (300.0 - 273.15)))


def _id(s):
    return s.replace(".", "p")


def mix(y, carrier="Ar"):
    """[Ar, N2, H2O, CO2]: carrier Ar -> [1-y-1e-4, 1e-4, 0, y]; carrier N2 -> [1e-4, 1-y-1e-4, 0, y]."""
    y = min(y, 0.9999)
    return [max(1 - y - 1e-4, 0), 1e-4, 0.0, y] if carrier == "Ar" else [1e-4, max(1 - y - 1e-4, 0), 0.0, y]


def _ac(id_, comp, f, PA, R0_um, Tl=300.0, Pv=None, beta=1.0, **kw):
    return dict(id=id_, kind="ac", comp=comp, f=f, PA=PA, R0=R0_um * 1e-6, Tl=Tl, Pv=Pv, beta=beta, **kw)


# ---------------------------------------------------------------- mappe acustiche (Tl = 300 K, Pv del modello originale)
def ac():
    regs = {"Ar_y0p2": [0.7999, 0.0001, 0, 0.2], "N2_y0p2": [0.0001, 0.7999, 0, 0.2], "Ar_y0p9": [0.0999, 0.0001, 0, 0.9],
            "N2_y0p9": [0.0001, 0.0999, 0, 0.9], "CO2rich_y0p9": [0.05, 0.05, 0, 0.9]}
    out = [_ac(_id(f"{k}_f{f:g}_PA{pa:g}_R4p5"), c, f, pa, 4.5) for k, c in regs.items() for f in (20, 26.5, 30, 40, 50, 60, 80, 100, 150, 200, 250, 300) for pa in (1.2, 1.5, 2.0, 2.5, 3.2)]
    out += [_ac("Authier_1a_f20_PA1p03_R29p7", [0.9779, 0.0001, 0.022, 0], 20, 1.03, 29.7), _ac("Authier_1b_f20_PA1p03_R29p7", [0.9579, 0.0001, 0.022, 0.020], 20, 1.03, 29.7),
            _ac("Authier_2a_f300_PA3p198_R5", [0.9819, 0.0001, 0.018, 0], 300, 3.198, 5.0), _ac("Authier_2b_f300_PA3p198_R5", [0.9619, 0.0001, 0.018, 0.020], 300, 3.198, 5.0)]
    return out


def rad():
    regs = {"Ar_y0": [0.9999, 0.0001, 0, 0], "Ar_y0p2": [0.7999, 0.0001, 0, 0.2]}
    rs = [0.75, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 18, 20, 25]
    return [_ac(_id(f"{k}_f{f:g}_R{r:g}_PA1p2"), c, f, 1.2, r) for k, c in regs.items() for f in (15, 26.5, 60, 100) for r in rs]


# ---------------------------------------------------------------- idrodinamica
def hc2():
    regs = {"Ar_y0p2": [0.7999, 0.0001, 0, 0.2], "N2_y0p2": [0.0001, 0.7999, 0, 0.2], "CO2rich_y0p9": [0.05, 0.05, 0, 0.9], "Ar_y0": [0.9999, 0.0001, 0, 0]}
    return [dict(id=_id(f"HC2_{k}_R{r:g}"), kind="hc2", comp=c, R0=r * 1e-6, Tl=300.0) for k, c in regs.items() for r in (1, 2, 3, 5, 7, 10, 15, 20, 30, 50, 70, 100)]


def _hc3(id_, comp, R0_um, P_in, u_th=29.12, tau_ms=1.6, uFl=2.55):
    return dict(id=_id(id_), kind="hc3", comp=comp, R0=R0_um * 1e-6, Tl=300.0, P_in=P_in, u_th=u_th, tau_ms=tau_ms, uFl=uFl)


def hc3():
    gases = {"Ar_y0p2": [0.7999, 0.0001, 0, 0.2], "N2_y0p2": [0.0001, 0.7999, 0, 0.2], "CO2rich_y0p9": [0.05, 0.05, 0, 0.9]}
    out = [_hc3(f"HC3_{k}_R{r:g}_Pin{pin / 1e5:g}", c, r, pin) for k, c in gases.items() for r in (3, 5, 7, 10, 15, 20, 30, 50, 70, 100) for pin in (1.01325e5, 3e5, 5e5)]
    for k in ("Ar_y0p2", "N2_y0p2"):
        for uth in (15, 29.12, 45):
            for tau in (0.5, 1.6, 4):
                for tu in (0, 0.0875, 0.2):
                    out.append(_hc3(f"HC3dev_{k}_R20_u{uth:g}_tau{tau:g}_Tu{tu:g}", gases[k], 20, 3e5, u_th=uth, tau_ms=tau, uFl=tu * uth))
    return out


def hc4():
    tus = [0.0005, 0.001, 0.0015, 0.0025, 0.003, 0.0035, 0.004, 0.0045, 0.005, 0.0055, 0.006, 0.0065, 0.007, 0.0075, 0.008, 0.009, 0.01, 0.015, 0.02, 0.03, 0.04, 0.06, 0.1, 0.2]
    return [_hc3(f"HC4_Ar_y0p2_R{r:g}_Tu{tu:g}", [0.7999, 0.0001, 0, 0.2], r, 3e5, uFl=tu * 29.12) for r in (5, 10, 20) for tu in tus]


# ---------------------------------------------------------------- suite di validazione V1-V10 (Tl: Antoine anche a 300 K)
def _v(id_, comp, f, PA, R0_um, Tl=293.15, beta=1.0):
    return _ac(_id(id_), comp, f, PA, R0_um, Tl=Tl, Pv=(P_ANTOINE_300 if abs(Tl - 300) < 1e-9 else None), beta=beta)


YLIST = [0, 0.005, 0.01, 0.02, 0.03, 0.05, 0.07, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0]


def val(group):
    out = []
    ar = [0.9999, 1e-4, 0, 0]
    if group == "V1":
        out = [_v(f"V1_R{R0:g}_y{y:g}_f300_PA3p18", mix(y), 300, PA_HENGLEIN, R0) for R0 in (1, 5) for y in YLIST]
    elif group == "V2":
        out = [_v(f"V2_PA{PA:g}_y{y:g}_f200_R5", mix(y), 200, PA, 5, Tl=278.15) for PA in (2.0, 3.2) for y in YLIST]
    elif group == "V3":
        gg = {"Ar": [0.9999, 1e-4, 0, 0], "N2": [1e-4, 0.9999, 0, 0], "CO2": [0, 1e-4, 0, 0.9999]}
        out = [_v(f"V3_{k}_f{f:g}_PA{pa:g}_R4p5", c, f, pa, 4.5) for k, c in gg.items() for f in (47, 248) for pa in (1.2, 2.0)]
    elif group == "V4":
        gg = {"Ar": [0.9999, 1e-4, 0, 0], "N2": [1e-4, 0.9999, 0, 0]}
        for k, c in gg.items():
            for f, R in ((20, 20), (210, 5), (326, 3), (488, 2.7)):
                out.append(_v(f"V4_{k}_f{f:g}_R{R:g}_I0p48", c, f, pa_I(0.48), R))
            for I in (0.333, 0.403):
                out.append(_v(f"V4_{k}_f20_R20_I{I:g}", c, 20, pa_I(I), 20))
    elif group == "V5":
        rs = [0.5, 0.8, 1, 1.25, 1.5, 1.75, 2, 2.25, 2.5, 3, 3.5, 4, 4.5, 5, 5.5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 18, 20, 25]
        out = [_v(f"V5_f{f:g}_R{R:g}_PA1p727", ar, f, 1.727, R) for f in (140, 355, 1000) for R in rs]
    elif group == "V6":
        fr6 = [(20, 7.5), (140, 5), (213, 3.9), (355, 3.2), (515, 3.0), (647, 2.9), (1000, 2.0), (1100, 1.4)]
        out = [_v(f"V6_f{f:g}_I{I:g}_R{R:g}", ar, f, pa_I(I), R) for I in (0.5, 0.75, 1.0) for f, R in fr6]
    elif group == "V7":
        fr7 = [(20, 7.5), (213, 3.9), (515, 3.0), (1000, 2.0)]
        out = [_v(f"V7_f{f:g}_T{T:g}_R{R:g}", ar, f, pa_I(1.0), R, Tl=273.15 + T) for T in (20, 30, 40, 50) for f, R in fr7]
    elif group == "V8":
        out = [_v(f"V8_R{R:g}_y{y:g}_f300_PA3p18", mix(y), 300, PA_HENGLEIN, R) for R in (2, 3, 4, 6, 8, 10) for y in (0.01, 0.03, 0.06, 0.1, 0.15, 0.2, 0.3, 0.4, 0.6)]
    elif group == "V9":
        au = [("A1a", [0.9779, 1e-4, 0.022, 0], 20, 1.03, 29.7), ("A1b", [0.9579, 1e-4, 0.022, 0.020], 20, 1.03, 29.7),
              ("A2a", [0.9819, 1e-4, 0.018, 0], 300, 3.198, 5.0), ("A2b", [0.9619, 1e-4, 0.018, 0.020], 300, 3.198, 5.0)]
        for nm, c, f, pa, R in au:
            for dw in (0, 1000):
                out.append(_v(f"V9_{nm}_f{f:g}_dw{dw:g}", c, f, pa, R, Tl=300.0, beta=dw))
        for dw in (0, 0.1, 10, 1000):
            for y in (0.01, 0.05, 0.1, 0.2, 0.3, 0.5):
                out.append(_v(f"V9_H_y{y:g}_f300_dw{dw:g}", mix(y), 300, PA_HENGLEIN, 5, beta=dw))
        fr9 = [(20, 7.5), (140, 5), (213, 3.9), (355, 3.2), (515, 3.0), (647, 2.9), (1000, 2.0), (1100, 1.4)]
        out += [_v(f"V9_M16_f{f:g}_I{I:g}_R{R:g}_dw1000", ar, f, pa_I(I), R, beta=1000) for I in (0.5, 0.75, 1.0) for f, R in fr9]
    elif group == "V10":
        for f in (140, 355, 515, 647, 1000):
            for R0 in np.round(np.arange(0.8, 5.0 + 1e-9, 0.1), 1):
                if f >= 515 and R0 > 4.2:
                    continue
                out.append(_v(f"V10_f{f:g}_R{R0:.1f}", ar, f, pa_I(1.0), float(R0)))
        for f, R in ((20, 7.5), (213, 3.9), (1100, 1.4)):
            for fac in (0.90, 0.925, 0.95, 0.975, 1.0, 1.025, 1.05, 1.075, 1.10):
                out.append(_v(f"V10_f{f:g}_R{R * fac:.2f}", ar, f, pa_I(1.0), R * fac))
    else:
        raise ValueError(group)
    return out


# ---------------------------------------------------------------- insieme di riferimento (26.5 kHz, 1.2 atm, R0 = 4.5 um, Tl = 300 K)
def reference():
    out = []
    for y in (0, 1e-4, 5e-4, 1e-3, 5e-3, 1e-2, 5e-2, 0.2, 0.9):
        for carrier in ("Ar", "N2"):
            out.append(_ac(_id(f"{carrier}_y{y:g}_f26p5_R4p5_tol1e-08"), mix(y, carrier), 26.5, 1.2, 4.5))
    out.append(_ac("CO2_y0p9_f26p5_R4p5_tol1e-08", [0.05, 0.05, 0, 0.9], 26.5, 1.2, 4.5))
    for f in (15, 20, 40, 60, 80, 100):
        out.append(_ac(_id(f"Ar_y0p2_f{f:g}_R4p5_tol1e-08"), mix(0.2), f, 1.2, 4.5))
    # convergenza rispetto alla tolleranza (solo i tre casi di riferimento)
    for rt in (1e-5, 1e-6, 1e-7):
        tag = f"tol{rt:g}".replace("e-0", "e-0")
        out.append(_ac(f"Ar_y0p2_f26p5_R4p5_tol1e-0{int(-np.log10(rt))}", mix(0.2), 26.5, 1.2, 4.5, rtol=rt))
        out.append(_ac(f"N2_y0p2_f26p5_R4p5_tol1e-0{int(-np.log10(rt))}", mix(0.2, "N2"), 26.5, 1.2, 4.5, rtol=rt))
        out.append(_ac(f"CO2_y0p9_f26p5_R4p5_tol1e-0{int(-np.log10(rt))}", [0.05, 0.05, 0, 0.9], 26.5, 1.2, 4.5, rtol=rt))
    return out
