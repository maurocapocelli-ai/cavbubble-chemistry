"""WP12: caricamento e unione dei dati del pavimento CO2->CO (ideale da WP3/WP3b, vdW da WP3b seed + pass 1 + candidati).
Ogni punto = (y, f, PA, R0). Fornisce funzioni per E_floor naive e per ciclo."""
import numpy as np

from wp17_common import KWH, M_CO2, OUT, W12, REV, WP3_DATA, finite_pos, read_csv

W3B = REV / "wp3b_pavimento_vdw" / "data"
PA_GRID = (1.2, 1.5, 2.0, 2.5, 3.2)
F_GRID = (20, 50, 100, 150, 200, 300, 500, 1000)
R_GRID = tuple(range(1, 11))
NAN = float("nan")


def key_of(r):
    return (round(float(r["y_CO2"]), 3), float(r["f_kHz"]), float(r["PA_atm"]), float(r["R0_um"]))


def fnum(x):
    return x if isinstance(x, float) else NAN


def E(W, n, Tc):
    if isinstance(W, float) and isinstance(n, float) and n > 0 and W > 0 and isinstance(Tc, float) and Tc > 400:
        return W / (n * M_CO2 * KWH)
    return NAN


def E_cyc_vdw(r, mode, d):
    """E_floor,cyc = (W5+W6+W7)/((n5+n6+n7) M); NaN se manca un dato."""
    Ws = [r.get(f"W{k}") for k in (5, 6, 7)]
    ns = [r.get(f"CO_{mode}_{d}_c{k}") for k in (5, 6, 7)]
    Tc = [r.get(f"Tc_{d}_c{k}") for k in (5, 6, 7)]
    if any(not isinstance(x, float) for x in Ws + ns) or any(not np.isfinite(x) for x in Ws + ns):
        return NAN
    n = sum(max(x, 0.0) for x in ns)
    Tm = max([t for t in Tc if isinstance(t, float)] or [0.0])
    if n <= 0 or Tm <= 400:
        return NAN
    return sum(Ws) / (n * M_CO2 * KWH)


def load_vdw():
    """vdW (stato V e P): seed wp3b, p1_floor, p1_fig10, cand_vdw (l'ultimo ha la precedenza)."""
    rows = {}
    srcs = [W12 / n for n in ("seed_wp3b.csv", "p1_floor.csv", "p1_fig10.csv", "cand_vdw.csv")] + [OUT / n for n in ("b3_rb_vdw.csv", "b3_rb_vdwP.csv", "b4_seed_vdw.csv", "b4_new_vdw.csv", "b6_new_vdw.csv")]
    for p in srcs:
        nm = p.name
        if not p.exists():
            continue
        for r in read_csv(p):
            if r.get("eos") != "vdw" or str(r.get("err", "")).startswith("ERR") or not isinstance(r.get("W_J"), float):
                continue
            k = (r["gas"], round(float(r["y_CO2"]), 3), float(r["f_kHz"]), float(r["PA_atm"]), float(r["R0_um"]))
            if k in rows:
                old = rows[k]
                for kk, vv in r.items():
                    if vv != "" and vv is not None:
                        old[kk] = vv
            else:
                rows[k] = dict(r)
            rows[k]["_src"] = nm
    return rows


def load_ideal():
    """Ideale: naive da WP3 floor_co2.csv (y 0.2) e floor_yscan.csv; per ciclo da WP3 refine.csv, wp3b key/grid/extra (eos ideal) e cand_ideal.csv."""
    out = {}

    def get(k):
        return out.setdefault(k, {})
    for nm in ("floor_co2.csv", "floor_yscan.csv"):
        if not (WP3_DATA / nm).exists():
            continue
        for r in read_csv(WP3_DATA / nm):
            if r.get("error") or not isinstance(r.get("W_J"), float):
                continue
            d = get(key_of(r))
            d.update(W_J=r["W_J"], CO_fz=fnum(r["CO_fz"]), CO_rb=fnum(r["CO_rb"]), Tc_K=fnum(r["Tc_K"]), Mach=r["max_Mach"], W_ratio=r["W_ratio"], Tmax_K=r["Tmax_K"])
    for r in read_csv(WP3_DATA / "refine.csv"):
        if r.get("error") or not isinstance(r.get("W5"), float) or not r["gas"].startswith("ArCO2"):
            continue
        d = get(key_of(r))
        Ws = [r["W5"], r["W6"], r["W7"]]
        for m, tg in (("fz", "fz"), ("rb", "rb")):
            ns = [r.get(f"n_{m}{k}") for k in (5, 6, 7)]
            Tm = max(fnum(r.get(f"Tc{k}")) for k in (5, 6, 7))
            if all(isinstance(x, float) for x in ns) and sum(max(x, 0) for x in ns) > 0 and Tm > 400:
                d[f"E_cyc_{tg}"] = sum(Ws) / (sum(max(x, 0) for x in ns) * M_CO2 * KWH)
        d.setdefault("W_J", float(np.mean(Ws)))
        d.setdefault("Mach", r["max_Mach"])
        d["W_ratio"] = max(Ws) / max(min(Ws), 1e-30)
    for src in [W3B / "key.csv", W3B / "grid.csv", W3B / "extra.csv", W12 / "cand_ideal.csv", OUT / "b3_rb_ideal.csv", OUT / "b4_seed_ideal.csv", OUT / "b4_new_ideal.csv", OUT / "b6_new_ideal.csv"]:
        if not src.exists():
            continue
        for r in read_csv(src):
            if r.get("eos") != "ideal" or not r["gas"].startswith("ArCO2") or not isinstance(r.get("W_J"), float):
                continue
            d = get(key_of(r))
            for m in ("fz", "rb"):
                e = E_cyc_vdw(r, m, "P")
                if np.isfinite(e):
                    d[f"E_cyc_{m}"] = e
            d.setdefault("W_J", r["W_J"])
            d.setdefault("Mach", r["max_Mach"])
            d["packing_ideal"] = r.get("packing_max")
            d.setdefault("W_ratio", r["W_ratio"])
    return out
