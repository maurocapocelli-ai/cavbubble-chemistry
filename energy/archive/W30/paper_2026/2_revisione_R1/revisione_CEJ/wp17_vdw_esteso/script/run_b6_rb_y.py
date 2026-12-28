"""WP17 blocco 6 (extra, non richiesto): il blocco 4 mostra che a y = 0.05-0.1 il rebound per ciclo e' piu' basso che a y = 0.2 (tra i 12 punti scelti per il frozen). Qui si cercano i punti migliori per il REBOUND:
i 12 migliori rebound per ciclo vdW V (mappa completa, y = 0.2) e gli 8 migliori ideali, con y = 0.05 e 0.1; ideale (P) e vdW (V e P), frozen e rebound per ciclo. Run gia' presenti (WP12, blocco 4) non ripetuti.
Uso: python run_b6_rb_y.py   (analisi: analyze_b6.py)"""
import csv

import numpy as np

from run_b4_y import J
from wp17_common import KEYS, OUT, W12, read_csv, run_jobs


def fin(x):
    return isinstance(x, float) and np.isfinite(x)


def points():
    from analyze_floor import build
    m = build()[0]                                         # mappa ricostruita con i dati dei blocchi 3 (vdW e ideale)
    a = sorted([r for r in m if fin(r["E_cyc_rb_V"])], key=lambda r: r["E_cyc_rb_V"])[:12]
    b = sorted([r for r in m if fin(r["E_cyc_rb_i"])], key=lambda r: r["E_cyc_rb_i"])[:8]
    out = []
    for r in a + b:
        k = (r["f_kHz"], r["PA_atm"], r["R0_um"])
        if k not in out:
            out.append(k)
    return out


if __name__ == "__main__":
    have = set()
    for p in (W12 / "cand_vdw.csv", W12 / "cand_ideal.csv", OUT / "b4_seed_vdw.csv", OUT / "b4_seed_ideal.csv", OUT / "b4_new_vdw.csv", OUT / "b4_new_ideal.csv"):
        if p.exists():
            have |= {r["tag"] for r in csv.DictReader(open(p, encoding="utf-8")) if not r["err"].startswith("ERR")}
    pts = points()
    print(f"{len(pts)} punti", flush=True)
    for eos in ("vdw", "ideal"):
        js = [J(eos, y, f, pa, R) for y in (0.1, 0.05) for f, pa, R in pts]
        js = [j for j in js if j["tag"] not in have]
        print(eos, "da calcolare", len(js), flush=True)
        run_jobs(js, OUT / f"b6_new_{eos}.csv", workers=2)
