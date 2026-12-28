"""WP18b: nuovi nuclei (R0 = 2, 2.5, 3.5, 4.5, 5.5, 7, 9, 12 um) per stabilizzare Fig. 9b e Fig. 10b.
Stessa funzione `simulate`/`run_jobs` di wp12_common (copia wp18b_common.py), 8 cicli, W medio cicli 5-7, resa frozen naive (V e P per vdW; P per ideale), niente per ciclo/rebound.
Blocchi (ognuno: vdW poi ideale; 2 processi, ripartenza automatica):
  A: Ar-CO2 y = 0.2, 1.2 atm, f = 20,26.5,30,40,50,60,80,100,150,200,300 kHz
  B: N2-CO2 y = 0.2, 2 atm, f = 12 frequenze (20 ... 300)
  C: Ar-CO2 y = 0.2, 2 atm, f = 12 frequenze (20 ... 300)
I punti vdW gia' calcolati in WP12 (p1_fig10, p1_floor, seed_wp3b, cand_vdw: stesso tag) non si ripetono; l'ideale ai 6 raggi vecchi viene da pop_map.csv (WP3).
Uso: python run_new.py [A B C] [--list]"""
import csv
import sys

from wp18b_common import OUT, REV, ar_co2, run_jobs

NEW_R = (2, 2.5, 3.5, 4.5, 5.5, 7, 9, 12)
OLD_R = (3, 4, 5, 6, 8, 10)
F_A = (20, 26.5, 30, 40, 50, 60, 80, 100, 150, 200, 300)
F_BC = (20, 26.5, 30, 40, 50, 60, 80, 100, 150, 200, 250, 300)
GASES = {"Ar": ("ArCO2_y0.2", ar_co2(0.2)), "N2": ("N2CO2_y0.2", [1e-4, 0.7999, 0.0, 0.2])}


def J(eos, gas, R0, f, PA):
    g, comp = GASES[gas]
    return dict(tag=f"{eos}|{g}|{f:g}|{PA:g}|{R0:g}|300", label="p18b", eos=eos, gas=g, comp=comp, R0_um=R0, f_kHz=f, PA_atm=PA, T=300.0,
                modes=(("frozen", "fz"),), rb_naive_V=False, cyc=False)


def blocks():
    return {"A": [("Ar", f, 1.2) for f in F_A], "B": [("N2", f, 2.0) for f in F_BC], "C": [("Ar", f, 2.0) for f in F_BC]}


def existing_vdw_tags():
    W12 = REV / "wp12_mappa_vdw" / "data"
    tags = set()
    for nm in ("p1_fig10.csv", "p1_floor.csv", "seed_wp3b.csv", "cand_vdw.csv"):
        for r in csv.DictReader(open(W12 / nm, encoding="utf-8")):
            if r["eos"] == "vdw" and not r.get("err", "").startswith("ERR") and r.get("W_J"):
                tags.add(r["tag"])
    return tags


def jobs_for(blk, have):
    out = []
    for eos in ("vdw", "ideal"):
        for gas, f, pa in blocks()[blk]:
            for R in NEW_R + (OLD_R if eos == "vdw" else ()):
                j = J(eos, gas, R, f, pa)
                if eos == "vdw" and j["tag"] in have:
                    continue
                out.append(j)
    return out


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    have = existing_vdw_tags()
    todo = args or ["A", "B", "C"]
    for b in todo:
        js = jobs_for(b, have)
        nv = sum(1 for j in js if j["eos"] == "vdw")
        print(f"blocco {b}: {len(js)} job ({nv} vdW, {len(js) - nv} ideali)", flush=True)
    if "--list" in sys.argv:
        sys.exit()
    for b in todo:
        js = jobs_for(b, have)
        run_jobs([j for j in js if j["eos"] == "vdw"], OUT / f"new_{b}_vdw.csv", workers=2)
        run_jobs([j for j in js if j["eos"] == "ideal"], OUT / f"new_{b}_ideal.csv", workers=2)
