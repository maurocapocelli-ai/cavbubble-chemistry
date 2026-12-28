"""WP18b blocchi extra (non richiesti esplicitamente; eseguiti dopo A, B, C):
  D: Ar-CO2 y = 0.2, celle della mappa di Fig. 10a vicine al minimo (PA 1.5: 100,150,200,250 kHz; PA 2.5: 150,200,250,300; PA 3.2: 200,250,300) con gli stessi 8 nuovi raggi, per verificare se il minimo
     della mappa (69 kWh/kg vdW, 200 kHz, 2 atm) cambia con 14 raggi (la cella a 2 atm e' nel blocco C).
  E: 1.2 atm, Ar-CO2 y = 0.2, R0 = 15 e 20 um a f = 60,80,100,150,200,300 kHz: i nuclei grandi sono vicini alla risonanza a frequenza alta (R0 Minnaert ~ 3.3 m Hz / f)."""
import sys

from run_new import GASES, J, OLD_R, NEW_R, existing_vdw_tags
from wp18b_common import OUT, run_jobs

D_CELLS = [(1.5, f) for f in (100, 150, 200, 250)] + [(2.5, f) for f in (150, 200, 250, 300)] + [(3.2, f) for f in (200, 250, 300)]
E_F = (60, 80, 100, 150, 200, 300)
E_R = (15, 20)


def jobs(blk, have):
    out = []
    for eos in ("vdw", "ideal"):
        if blk == "D":
            lst = [(pa, f, R) for pa, f in D_CELLS for R in NEW_R + (OLD_R if eos == "vdw" else ())]
        else:
            lst = [(1.2, f, R) for f in E_F for R in E_R]
        for pa, f, R in lst:
            j = J(eos, "Ar", R, f, pa)
            if eos == "vdw" and j["tag"] in have:
                continue
            out.append(j)
    return out


if __name__ == "__main__":
    have = existing_vdw_tags()
    for b in ([a for a in sys.argv[1:] if not a.startswith("--")] or ["D", "E"]):
        js = jobs(b, have)
        print(f"blocco {b}: {len(js)} job ({sum(j['eos'] == 'vdw' for j in js)} vdW)", flush=True)
        if "--list" in sys.argv:
            continue
        run_jobs([j for j in js if j["eos"] == "vdw"], OUT / f"new_{b}_vdw.csv", workers=2)
        run_jobs([j for j in js if j["eos"] == "ideal"], OUT / f"new_{b}_ideal.csv", workers=2)
