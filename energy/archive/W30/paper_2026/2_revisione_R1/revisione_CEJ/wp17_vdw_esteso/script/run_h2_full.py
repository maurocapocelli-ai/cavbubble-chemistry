"""WP17 blocco 1: pavimento H2 (Ar-H2O, y = 0) con vdW sulle 595 condizioni della griglia WP3 (floor_h2.csv); riusa i run vdW di WP12 (h2_vdw.csv) e WP3b (key/extra) e calcola i restanti.
Poi l'ideale per ciclo (stato P) sui punti dove manca (opzionale: `python run_h2_full.py ideal`). Frozen V e P (naive + per ciclo) e rebound naive V (+ per ciclo solo sui candidati, vedi run_h2_cand).
Uso: python run_h2_full.py [vdw|ideal]"""
import csv
import sys

from wp17_common import AR, KEYS, OUT, W12, W3B, WP3_DATA, read_csv, run_jobs


def grid():
    out = []
    for x in read_csv(WP3_DATA / "floor_h2.csv"):
        out.append((x["f_kHz"], x["PA_atm"], x["R0_um"]))
    return sorted(set(out), key=lambda t: (-t[0] if t[0] > 20 else 0, t[1], t[2]))   # 20 kHz per ultimo (lento)


def tag(eos, f, pa, R):
    return f"{eos}|ArH2O_y0|{f:g}|{pa:g}|{R:g}|300"


def seed_rows(eos):
    rows = {}
    for p in (W12 / "h2_vdw.csv", W3B / "key.csv", W3B / "extra.csv", W12 / "cand_ideal.csv", W12 / "cand_vdw.csv"):
        if not p.exists():
            continue
        for r in csv.DictReader(open(p, encoding="utf-8")):
            if r["eos"] == eos and r["gas"] == "ArH2O_y0" and r["T_liquid"] == "300.0" and not r["err"].startswith("ERR") and r["W_J"] not in ("", None):
                old = rows.get(r["tag"], {})
                old.update({k: v for k, v in r.items() if v != ""})
                rows[r["tag"]] = old
    return rows


def jobs(eos, part="all"):
    return [dict(tag=tag(eos, f, pa, R), label="h2full", eos=eos, gas="ArH2O_y0", comp=AR, R0_um=R, f_kHz=f, PA_atm=pa, T=300.0, modes=(("frozen", "fz"),), rb_naive_V=(eos == "vdw"), cyc=True)
            for f, pa, R in grid() if part == "all" or (part == "core") == (not (f == 20 and pa >= 2.0))]


if __name__ == "__main__":
    what = sys.argv[1:] or ["vdw"]
    part = "core" if "core" in what else ("extra" if "extra" in what else "all")   # core = 595 punti originali; extra = i 51 punti a 20 kHz, PA >= 2 atm
    for eos in [w for w in what if w in ("vdw", "ideal")]:
        sd = seed_rows(eos)
        p = OUT / f"h2_seed_{eos}.csv"
        with open(p, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=KEYS, extrasaction="ignore")
            w.writeheader()
            w.writerows(sd.values())
        js = jobs(eos, part)
        todo = [j for j in js if j["tag"] not in sd]
        print(f"{eos}: griglia {len(js)}, seed {len(sd)} (di cui in griglia {sum(j['tag'] in sd for j in js)}), da calcolare {len(todo)}", flush=True)
        run_jobs(todo, OUT / f"h2_new_{eos}.csv", workers=2)
