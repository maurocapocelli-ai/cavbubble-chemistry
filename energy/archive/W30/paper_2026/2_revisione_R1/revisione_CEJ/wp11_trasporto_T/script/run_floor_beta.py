"""WP11: punto del pavimento (300 kHz, 2 atm, R0 6 um, y = 0.1) con beta ricalibrato sul rapporto 1.72 (frozen: centro della finestra di data/windows.csv, per ciascuna eos / T di valutazione).
Eseguire dopo analyze.py (serve data/windows.csv). Scrive data/floor_beta.jsonl. Stato chimico vdW: V e P (stesso beta = centro frozen-V)."""
import csv
import json
from concurrent.futures import ProcessPoolExecutor

from wp11_common import DATA, floor_job, run_job

if __name__ == "__main__":
    w = list(csv.DictReader(open(DATA / "windows.csv", encoding="utf-8")))
    jobs = []
    for eos, dens in (("ideal", "P"), ("vdw", "V")):
        for tm in ("ambient", "gas", "mean"):
            r = next(x for x in w if x["treat"] == "fz" and x["eos"] == eos and x["dens"] == dens and x["tmode"] == tm)
            j = floor_job(eos, tm)
            j["beta"] = round(float(r["centre"]), 4)
            j["case"] = f"floor_betacal_fz{j['beta']:g}"
            jobs.append(j)
    with ProcessPoolExecutor(max_workers=2) as ex, open(DATA / "floor_beta.jsonl", "w", encoding="utf-8") as fh:
        for r in ex.map(run_job, jobs):
            fh.write(json.dumps(r) + "\n")
            fh.flush()
            print(r["job"]["eos"], r["job"]["tmode"], r["job"]["beta"], r["ok"], round(r["cpu"]), r.get("error", ""), flush=True)
