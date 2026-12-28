"""WP11: esegue un gruppo di job (max 2 processi, scrittura incrementale JSONL, ripartenza automatica).
Uso: python run_all.py ref|hen|mer|floor [--betas 0.5,1,2] [--ys 0,0.05,...] [--eos ideal,vdw] [--tmodes ambient,gas,mean]"""
import argparse
import json
import time
from concurrent.futures import ProcessPoolExecutor

from wp11_common import DATA, REF, floor_job, hen_job, mer_job, ref_job, run_job


def key(j):
    return json.dumps({k: j[k] for k in ("kind", "case", "eos", "tmode")}, sort_keys=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("group")
    ap.add_argument("--betas", default="0.5,1,2")
    ap.add_argument("--ys", default="0,0.05,0.1,0.2,0.3,0.4")
    ap.add_argument("--eos", default="ideal,vdw")
    ap.add_argument("--tmodes", default="ambient,gas,mean")
    ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args()
    eoss, tms = a.eos.split(","), a.tmodes.split(",")
    jobs = []
    if a.group == "ref":
        jobs = [ref_job(c, e, t) for c in REF for e in eoss for t in tms]
    elif a.group == "hen":
        jobs = [hen_job(float(y), float(b), e, t) for t in tms for b in a.betas.split(",") for y in a.ys.split(",") for e in eoss]
    elif a.group == "mer":
        jobs = [mer_job(e, t) for e in eoss for t in tms]
    elif a.group == "floor":
        jobs = [floor_job(e, t) for e in eoss for t in tms]
    out = DATA / f"{a.group}.jsonl"
    done = set()
    if out.exists():
        for line in open(out, encoding="utf-8"):
            try:
                d = json.loads(line)
                if d.get("ok"):
                    done.add(key(d["job"]))
            except Exception:  # noqa: BLE001
                pass
    todo = [j for j in jobs if key(j) not in done]
    print(f"{a.group}: {len(jobs)} job, {len(jobs) - len(todo)} gia' fatti, {len(todo)} da fare", flush=True)
    t0 = time.time()
    with open(out, "a", encoding="utf-8") as fh, ProcessPoolExecutor(max_workers=min(a.workers, 2)) as ex:
        for i, r in enumerate(ex.map(run_job, todo, chunksize=1)):
            fh.write(json.dumps(r) + "\n")
            fh.flush()
            j = r["job"]
            print(f"  {i + 1}/{len(todo)} {j['case']} {j['eos']} {j['tmode']} ok={r['ok']} cpu={r['cpu']:.0f}s Tmax={r.get('dyn', {}).get('Tmax', float('nan')):.0f} t={time.time() - t0:.0f}s {r.get('error', '')[:80]}", flush=True)
