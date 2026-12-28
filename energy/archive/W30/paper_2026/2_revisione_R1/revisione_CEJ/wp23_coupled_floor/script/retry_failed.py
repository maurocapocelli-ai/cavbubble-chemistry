"""Move the rows of a results_*.jsonl that failed for a RESOURCE reason (MemoryError 'Unable to allocate', worker crash) to results_*_resource_failures.jsonl so that
`python run_batch.py <what>` runs them again. Physical failures (solve_ivp status != 0, T > 12000 K, NASA/cantera errors) are left in place and reported as missing.
Usage: python retry_failed.py results_main.jsonl"""
import json
import sys
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data"

if __name__ == "__main__":
    fn = DATA / sys.argv[1]
    rows = [json.loads(l) for l in open(fn, encoding="utf-8") if l.strip()]
    keep, moved = [], []
    for r in rows:
        txt = " ".join(str(r.get(k, "")) for k in ("error", "cpl_msg", "fr_msg", "frc5_msg", "frc6_msg", "frc7_msg"))
        if "Unable to allocate" in txt or "worker" in txt or "MemoryError" in txt or "paging file" in txt:
            moved.append(r)
        else:
            keep.append(r)
    with open(fn, "w", encoding="utf-8") as fh:
        for r in keep:
            fh.write(json.dumps(r) + "\n")
    with open(DATA / (fn.stem + "_resource_failures.jsonl"), "a", encoding="utf-8") as fh:
        for r in moved:
            fh.write(json.dumps(r) + "\n")
    print(f"kept {len(keep)}, moved {len(moved)}: {[r['tag'] for r in moved]}")
