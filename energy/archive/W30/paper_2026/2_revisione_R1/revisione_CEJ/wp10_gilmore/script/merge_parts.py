"""Unisce data/g_<gruppo>_p1_*.csv, _p2_*.csv in g_<gruppo>_*.csv. Uso: python merge_parts.py henglein 2"""
import csv, sys
from pathlib import Path
D = Path(__file__).resolve().parent.parent / "data"
g, n = sys.argv[1], int(sys.argv[2])
for kind in ("dyn", "chem", "collapses"):
    rows = []
    for k in range(1, n + 1):
        p = D / f"g_{g}_p{k}_{kind}.csv"
        if p.exists():
            rows += list(csv.DictReader(open(p, encoding="utf-8")))
    if rows:
        keys = list(dict.fromkeys(x for r in rows for x in r))
        with open(D / f"g_{g}_{kind}.csv", "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)
        print(kind, len(rows))
