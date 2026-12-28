"""Riesegue i casi presenti nelle vecchie cache che i comandi documentati non rigenerano. Uso: python replay.py wp2|wp2c|wp22"""
import json
import sys
from pathlib import Path

W = Path(__file__).resolve().parents[1]
ROOT = str(W.parent)
REV = W / "paper_2026" / "2_revisione_R1" / "revisione_CEJ"
OLD = W / "_old" / "paper_2026" / "2_revisione_R1" / "revisione_CEJ"


def fix(v):
    if isinstance(v, str) and ROOT.lower() in v.lower():
        i = v.lower().index(ROOT.lower())
        rest = v[i + len(ROOT):].lstrip("\/").replace("/", "\\")
        rest = rest.replace("paper_2026\revisione_CEJ", "paper_2026\2_revisione_R1\revisione_CEJ")
        return v[:i] + str(W) + "\\" + rest
    return v


if __name__ == "__main__":
    which = sys.argv[1]
    if which in ("wp2", "wp2c"):
        folder = {"wp2": "wp2_calibrazione", "wp2c": "wp2c_beta_PA_T_vdw"}[which]
        sys.path.insert(0, str(REV / folder / ("" if which == "wp2" else "script")))
        pool = __import__({"wp2": "wp2_pool", "wp2c": "wp2c_pool"}[which])
        for old in sorted((OLD / folder / "data").glob("*.jsonl")):
            if "baseline" in old.name:
                continue
            specs = [{k: fix(v) for k, v in json.loads(l)["spec"].items()} for l in old.read_text(encoding="utf-8").splitlines() if l.strip()]
            uniq = list({pool.key(s): s for s in specs}.values())
            res = pool.run_specs(uniq, REV / folder / "data" / old.name, timeout=1200)
            print(old.name, "casi", len(uniq), "falliti", sum(not r.get("ok", True) for r in res))
    else:
        sys.path.insert(0, str(REV / "wp22_evaporazione" / "script"))
        import wp22_lib as lib
        for old in sorted((OLD / "wp22_evaporazione" / "data").glob("*.jsonl")):
            rows = [json.loads(l) for l in old.read_text(encoding="utf-8").splitlines() if l.strip()]
            jobs = [r["job"] for r in rows if "job" in r]
            if len(jobs) != len(rows):
                print("ATTENZIONE: righe senza job in", old.name, len(rows) - len(jobs))
            lib.run_pool(jobs, REV / "wp22_evaporazione" / "data" / old.name, workers=5, timeout=500)
