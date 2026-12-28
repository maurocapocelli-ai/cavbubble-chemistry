"""Run the WP23 batch. Usage: python run_batch.py main            (all conditions, rtol 1e-8; data/results_main.jsonl)
                                 python run_batch.py tol             (3 conditions at rtol 1e-10; data/results_tol1e-10.jsonl)
                                 python run_batch.py highT           (cap check: mech gri30_highT, tcap 6000 K, conditions with Tmax > 4800 K; data/results_highT.jsonl)
Max 6 worker processes; restartable (finished tags are skipped). Run in the background with the output redirected to log/."""
import sys
import time

import jobs as J
import wp23_common as w


def log(msg):
    print(time.strftime("%H:%M:%S"), msg, flush=True)


if __name__ == "__main__":
    what = sys.argv[1]
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    assert workers <= 6
    if what == "main":
        w.run_jobs(J.make_jobs(), w.DATA / "results_main.jsonl", workers=workers, log=log)
    elif what == "tol":
        sel = {"a|vdw|150|1.5|6|y0.2", "a|ideal|500|2.0|3|y0.2", "c|vdw|200|1.5|8|H2"}
        jobs = [j for j in J.make_jobs(rtol=1e-10, save_traj=False) if j["tag"] in sel]
        w.run_jobs(jobs, w.DATA / "results_tol1e-10.jsonl", workers=workers, log=log)
    elif what == "highT":
        import json
        main = [json.loads(l) for l in open(w.DATA / "results_main.jsonl", encoding="utf-8")]
        hot = {r["tag"] for r in main if (r.get("cpl_Tmax_K") or 0) > 4800 or (r.get("fr_Tmax_K") or 0) > 4800}
        jobs = []
        for j in J.make_jobs(save_traj=False):
            if j["tag"] in hot:
                j = dict(j, mech="gri30_highT", tcap=6000.0)
                jobs.append(j)
        log(f"highT: {len(jobs)} jobs with Tmax > 4800 K")
        w.run_jobs(jobs, w.DATA / "results_highT.jsonl", workers=workers, log=log)
    if what == "grid":
        w.run_jobs(J.grid_jobs("vdw"), w.DATA / "results_grid.jsonl", workers=workers, log=log)
    elif what == "yvar2":
        w.run_jobs(J.yvar_jobs("vdw"), w.DATA / "results_yvar2.jsonl", workers=workers, log=log)
