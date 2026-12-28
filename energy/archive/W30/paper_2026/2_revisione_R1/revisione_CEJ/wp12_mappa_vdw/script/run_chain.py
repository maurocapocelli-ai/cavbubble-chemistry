"""Sequenza dopo il pass 1 del pavimento: pass 2 (candidati per ciclo), poi mappa Fig. 10 (pass 1 fig10), poi H2."""
import run_pass1
import run_pass2
import run_h2
from wp12_common import OUT

if __name__ == "__main__":
    have = run_pass1.seed()
    run_pass2.main()
    from wp12_common import run_jobs
    fl = {k["tag"] for k in run_pass1.floor_jobs()}
    run_jobs([j for j in run_pass1.fig10_jobs() if j["tag"] not in fl], OUT / "p1_fig10.csv", workers=2)
    run_h2.main()
