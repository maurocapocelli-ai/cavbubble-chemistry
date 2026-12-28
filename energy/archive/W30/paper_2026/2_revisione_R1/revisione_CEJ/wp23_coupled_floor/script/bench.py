"""Benchmark of one job (timing of each stage). Usage: python bench.py <eos> <f_kHz> <PA_atm> <R0_um> <y> [product]"""
import json
import sys
import time

import wp23_common as w

if __name__ == "__main__":
    eos, f, PA, R0, y = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
    prod = sys.argv[6] if len(sys.argv) > 6 else "CO"
    job = dict(tag=f"bench|{eos}|{f}|{PA}|{R0}|{y}", group="bench", label="bench", eos=eos, product=prod, R0_um=R0, f_kHz=f, PA_atm=PA,
               comp=w.comp_ar_co2(y) if y > 0 else w.AR_H2O, save_traj=True)
    t0 = time.time()
    row = w.run_job(job)
    print("total wall", time.time() - t0)
    print(json.dumps(w.jsonable(row), indent=1))
