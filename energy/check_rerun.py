"""Reruns a few archived energy cases with the model of this repository and compares them with the archived outputs.

1. The model copies used by the runs of the revision (archive/paper_2026/4_revisione_R2/calcoli/*/script/cavbubble*.py) are checked to have
   the same content (line endings aside) as ../cavbubble.py and ../cavbubble_evap.py.
2. Three cases are rerun with the archived job functions (unchanged) and compared field by field with the archived rows:
   - lowest van der Waals frozen floor (200 kHz, 1.5 atm, R0 = 5 um, Ar-CO2 y = 0.2, beta = 1; 19.5 kWh/kg, Fig. 12, Tables 6 and S11);
   - matched-frequency case of Fig. 13 (300 kHz, 2 atm, R0 = 4.5 um, van der Waals, beta = 0.55);
   - Hertz-Knudsen floor at alpha_m = 0.13 (same condition as the first case; Supplementary Table S8).
Needs NumPy, SciPy and Cantera; about 1-3 minutes. Usage: python energy/check_rerun.py   (CAVBUBBLE_RTOL, default 1e-6)"""
import hashlib
import json
import math
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
CALC = HERE / "archive" / "paper_2026" / "4_revisione_R2" / "calcoli"
REV = HERE / "archive" / "W30" / "paper_2026" / "2_revisione_R1" / "revisione_CEJ"
RTOL = float(os.environ.get("CAVBUBBLE_RTOL", "1e-6"))
md5 = lambda p: hashlib.md5(p.read_bytes().replace(b"\r\n", b"\n")).hexdigest()      # same content whatever the line endings
bad = []

for sub, name in (("c3_beta_calibrato", "cavbubble.py"), ("c9_hk_alpha", "cavbubble_evap.py"), ("c1_colussi", "cavbubble_evap.py")):
    same = md5(CALC / sub / "script" / name) == md5(ROOT / name)
    print(f"{sub}/script/{name} identical to ../{name}: {same}")
    if not same:
        bad.append(f"copy of {name} in {sub}")


def compare(label, new, old, keys):
    worst = 0.0
    keys = [k for k in keys if "wall" not in k]              # wall-clock times of the runs are not results
    for k in keys:
        a, b = new.get(k), old.get(k)
        if not (isinstance(a, (int, float)) and isinstance(b, (int, float))):
            continue
        if math.isfinite(a) and math.isfinite(b):
            worst = max(worst, abs(a - b) / max(abs(b), 1e-300))
    ok = worst <= RTOL
    print(f"{label}: largest relative difference {worst:.2e} over {len(keys)} fields -> {'ok' if ok else 'DIFFERS'}")
    if not ok:
        bad.append(label)


def load(p, pred):
    for ln in open(p, encoding="utf-8"):
        r = json.loads(ln)
        if pred(r):
            return r
    raise KeyError(p)


# ------------------------------------------------------------------ cases 1 and 2: job functions of the coupled-floor campaign (wp23, R2 copy with beta)
sys.path.insert(0, str(CALC / "c3_beta_calibrato" / "script"))
import wp23_common as w  # noqa: E402

EIN = ["Tmax_K", "W_J", "n_fz_V", "n_fz_P", "E_naive_fz_V", "E_naive_fz_P", "E_cyc_fz_V", "E_cyc_fz_P", "n_rb_V", "n_rb_P", "E_naive_rb_V", "E_cyc_rb_V"]
job = dict(tag="a|vdw|200|1.5|5|y0.2", group="a_top12", label="top12", eos="vdw", product="CO", R0_um=5, f_kHz=200, PA_atm=1.5,
           comp=w.comp_ar_co2(0.2), rtol=1e-8, save_traj=False, do_full=False, do_fresh=False)
new = w.run_job(job)
old = load(REV / "wp23_coupled_floor" / "data" / "results_main.jsonl", lambda r: r["tag"] == job["tag"])
print(f"  E_cyc_fz_V: rerun {new.get('E_cyc_fz_V'):.6f}, archived {old.get('E_cyc_fz_V'):.6f} kWh/kg")
compare("lowest vdW frozen floor (beta = 1)", new, old, [k for k in EIN if k in new and k in old])

job = dict(tag="f|vdw|300|2.0|4.5|y0.2|b0.55", group="f_curve", label="Fig. 13a curve", eos="vdw", product="CO", R0_um=4.5, f_kHz=300, PA_atm=2.0,
           T=300.0, comp=w.comp_ar_co2(0.2), rtol=1e-8, do_full=False, beta=0.55, save_traj=False)
new = w.run_job(job)
old = load(CALC / "c3_beta_calibrato" / "data" / "results_fig13.jsonl", lambda r: r["tag"] == job["tag"])
compare("Fig. 13 case, 300 kHz, beta = 0.55", new, old, [k for k in old if isinstance(old[k], (int, float))])

# ------------------------------------------------------------------ case 3: Hertz-Knudsen (job function of the R2 run, cavbubble_evap.py)
sys.path.insert(0, str(CALC / "c9_hk_alpha" / "script"))
import wp22_lib  # noqa: E402

old = load(CALC / "c9_hk_alpha" / "data" / "floor_top12.jsonl",
           lambda r: r["job"]["eos"] == "vdw" and r["job"]["alpha"] == 0.13 and r["job"]["tag"] == "y0.2" and (r["job"]["f"], r["job"]["PA"], r["job"]["R0"]) == (200.0, 1.5, 5.0))
new = wp22_lib.run_job(old["job"])
compare("Hertz-Knudsen, alpha_m = 0.13", new, old, [k for k in old if isinstance(old[k], (int, float)) and k != "status"])

print("\nAll checks passed." if not bad else f"\nDiffer: {bad}")
sys.exit(1 if bad else 0)
