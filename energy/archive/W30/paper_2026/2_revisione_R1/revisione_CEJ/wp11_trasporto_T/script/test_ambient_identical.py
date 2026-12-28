"""WP11: (1) transport_T='ambient' identico bit per bit alla copia WP1 originale; (2) TransportAtT(T_inf) = transport_tables(T_inf) (a roundoff); (3) ordine di grandezza dei coefficienti a T alta.
Uso: python test_ambient_identical.py orig|new  (salva ../data/_test_<tag>.npz)   poi   python test_ambient_identical.py compare"""
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
REV = HERE.parents[1]
which = sys.argv[1]
if which == "orig":
    sys.path.insert(0, str(REV / "wp1_fisica" / "codice")); import cavbubble as cb
elif which == "new":
    sys.path.insert(0, str(HERE)); import cavbubble_T as cb
elif which == "compare":
    a, b = np.load(HERE.parent / "data" / "_test_orig.npz"), np.load(HERE.parent / "data" / "_test_new.npz")
    ok = True
    for k in a.files:
        eq = np.array_equal(a[k], b[k])
        ok &= eq
        print(f"{k:28s} shape {a[k].shape} bit-identico: {eq}")
    print("TUTTO IDENTICO" if ok else "DIFFERENZE")
    sys.exit(0)
cases = dict(ref_ideal=("Ar", 0.2, 4.5e-6, 26.5, 1.2, 300.0, "ideal"), ref_vdw=("Ar", 0.2, 4.5e-6, 26.5, 1.2, 300.0, "vdw"),
             hen_ideal=("Ar", 0.1, 5e-6, 300, 3.22e5 / 101325.0, 293.15, "ideal"), hen_vdw=("Ar", 0.1, 5e-6, 300, 3.22e5 / 101325.0, 293.15, "vdw"))
out = {}
for k, (car, y, R0, f, PA, TL, eos) in cases.items():
    r = cb.Bubble(cb.mix(y, car), R0, f_kHz=f, PA_atm=PA, T_liquid=TL, eos=eos).solve(n_cycles=3)
    out[k + "_t"], out[k + "_R"], out[k + "_T"], out[k + "_N"], out[k + "_P"] = r.t, r.R, r.T, r.N, r.P
np.savez(HERE.parent / "data" / f"_test_{which}.npz", **out)
print(which, "salvato", {k: v.shape for k, v in out.items() if k.endswith("_R")})
