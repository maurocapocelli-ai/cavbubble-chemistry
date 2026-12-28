"""WP16 (B4): confronto KM / Gilmore sul pavimento di costo frozen nei punti candidati.
Gruppi:
  co2v   : 30 punti entro +30% dal minimo frozen per ciclo vdW 'V' (Ar-CO2 y 0.2; wp12 map_vdw_vs_ideal.csv), liq km|gilmore, eos vdw, stato chimico V
  co2i   : punti ideali (candidati entro +30% del minimo ideale per ciclo; ordine di costo; --n limita), eos ideal (stato P)
  h2     : 5 punti H2 (Ar-H2O, y = 0) da wp12 h2_minima.csv, eos vdw (V) e ideal (P)
Solo trattamento frozen (il replay/rebound non serve al pavimento frozen). 8 cicli, W = media cicli 5-7, E_cyc = sum W / (sum n M) con n del collasso piu' profondo di ogni ciclo 5-7.
Uso: python run_wp16.py --group co2v [--workers 2] [--n N] [--only-top K]
Ripartenza automatica (salta i tag gia' presenti nel CSV)."""
import argparse
import csv
import time

import wp16_common as F

D = F.OUT


def load(name):
    return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(D / name, encoding="utf-8"))]


def jobs_for(pts, eos, comp, gas, label, extra=None):
    out = []
    for p in pts:
        for liq in ("km", "gilmore"):
            j = dict(tag=f"{liq}|{eos}|{gas}|{p['f']:g}|{p['PA']:g}|{p['R0']:g}", label=label, liq=liq, eos=eos, gas=gas, comp=comp, R0_um=p["R0"], f_kHz=p["f"], PA_atm=p["PA"], T=300.0,
                     modes=(("frozen", "fz"),), dens=("V",) if eos == "vdw" else ("P",))
            out.append(j)
    return out


H2_POINTS = [dict(f=200.0, PA=3.2, R0=16.0), dict(f=150.0, PA=3.2, R0=20.0), dict(f=50.0, PA=1.5, R0=20.0), dict(f=200.0, PA=3.2, R0=12.0), dict(f=200.0, PA=1.5, R0=8.0)]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--group", required=True)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--n", type=int, default=0)
    ap.add_argument("--eos", default="")
    a = ap.parse_args()
    t0 = time.time()
    if a.group == "co2v":
        pts = load("points_co2_vdw.csv")
        pts = pts[: a.n] if a.n else pts
        jobs = jobs_for(pts, "vdw", F.ar_co2(0.2), "ArCO2_y0.2", "co2v")
        F.run_jobs(jobs, D / "g_co2_vdw.csv", workers=a.workers)
    elif a.group == "co2vext":   # punti di rango 31-70 (E KM wp12 oltre +30% dal minimo): verifica che il minimo Gilmore non stia fuori dal set
        pts = load("points_co2_vdw_ext.csv")
        pts = pts[: a.n] if a.n else pts
        jobs = jobs_for(pts, "vdw", F.ar_co2(0.2), "ArCO2_y0.2", "co2vext")
        F.run_jobs(jobs, D / "g_co2_vdw_ext.csv", workers=a.workers)
    elif a.group == "co2i":
        pts = load("points_co2_ideal.csv")
        pts = pts[: a.n] if a.n else pts
        jobs = jobs_for(pts, "ideal", F.ar_co2(0.2), "ArCO2_y0.2", "co2i")
        F.run_jobs(jobs, D / "g_co2_ideal.csv", workers=a.workers)
    elif a.group == "h2":
        jobs = jobs_for(H2_POINTS, "vdw", F.AR, "ArH2O_y0", "h2v") + jobs_for(H2_POINTS, "ideal", F.AR, "ArH2O_y0", "h2i")
        F.run_jobs(jobs, D / "g_h2.csv", workers=a.workers)
    print(f"[{a.group}] fatto in {time.time() - t0:.0f} s", flush=True)
