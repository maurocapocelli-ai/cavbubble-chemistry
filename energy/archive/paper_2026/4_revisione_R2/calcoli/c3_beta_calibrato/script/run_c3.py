"""R2 commento 3: rebound e cinetica accoppiata al beta calibrato. Stessi casi di W30 wp23 (jobs.py, copiato senza modifiche) con beta in
{0.35, 0.45, 0.55, 0.7, 0.85} (finestre di Tab. S6: rebound 0.44-0.68, accoppiata 0.39-0.85; con +-21% 0.34-1.0); beta = 1 e' in W30 wp23.
Modo fig13 (R2 commento 3 e 5): barre di Fig. 13 a frequenza abbinata, stessi casi della R1 (curva Ar y = 0.2, 2 atm, 4.5 um, 20-300 kHz;
H2 al raggio ottimo 355 kHz e Kerboua 20 kHz, 5.62 atm, 20 um), gas ideale e vdW, beta in {1, 0.85, 0.7, 0.55, 0.45, 0.35}, senza la corsa accoppiata completa.
Modo refh2: H2 frozen e rebound delle tre bolle di riferimento (Tab. 5), beta 0.35-1.
Uso: python run_c3.py main|yvar|grid|fig13|refh2 [workers]  (riprendibile: i tag finiti sono saltati)"""
import sys
import time

import jobs as J
import wp23_common as w

BETAS = (0.55, 0.45, 0.7, 0.85, 0.35)


def log(msg):
    print(time.strftime("%H:%M:%S"), msg, flush=True)


def with_beta(jobs, b):
    out = []
    for j in jobs:
        j = dict(j, beta=b, save_traj=False)
        j["tag"] = j["tag"] + f"|b{b:g}"
        out.append(j)
    return out


if __name__ == "__main__":
    what = sys.argv[1]
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    jobs = []
    if what == "fig13":
        base = []
        for eos in ("ideal", "vdw"):
            for f in (20, 26.5, 30, 40, 50, 60, 80, 100, 150, 200, 250, 300):
                base.append(dict(tag=f"f|{eos}|{f:g}|2.0|4.5|y0.2", group="f_curve", label="Fig. 13a curve", eos=eos, product="CO", R0_um=4.5, f_kHz=f,
                                 PA_atm=2.0, T=300.0, comp=w.comp_ar_co2(0.2), rtol=1e-8, do_full=False))
            base.append(dict(tag=f"f|{eos}|355|1.727|5|H2", group="f_h2", label="optimum radius 355 kHz", eos=eos, product="H2", R0_um=5, f_kHz=355,
                             PA_atm=1.727, T=293.15, comp=w.AR_H2O, rtol=1e-8, do_full=False))
            base.append(dict(tag=f"f|{eos}|20|5.618|20|H2", group="f_h2", label="Kerboua 20 kHz, 10.94 W/cm2", eos=eos, product="H2", R0_um=20, f_kHz=20,
                             PA_atm=5.618036748645769, T=293.15, comp=w.AR_H2O, rtol=1e-8, do_full=False))
        for b in (1.0, 0.85, 0.7, 0.55, 0.45, 0.35):
            jobs += with_beta(base, b)
    if what == "refh2":                    # H2 frozen/rebound delle bolle di riferimento (Tab. 5), solo parte Einstein
        base = [dict(j, product="H2", tag=j["tag"] + "|H2p", do_full=False, do_fresh=False)
                for j in J.make_jobs(groups=("d",), save_traj=False)]
        for b in (1.0, 0.85, 0.7, 0.55, 0.45, 0.35):
            jobs += with_beta(base, b)
    for b in (BETAS if what not in ("fig13", "refh2") else ()):
        if what == "main":
            jobs += with_beta(J.make_jobs(save_traj=False), b)
        elif what == "yvar":
            jobs += with_beta(J.yvar_jobs("vdw"), b)
        elif what == "grid":
            jobs += with_beta(J.grid_jobs("vdw"), b)
    w.run_jobs(jobs, w.DATA / f"results_{what}.jsonl", workers=workers, log=log)
