"""WP22 compiti 2 e 3: bolle di riferimento (Tab. 3), casi di Authier (Tab. S6/S7), primo collasso di Merouani (Tab. S9). Uso: python run_misc.py ref|authier|mero [workers]"""
import sys

from wp22_lib import BASE, run_pool

ALPHAS = [0.01, 0.04, 0.1, 0.3, 1.0]
REF = {"Ar_y0.2": [0.9999 - 0.2, 1e-4, 0.0, 0.2], "N2_y0.2": [1e-4, 0.9999 - 0.2, 0.0, 0.2], "CO2rich_y0.9": [0.05, 0.05, 0.0, 0.9]}
MERO = {20: 7.5, 140: 5.0, 213: 3.9, 355: 3.2, 515: 3.0, 647: 2.9, 1000: 2.0, 1100: 1.4}


def models(extra=False):
    m = [dict(vap="beta", beta=1.0)]
    m += [dict(vap="hks", alpha=a) for a in ALPHAS]
    m += [dict(vap="hksd", alpha=a) for a in ALPHAS]
    if extra:
        m += [dict(vap="hks", alpha=a, opts=dict(schrage=True)) for a in (0.04, 0.3)]
        m += [dict(vap="hks", alpha=a, opts=dict(tgas="wall")) for a in (0.04, 0.1, 0.3, 1.0)]
        m += [dict(vap="hks", alpha=a, opts=dict(latent=True)) for a in (0.04, 0.1, 0.3, 1.0)]
        m += [dict(vap="hksd", alpha=a, opts=dict(latent=True)) for a in (0.04, 0.3, 1.0)]
        m += [dict(vap="hks", alpha=a, opts=dict(pw="nkT")) for a in (0.1, 0.3)]
        m += [dict(vap="hks", alpha=a) for a in (0.15, 0.2)]
        m += [dict(vap="hksd", alpha=a) for a in (3.0,)]
    return m


def jobs_ref():
    out = []
    for name, comp in REF.items():
        comp = [round(c, 6) for c in comp]
        for eos in ("ideal", "vdw"):
            for mdl in models(extra=True):
                out.append(dict(kind="ref", name=name, comp=comp, eos=eos, **mdl))
            out.append(dict(kind="ref", name=name, comp=comp, eos=eos, vap="beta", beta=0.0, modes=["frozen"]))
            out.append(dict(kind="ref", name=name, comp=comp, eos=eos, vap="beta", beta=1000.0, modes=["frozen"]))
    return out


AUTH = {"1a": dict(f=20, PA=1.03, R0=29.7, comp=[0.978, 0.0, 0.022, 0.0]), "1b": dict(f=20, PA=1.03, R0=29.7, comp=[0.958, 0.0, 0.022, 0.02]),
        "2a": dict(f=300, PA=3.198, R0=5.0, comp=[0.982, 0.0, 0.018, 0.0]), "2b": dict(f=300, PA=3.198, R0=5.0, comp=[0.962, 0.0, 0.018, 0.02])}


def jobs_authier():
    out = []
    for name, c in AUTH.items():
        temps = (300.0, 293.15) if name.startswith("2") else (300.0,)
        for T in temps:
            mm = [dict(vap="beta", beta=b) for b in (0.0, 1.0, 1000.0)] + [dict(vap="hks", alpha=a) for a in [0.005, 0.01, 0.02, 0.04, 0.1, 0.3, 1.0]] + \
                 [dict(vap="hksd", alpha=a) for a in (0.04, 0.1, 0.3, 1.0)]
            for mdl in mm:
                out.append(dict(kind="authier", case=name, T=T, chem=(name == "2b"), ncyc=5, eos="ideal", **c, **mdl))
    return out


def jobs_mero():
    out = []
    for f, R0 in MERO.items():
        for fr in (0.9, 1.0, 1.1):
            for mdl in models():
                out.append(dict(kind="mero", f=f, R0=round(R0 * fr, 4), I=1.0, eos="ideal", **mdl))
    return out


if __name__ == "__main__":
    what = sys.argv[1]
    w = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    jobs = dict(ref=jobs_ref, authier=jobs_authier, mero=jobs_mero)[what]()
    run_pool(jobs, BASE / "data" / f"{what}.jsonl", workers=w, timeout=300)
