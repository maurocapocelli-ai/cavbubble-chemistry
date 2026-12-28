"""WP14: esecuzione. Uso: python run_wp14.py <co2|h2>   (max 2 processi). Scrive data/floor_mech_<set>.csv (formato lungo)."""
import sys
import warnings
warnings.filterwarnings("ignore")
from wp14_common import OUT, run_jobs

MECHS4 = ("gri30", "gri30_highT", "aramco3_C0C1", "usc2")
MODES = ("frozen", "replay")
# 11 punti entro +15% dal minimo vdW V (WP12, frozen per ciclo, Ar-CO2 y 0.2): (f kHz, PA atm, R0 um); i primi 3 sono i minimi (vdW V, ideale, vdW P)
CO2_PTS = [(150, 1.5, 6), (500, 2.0, 3), (300, 2.0, 6), (150, 1.5, 3), (300, 2.0, 5), (200, 1.5, 8), (500, 2.0, 2), (200, 1.5, 5), (500, 2.5, 3), (300, 2.0, 3), (200, 3.2, 9)]
CO2_Y01 = [(150, 1.5, 6), (500, 2.0, 3), (300, 2.0, 6)]
H2_PTS = [(200, 3.2, 16), (150, 3.2, 20), (200, 3.2, 14), (150, 3.2, 18), (300, 2.0, 6), (100, 1.5, 10)]


# punti dei minimi rebound per ciclo (WP12 cand_vdw/cand_ideal: i migliori 8 per vdW V, vdW P e ideale, in unione)
CO2_REB = [(300, 3.2, 10), (150, 2.0, 7), (300, 2.5, 5), (500, 3.2, 3), (100, 1.5, 8), (200, 2.0, 4), (200, 2.0, 5), (300, 2.0, 4), (150, 2.0, 6), (300, 2.5, 4)]


def mk(gas, y, eos, p):
    f, pa, R = p
    return dict(tag=f"{gas}|y{y:g}|{eos}|{f:g}|{pa:g}|{R:g}", gas=gas, y=y, eos=eos, f=float(f), PA=float(pa), R0=float(R),
                dens=("V", "P") if eos == "vdw" else ("P",), mechs=MECHS4, modes=MODES)


if __name__ == "__main__":
    which = sys.argv[1]
    if which == "co2":
        jobs = [mk("CO2", 0.2, e, p) for p in CO2_PTS for e in ("vdw", "ideal")] + [mk("CO2", 0.1, e, p) for p in CO2_Y01 for e in ("vdw", "ideal")]
    elif which == "reb":
        jobs = [mk("CO2", 0.2, e, p) for p in CO2_REB for e in ("vdw", "ideal")]
    elif which == "full":    # AramcoMech 3.0 completo (581 specie), solo frozen e equilibrio TV (il replay con il meccanismo completo non e' stato tentato)
        jobs = []
        for gas, y, e, p in (("CO2", 0.2, "vdw", CO2_PTS[0]), ("CO2", 0.2, "ideal", CO2_PTS[1]), ("CO2", 0.2, "vdw", CO2_PTS[2]), ("H2", 0.0, "vdw", H2_PTS[0]), ("H2", 0.0, "ideal", H2_PTS[0])):
            j = mk(gas, y, e, p); j["tag"] += "|full"; j["modes"] = ("TV_equilibrium",); j["mechs"] = ("gri30", "aramco3_full"); jobs.append(j)
    elif which == "eq":      # equilibrio TV (stato iniziale del collasso) sui minimi: verifica che il frozen coincida con l'equilibrio termodinamico
        jobs = []
        for p in CO2_PTS[:3]:
            for e in ("vdw", "ideal"):
                j = mk("CO2", 0.2, e, p); j["tag"] += "|eq"; j["modes"] = ("TV_equilibrium",); jobs.append(j)
        for p in H2_PTS[:1]:
            for e in ("vdw", "ideal"):
                j = mk("H2", 0.0, e, p); j["tag"] += "|eq"; j["modes"] = ("TV_equilibrium",); jobs.append(j)
    else:
        jobs = [mk("H2", 0.0, e, p) for p in H2_PTS for e in ("vdw", "ideal")]
    suffix = ""
    if len(sys.argv) > 3 and sys.argv[3] == "rev":          # secondo processo: stessa lista in ordine inverso, file separato (si fonde in analisi)
        jobs, suffix = jobs[::-1], "b"
    run_jobs(jobs, OUT / f"floor_mech_{'extra' if which == 'full' else which}{suffix}.csv", workers=int(sys.argv[2]) if len(sys.argv) > 2 else 1)
