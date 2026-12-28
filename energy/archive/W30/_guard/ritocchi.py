"""Ritocchi di robustezza alla copia W30 (nessun effetto sui risultati): timeout x3 nei pool, piu' processi in WP2c; i due valori del modello scritti a mano
in energy_cap.py / energy_matched.py ora si leggono dai nuovi risultati; copia dei risultati WP5 indipendenti dal trasporto."""
import shutil
from pathlib import Path

W = Path(__file__).resolve().parents[1]
REV = W / "paper_2026" / "2_revisione_R1" / "revisione_CEJ"
P3 = W / "paper_2026" / "3_dati_e_script_analisi" / "script"


def sub(p, old, new, n=1):
    s = p.read_bytes().decode("utf-8")
    assert s.count(old) == n, (p, old, s.count(old))
    p.write_bytes(s.replace(old, new).encode("utf-8"))
    print("modificato", p.relative_to(W))


for p in (REV / "wp2_calibrazione" / "wp2_pool.py", REV / "wp2b_beta_vdw" / "script" / "wp2b_pool.py", REV / "wp2c_beta_PA_T_vdw" / "script" / "wp2c_pool.py"):
    sub(p, "    workers = min(workers, MAX_WORKERS)", "    workers = min(workers, MAX_WORKERS)\n    timeout = 3 * timeout  # W30: PC carico, nessun effetto sui risultati")
sub(REV / "wp2c_beta_PA_T_vdw" / "script" / "wp2c_pool.py", "MAX_WORKERS = 2", "MAX_WORKERS = 4")
sub(REV / "wp22_evaporazione" / "script" / "wp22_lib.py", '    outfile = Path(outfile)\n    done = set()', '    timeout = 3 * timeout  # W30: PC carico\n    outfile = Path(outfile)\n    done = set()') if b"\r\n" not in (REV / "wp22_evaporazione" / "script" / "wp22_lib.py").read_bytes() else sub(REV / "wp22_evaporazione" / "script" / "wp22_lib.py", '    outfile = Path(outfile)\r\n    done = set()', '    timeout = 3 * timeout  # W30: PC carico\r\n    outfile = Path(outfile)\r\n    done = set()')
p = P3 / "energy_cap.py"
sub(p, 'for label, comp, nb in (("Henglein H2 (y=0)", [0.9999, 0.0001, 0, 0], (1.06, 3.6)), ("Henglein CO (y=0.2)", [0.7999, 0.0001, 0, 0.2], (1.19, 1.95))):',
    '_va = {r["treatment"]: r for r in csv.DictReader(open(HERE / "data" / "val_abs_henglein.csv", encoding="utf-8"))}\n'
    '_nb = lambda k: (round(float(_va["frozen"][k]), 2), round(float(_va["coupled"][k]), 2))  # W30: densita\' implicite lette dai risultati\n'
    'for label, comp, nb in (("Henglein H2 (y=0)", [0.9999, 0.0001, 0, 0], _nb("nb_H2_per_mL")), ("Henglein CO (y=0.2)", [0.7999, 0.0001, 0, 0.2], _nb("nb_CO_per_mL"))):')
p = P3 / "energy_matched.py"
sub(p, 'yield_mol=2.11e-15, E=E_kwh(e, 2.11e-15, M_CO2)))', 'yield_mol=_co_ref, E=E_kwh(e, _co_ref, M_CO2)))')
sub(p, "# ---- riferimento 26.5 kHz, 1.2 atm (CO per collasso 2.11e-15, frozen)",
    "# ---- riferimento 26.5 kHz, 1.2 atm (CO per collasso, frozen; W30: letto dai risultati)\n"
    "_sf = pd.read_csv(DATA / \"spectroscopic_frozen_results.csv\")\n"
    "_co_ref = float(f\"{_sf[_sf.case == 'Ar_y0p2_f26p5_R4p5_tol1e-08'].mol_CO.iloc[0]:.3g}\")")
src = W / "_old" / "paper_2026" / "2_revisione_R1" / "revisione_CEJ" / "wp5_meccanismi" / "results"
dst = REV / "wp5_meccanismi" / "results"
dst.mkdir(exist_ok=True)
for n in ("validation_aramco_subset.csv", "validation_cp.csv", "validation_ignition.csv", "validation_species.csv", "validate.log", "validate2.log", "val_subset.log", "ign_full_few.log", "check_aramco_full.log"):
    shutil.copy2(src / n, dst / n)
(dst / "traj").mkdir(exist_ok=True)
(W / "_guard" / "usc2_y0.py").write_text(
    '"""Come nella campagna originale: cinetica accoppiata di Henglein con USC Mech II solo a y = 0."""\nimport os, sys\nfrom pathlib import Path\n'
    'D = Path(__file__).resolve().parents[1] / "paper_2026" / "2_revisione_R1" / "revisione_CEJ" / "wp5_meccanismi" / "scripts"\nsys.path.insert(0, str(D)); os.chdir(D)\n'
    'import run_henglein_coupled as h\nh.YS = (0.0,)\nif __name__ == "__main__":\n    h.main("usc2")\n', encoding="utf-8")
(W / "_guard" / "replay.py").write_text('''"""Riesegue i casi presenti nelle vecchie cache che i comandi documentati non rigenerano. Uso: python replay.py wp2|wp2c|wp22"""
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
        rest = v[i + len(ROOT):].lstrip("\\/").replace("/", "\\\\")
        rest = rest.replace("paper_2026\\revisione_CEJ", "paper_2026\\2_revisione_R1\\revisione_CEJ")
        return v[:i] + str(W) + "\\\\" + rest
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
''', encoding="utf-8")
print("fatto")
