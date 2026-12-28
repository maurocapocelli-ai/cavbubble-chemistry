"""Ricalcolo di tutte le campagne nella copia W30 (formula di Wilke corretta), in ordine di dipendenza.
Uso:  python run_all.py --check   (verifica che ogni script esista, non esegue nulla)
      python run_all.py           (esegue; riparte dai passi non ancora riusciti)
Stato: W30/_logs/status.json    Log di ogni passo: W30/_logs/<campagna>__<n>.log"""
import json
import os
import re
import subprocess
import sys
import threading
import time
from pathlib import Path

W = Path(__file__).resolve().parents[1]
LOGS = W / "_logs"
REV = W / "paper_2026" / "2_revisione_R1" / "revisione_CEJ"
P3 = W / "paper_2026" / "3_dati_e_script_analisi" / "script"
B = W / "03_MODELLO" / "B_pacchetto_completo"
CAVW = W / "ARCHIVIO_versioni_vecchie" / "06_modelli_e_lavori_precedenti" / "work_oct2_extract" / "work_cavbubble"
SIM = CAVW / "simulations"
CT = r"C:\Users\mauro\miniconda3\envs\cantera-env\python.exe"
BP = r"C:\Users\mauro\miniconda3\python.exe"
BASH = r"C:\Program Files\Git\bin\bash.exe"
MAXW = 16


def S(cwd, script, *args, out=None, env=None, py=None):
    """un passo: script (o '-m modulo') con argomenti, nella cartella cwd"""
    return dict(cwd=Path(cwd), script=script, args=[str(a) for a in args], out=out, env=env or {}, py=py)


def wp(name, sub="script"):
    return REV / name / sub if sub else REV / name


def seq(cwd, *items, **kw):
    out = []
    for it in items:
        t = it.split()
        out.append(S(cwd, t[0] + ".py", *t[1:], **kw))
    return out


def red(cwd, name, target, *args, **kw):
    return S(cwd, name + ".py", *args, out=target, **kw)


G = W / "_guard"
d2, d2b, d2c, d3 = wp("wp2_calibrazione", ""), wp("wp2b_beta_vdw"), wp("wp2c_beta_PA_T_vdw"), wp("wp3_energia", "")
d3b, d4, d5 = wp("wp3b_pavimento_vdw"), wp("wp4_idrodinamica", ""), wp("wp5_meccanismi", "scripts")
d7, d8, d10, d11 = wp("wp7_figure_dati", ""), wp("wp8_gas_vdw"), wp("wp10_gilmore"), wp("wp11_trasporto_T")
d12, d14, d15, d16 = wp("wp12_mappa_vdw"), wp("wp14_B1_meccanismi"), wp("wp15_B3_regione_S_beta"), wp("wp16_B4_gilmore_pavimento")
d17, d18a, d18b, d19 = wp("wp17_vdw_esteso"), wp("wp18a_fluttuazione"), wp("wp18b_stabilita_fig9b_10b"), wp("wp19_criterio_Tc")
d20, d21, d22, d23 = wp("wp20_eos"), wp("wp21_authier"), wp("wp22_evaporazione"), wp("wp23_coupled_floor")
d24, d25, d26, d27 = wp("wp24_equilibrio_aspen"), wp("wp25_banda7"), wp("wp26_tab5_vdw_c1"), wp("wp27_hc_esplorativo")
B_HEN = "--betas 0.4,0.5,0.7,1,1.4,2 --ys 0,0.05,0.1,0.15,0.2,0.25,0.3,0.4"

# campagna: (dipendenze, peso in processi, passi). L'ordine e' la priorita' di avvio.
TASKS = {
    "O1": ([], 8, [S(B, "-m", "campaigns.run_all", "--out", SIM, "--workers", 8, py=CT), S(B, "-m", "campaigns.coupled", "--out", SIM, "--workers", 8, py=CT),
                   S(B, "-m", "campaigns.extras", "--sim", SIM, py=CT)]),
    "WP2": ([], 3, seq(d2, "run_task1_beta", "run_task5_6", "run_task2_inputs", "run_task4_h2o2", "run_task1_beta lite 0.7 0.4 1.5", "run_task1_beta retry",
                       "run_task1_beta lite 0.6 0.8 1.2", "run_task6_gases", "run_task5_conv", "run_task2_beta5C", "run_task1_lowbeta")
            + [S(G, "replay.py", "wp2", py=CT)]
            + seq(d2, "analyze_task1", "analyze_task2_3", "analyze_task2_beta5C", "analyze_task3", "analyze_task4", "analyze_task5", "analyze_task6", "analyze_volume", "make_tables")),
    "WP1": ([], 3, [S(wp("wp1_fisica"), "run_wp1.py", "--groups", "ref,ref_bscale,ref_nasa,ref_coupled,henglein,henglein_coupled,authier,merouani,tcap_test", "--workers", 3)]
            + seq(wp("wp1_fisica"), "analyze_wp1", "test_eos", "test_ideal_identical")),
    "WP23": ([], 6, seq(d23, "run_batch main 6", "run_batch tol 3", "run_batch highT 6", "run_batch grid 6", "run_batch yvar2 6", "analyze", "summary", "tables", "extra_stats", "plot")),
    "WP5": ([], 3, seq(d5, "run_postproc gri30 gri30_highT aramco3_C0C1 usc2", "run_channels gri30", "run_channels gri30_highT", "run_channels aramco3_C0C1", "run_channels usc2",
                       "thermolysis_scan gri30 gri30_highT aramco3_C0C1 usc2", "thermolysis_sensitivity gri30 gri30_highT aramco3_C0C1", "kdec_curve",
                       "run_henglein_coupled gri30 gri30_highT aramco3_C0C1") + [S(G, "usc2_y0.py", py=CT)] + seq(d5, "make_tables")),
    "WP11": ([], 2, seq(d11, "test_ambient_identical orig", "test_ambient_identical new", "test_ambient_identical compare", "run_all ref", "run_all mer", "run_all floor",
                        "run_all hen " + B_HEN, "decomp", "analyze", "run_floor_beta", "floor_beta_table", "diag")),
    "WP21": ([], 4, seq(d21, "make_authier_mech", "check_mech_consistency", "run_replica 3", "run_chain 2b 4", "run_chain 1b 4", "run_yield_vs_T 3", "run_window_sum 3",
                        "run_coupled_factorial 2b 3", "run_coupled_factorial 1b 3", "run_eos", "run_ours_nasa_coupled 1b 2", "run_ours_nasa_coupled 2b 2")
             + [S(G, "copia_authier.py", py=BP)] + seq(d21, "analyze_shapley 2b", "analyze_shapley 1b", "analyze_final", "make_summary_tables", "plot_yield_vs_T")),
    "O2": (["O1"], 1, [S(P3, "regen_data.py", py=BP)]),
    "O3": (["O2"], 5, seq(P3, "coupled_first_cycle", "population_sweeps h,k,m", "kerboua_50us", "kerboua_87W", "kerboua_energy", "energy_cap", "energy_cap_cases", "authier_beta0", py=CT)),
    "O4": (["O3"], 1, seq(P3, "energy_kerboua_rev11", "merouani_first_collapse", py=BP)),
    "WP2b": (["WP2"], 3, seq(d2b, "run_wp2b", "run_wp2b 0.4 0.6 0.8 1.2", "run_wp2b_y075", "analyze_wp2b", "analyze_cost", "analyze_window_metrics", "make_tables")),
    "WP2c": (["WP2b"], 4, seq(d2c, "seed_baseline", "run_wp2c") + [S(d2c, "run_extras.sh", py=BASH), S(d2c, "run_extras2.sh", py=BASH), S(G, "replay.py", "wp2c", py=CT)]
             + seq(d2c, "analyze_wp2c", "make_tables", "summary_answers", "pv_scaling")),
    "WP3": (["O4"], 3, seq(d3, "run_grid scenario s10 floor_co2 floor_h2") + [red(d3, "a2_floor", "data/a2_floor_out.md")] + seq(d3, "run_refine")
            + [red(d3, "a2b_floor_refined", "data/a2b_out.md")] + seq(d3, "run_coupled")
            + [red(d3, n, f"data/{t}") for n, t in (("a4b_coupled_minima", "a4b_out.md"), ("a1_cap_check", "a1_out.md"), ("a3_fig10_coherent", "a3_out.md"),
                                                    ("a4_coupled_scenario", "a4_out.md"), ("a5_table_s14", "a5_out.md"), ("a6_ccu_weights", "a6_out.md"),
                                                    ("check_consistency", "check_consistency_out.txt"))] + seq(d3, "plot_figs")),
    "WP3b": (["WP3", "WP1"], 2, seq(d3b, "run_main key grid", "run_main extra", "run_coupled")
             + [red(d3b, n, f"../data/{t}") for n, t in (("analyze", "analysis_out.md"), ("extra_checks", "extra_checks_out.md"), ("flip_count", "flip_count_out.txt"), ("naive_key", "naive_key_out.md"))]),
    "WP4": (["O2"], 3, [red(d4, "01_bernoulli_coherence", "data/bernoulli_log.txt")] + seq(d4, "02_run_coherent A A2 B C D E", "03_weber_criteria", "04_weber_filter")
            + [red(d4, "05_analyze", "data/analysis_log.txt")] + seq(d4, "06_figure_data", "07_params_tables", "08_rmax_table")),
    "WP18a": (["WP4"], 3, [red(d18a, "01_noise_check", "../log/noise.log"), red(d18a, "01b_noise_check_extra", "../log/noise_extra.log")] + seq(d18a, "02_grid")
              + [red(d18a, "03_analyze", "../log/analysis.txt")] + seq(d18a, "04_fig13_v3", "05_noise_summary", "06_members_fig")),
    "WP10": (["WP1"], 2, seq(d10, "checks_gilmore v1 v2 v3", "diag_300khz", "run_g --groups ref,merouani,authier,ref_full", "run_g --groups sweep,floor",
                             "run_g --groups henglein --part 1/2", "run_g --groups henglein --part 2/2", "merge_parts henglein 2", "analyze_g", "extra_checks")),
    "WP12": (["WP3b", "WP3", "O3"], 2, seq(d12, "run_pass1 floor", "run_chain", "run_s10")
             + [red(d12, "analyze_floor", "../data/analysis_floor_out.md"), red(d12, "analyze_fig10", "../data/analysis_fig10_out.md"),
                red(d12, "analyze_fig10", "../data/analysis_fig10_thr2700_out.md", env={"VDW_THR": "2700", "F10_SUFFIX": "_thr2700"}),
                red(d12, "analyze_h2", "../data/analysis_h2_out.md"), red(d12, "analyze_s10", "../data/analysis_s10_out.md")]
             + seq(d12, "fig_floor_map", "fig10_vdw", "fig10_v2")),
    "WP7": (["O4"], 3, seq(d7, "wp7_fig8", "wp7_fig9a", "wp7_fig3a", "wp7_tab3_density", "wp7_submolecule", "wp7_tables_text", "wp7_checks_sec33", "wp7_fig13a_conversion")),
    "WP8": (["WP7", "WP3", "O3"], 2, seq(d8, "run_campaigns fig8 gielen", "run_campaigns harada", "run_fig7", "run_campaigns fig10b", "analyze_fig8", "analyze_gielen",
                                         "analyze_harada", "analyze_fig7", "analyze_fig10b", "fig8_new")),
    "WP14": (["WP12", "WP5"], 2, seq(d14, "run_wp14 co2 2", "run_wp14 reb 2", "run_wp14 eq 2", "run_wp14 h2 2", "run_wp14 full 1") + [red(d14, "analyze_wp14", "../data/analysis_floor_mech_out.md")]),
    "WP16": (["WP12"], 2, seq(d16, "run_wp16 --group co2v", "run_wp16 --group co2vext", "run_wp16 --group co2i", "run_wp16 --group h2", "analyze_wp16")),
    "WP22": (["WP12"], 5, seq(d22, "run_hen ideal 5", "run_misc ref 5", "run_floor top12 5", "run_floor h2 5", "run_floor fig10near 5", "run_hen vdw 5", "run_misc authier 5",
                              "run_misc mero 5", "run_floor top12b 5", "run_floor h2b 5", "run_floor fig10 5", "run_cpl 5", "run_cpl 5 0.05,0.06,0.07,0.09 none", "run_floor fig10extra 5")
             + [S(G, "replay.py", "wp22", py=CT)] + seq(d22, "analyze_hen", "analyze_misc", "analyze_floor", "analyze_aeq", "analyze_cpl")),
    "WP17": (["WP12", "WP3b", "WP3", "O3", "O2"], 2, seq(d17, "run_h2_full vdw core", "run_h2_sel", "run_b2_fig9", "run_b5_s10 vdw", "run_b3_rebound vdw", "run_b4_y",
                                                       "run_b3_rebound ideal 300", "run_b6_rb_y", "run_b5_s10 ideal", "run_h2_full vdw extra")
             + [red(d17, "analyze_floor", "../data/b3_analysis_out.md")] + [red(d17, f"analyze_b{i}", f"../data/b{i}_analysis_out.md") for i in (1, 2, 4, 5, 6)] + seq(d17, "fig9_v2")),
    "WP20": (["WP17"], 5, seq(d20, "run_wp20 A S", "run_wp20 D C B --workers 5", "analyze_wp20", "fig_wp20", "test_eos20")),
    "WP18b": (["WP12", "WP17"], 2, seq(d18b, "check_ideal", "run_new A B C", "run_new_D E D") + [red(d18b, "analyze_stab", "../data/analysis_stab_out.md")]
              + [S(d18b, "fig9_v3.py"), S(d18b, "fig10b_v3.py", env={"CRIT": "Tmax"}), S(d18b, "fig10b_v3.py", env={"CRIT": "Tc"})]),
    "WP19": (["WP18b", "WP17", "WP18a"], 1, [red(d19, "analyze_Tc", "../data/summary_Tc.md"), red(d19, "numbers_Tc", "../data/numbers_Tc.md")] + seq(d19, "fig9_Tc", "fig10_Tc", "fig13_simple")),
    "WP24": ([], 1, seq(d24, "s2_collapse_states", "s3a_validate", "s3b_compare", "s5_summary")),
    "WP26": ([], 1, seq(d26, "tab_coupled_c1")),
    "WP27": ([], 4, seq(d27, "hc_casi", "hc_insieme", "hc_pavimento")),
    "WP15": (["WP2", "WP2b", "WP2c"], 1, seq(d15, "analisi_regione", "fig_S6")),
    "WP25": (["WP2", "WP2b", "WP2c", "WP15", "WP11"], 1, seq(d25, "analisi_banda", "analisi_extra")),
}


def resolve(step):
    """interprete: pandas -> base, altrimenti cantera-env (si guardano lo script e i moduli locali che importa)"""
    if step["script"] == "-m":
        return step["py"]
    p = step["cwd"] / step["script"]
    if step["py"]:
        return step["py"]
    seen, todo = set(), [p]
    while todo:
        f = todo.pop()
        if f in seen or not f.exists():
            continue
        seen.add(f)
        t = f.read_text(encoding="utf-8", errors="ignore")
        if re.search(r"^\s*(import pandas|from pandas)", t, re.M):
            return BP
        for m in re.findall(r"^\s*(?:from|import)\s+([A-Za-z_]\w*)", t, re.M):
            for base in (p.parent, p.parent.parent):
                if (base / f"{m}.py").exists():
                    todo.append(base / f"{m}.py")
    return CT


def environment():
    env = dict(os.environ)
    env.pop("CAVBUBBLE_ROOT", None)
    env.pop("WP2_PYTHON", None)
    env.update(PYTHONPATH=str(W / "_guard"), PYTHONUTF8="1", PYTHONIOENCODING="utf-8", PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1",
               OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", MPLBACKEND="Agg", CAV_WORK=str(CAVW))
    return env


def check():
    bad = 0
    for name, (deps, wt, steps) in TASKS.items():
        assert all(d in TASKS for d in deps), (name, deps)
        assert wt <= MAXW
        for s in steps:
            p = s["cwd"] / s["script"]
            if s["script"] == "-m":
                p = s["cwd"] / Path(*s["args"][0].split(".")).with_suffix(".py")
            if not p.exists():
                print("MANCA", name, p.relative_to(W))
                bad += 1
            if s["out"] and not (s["cwd"] / s["out"]).parent.exists():
                print("cartella di uscita assente", name, s["out"])
    print("campagne", len(TASKS), "passi", sum(len(t[2]) for t in TASKS.values()), "mancanti", bad)
    return bad


lock = threading.Condition()
used = 0
status = {}


def save_status():
    tmp = LOGS / "status.tmp"
    tmp.write_text(json.dumps(status, indent=1), encoding="utf-8")
    for _ in range(20):
        try:
            os.replace(tmp, LOGS / "status.json")
            return
        except PermissionError:
            time.sleep(0.2)


def guard_lines():
    f = LOGS / "guard.log"
    return len(f.read_text(encoding="utf-8", errors="ignore").splitlines()) if f.exists() else 0


def run_task(name):
    global used
    deps, wt, steps = TASKS[name]
    st = status[name]
    ok = True
    for i, s in enumerate(steps):
        k = f"{i:02d} {s['script'] if s['script'] != '-m' else s['args'][0]} {' '.join(s['args'])[:60] if s['script'] != '-m' else ''}".strip()
        if st["steps"].get(k, {}).get("rc") == 0:
            continue
        py = resolve(s)
        if py == BASH:
            cmd = [BASH, s["script"], *s["args"]]
        elif s["script"] == "-m":
            cmd = [py, "-u", "-m", *s["args"]]
        else:
            cmd = [py, "-u", str(s["cwd"] / s["script"]), *s["args"]]
        env = environment()
        env.update(s["env"])
        log = LOGS / f"{name}__{i:02d}.log"
        t0 = time.time()
        with lock:
            st["steps"][k] = dict(rc=None, started=time.strftime("%d %H:%M:%S"))
            st["now"] = k
            save_status()
        try:
            with open(log, "w", encoding="utf-8", errors="replace") as fh:
                if s["out"]:
                    with open(s["cwd"] / s["out"], "w", encoding="utf-8", newline="") as out:
                        rc = subprocess.run(cmd, cwd=s["cwd"], env=env, stdout=out, stderr=fh, creationflags=subprocess.CREATE_NO_WINDOW).returncode
                else:
                    rc = subprocess.run(cmd, cwd=s["cwd"], env=env, stdout=fh, stderr=subprocess.STDOUT, creationflags=subprocess.CREATE_NO_WINDOW).returncode
            if s["script"] == "regen_data.py" and re.search(r"^ERR ", log.read_text(encoding="utf-8", errors="ignore"), re.M):
                rc = 99
        except Exception as e:  # noqa: BLE001
            rc = f"{type(e).__name__}: {e}"
        with lock:
            st["steps"][k].update(rc=rc, minutes=round((time.time() - t0) / 60, 2))
            st["guard_lines"] = guard_lines()
            save_status()
        if rc != 0:
            ok = False
            break
    with lock:
        st["state"] = "ok" if ok else "failed"
        st.pop("now", None)
        used -= wt
        save_status()
        lock.notify_all()


def main():
    global used
    LOGS.mkdir(exist_ok=True)
    old = json.loads((LOGS / "status.json").read_text(encoding="utf-8")) if (LOGS / "status.json").exists() else {}
    for n in TASKS:
        status[n] = old.get(n, {"steps": {}})
        status[n]["state"] = "ok" if status[n].get("state") == "ok" else "waiting"
    (LOGS / "driver.pid").write_text(str(os.getpid()))
    threads = {}
    with lock:
        while True:
            for n, (deps, wt, _) in TASKS.items():
                if status[n]["state"] != "waiting":
                    continue
                if any(status[d]["state"] in ("failed", "blocked") for d in deps):
                    status[n]["state"] = "blocked"
                    continue
                if all(status[d]["state"] == "ok" for d in deps) and used + wt <= MAXW:
                    used += wt
                    status[n]["state"] = "running"
                    threads[n] = threading.Thread(target=run_task, args=(n,))
                    threads[n].start()
            save_status()
            if not any(status[n]["state"] in ("running", "waiting") for n in TASKS):
                break
            lock.wait(timeout=30)
    for t in threads.values():
        t.join()
    summary = {s: [n for n in TASKS if status[n]["state"] == s] for s in ("ok", "failed", "blocked")}
    (LOGS / "done.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print(summary)


if __name__ == "__main__":
    if "--check" in sys.argv:
        for name, (_, _, steps) in TASKS.items():
            print(name, " | ".join(f"{s['script']}[{'BP' if resolve(s) == BP else 'CT' if resolve(s) == CT else 'sh'}]" for s in steps)[:400])
        sys.exit(1 if check() else 0)
    main()
