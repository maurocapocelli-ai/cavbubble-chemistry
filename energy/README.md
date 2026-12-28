# Energy assessment and calculations of the revision (version 1.1.0)

This folder holds the scripts and outputs behind the energy results of the article and the calculations added in revision:
- the cost-floor map;
- Figs. 10, 12 and 13;
- Table 6 and Supplementary Tables S8 and S11;
- rebound and coupled kinetics at the calibrated vapour-supply factor β;
- the comparison with Colussi et al. (1998);
- Hertz–Knudsen evaporation at the calibrated accommodation coefficient α_m.

## Two ways to check the results

| script | what it does | needs | time |
|---|---|---|---|
| `python energy/reproduce_numbers.py` | recomputes 41 groups of numbers from the archived outputs and compares them with the values printed in the article. These are the values of Table S11, Fig. 12, Table 6 and Table S8, including the Hertz–Knudsen floors. Output: `reproduce_numbers_out.md` | Python standard library | seconds |
| `python energy/check_rerun.py` | checks that the model copies used for the revision runs are byte-identical to `../cavbubble.py` and `../cavbubble_evap.py`. It then reruns three archived cases with the model of this repository (the lowest van der Waals frozen floor, a Fig. 13 case at β = 0.55 and a Hertz–Knudsen floor at α_m = 0.13) and compares every field with the archived rows | NumPy, SciPy, Cantera | 1–3 min |

On the authors' machine (Windows 11, Python 3.10, NumPy 2.2.6, SciPy 1.15.3, Cantera 3.2.0):
- all 41 groups of numbers agree with the article within the rounding of the printed values;
- the three rerun cases agree bit for bit (relative difference 0), apart from the recorded wall-clock times.

## Where each result comes from

All paths are relative to `energy/archive/`. `REV` = `W30/paper_2026/2_revisione_R1/revisione_CEJ`; `R2` = `paper_2026/4_revisione_R2`.

| article item | runs (scripts) | outputs used | analysis |
|---|---|---|---|
| Cost-floor map, CO₂ and H₂, ideal gas | `REV/wp3_energia/run_grid.py`, `run_refine.py`, `run_coupled.py` | `REV/wp3_energia/data/floor_*.csv`, `refine.csv` | `a2_floor.py`, `a2b_floor_refined.py` |
| Cost-floor map, van der Waals gas (final map) | `REV/wp3b_pavimento_vdw/script/run_main.py`, `REV/wp12_mappa_vdw/script/run_pass1.py`, `run_chain.py`, `run_h2.py`, `REV/wp17_vdw_esteso/script/run_h2_full.py`, `run_b3_rebound.py`, `run_b4_y.py` | `REV/wp17_vdw_esteso/data/map_vdw_vs_ideal.csv`, `floor_by_frequency_vdw.csv`, `b1_h2_map.csv`, `b1_h2_minima.csv` | `REV/wp17_vdw_esteso/script/analyze_floor.py`, `analyze_b1.py`, `analyze_b4.py` |
| Supplementary Table S11 | as above | `floor_by_frequency_vdw.csv`, `b1_h2_map.csv`; `REV/wp3_energia/data/floor_refined_by_frequency.csv` for the values at y = 0.1 | `reproduce_numbers.py` |
| Fig. 10 (median energy requirement) | `W30/paper_2026/3_dati_e_script_analisi/script/population_sweeps.py` (ideal gas), `REV/wp18b_stabilita_fig9b_10b/script/run_new.py`, `run_new_D.py` (van der Waals) | `.../data/pop_map.csv`, `REV/wp12_mappa_vdw/data/*`, `REV/wp18b_stabilita_fig9b_10b/data/new_*.csv` | `REV/wp19_criterio_Tc/script/analyze_Tc.py` → `data/fig10a_grid_Tc.csv`, `fig10b_Tc.csv`, `summary_Tc.md`; figure `REV/figure_R1/final/script/fig10_final_v3.py` |
| Fig. 12 | `REV/wp23_coupled_floor/script/run_batch.py` | `REV/wp23_coupled_floor/data/results_main.jsonl`, `results_yvar2.jsonl` | figure `R2/figure_R2/script/fig12_R2.py` |
| Fig. 13 | `R2/calcoli/c3_beta_calibrato/script/run_c3.py fig13` (and `main`, `grid`, `yvar`) | `R2/calcoli/c3_beta_calibrato/data/results_*.jsonl`; β = 1 from `REV/wp23_coupled_floor/data/`; `REV/wp17_vdw_esteso/data/floor_by_frequency_vdw.csv`; measured points from `.../3_dati_e_script_analisi/data/energy_matched.csv` | figure `R2/figure_R2/script/fig13_R2.py` (β windows in `beta_win.py`); data `R2/figure_R2/data/fig13_R2_data.csv` |
| Table 6: equation of state | `REV/wp20_eos/script/run_wp20.py` (`cavbubble_eos.py`) | `REV/wp20_eos/data/C*.csv` | `analyze_wp20.py` |
| Table 6: mechanism and thermodynamic data | `REV/wp14_B1_meccanismi/script/run_wp14.py` | `REV/wp14_B1_meccanismi/data/summary_floor_mech.csv` and `floor_mech_*.csv` | `analyze_wp14.py` |
| Table 6: radial equation (Gilmore) | `REV/wp16_B4_gilmore_pavimento/script/run_wp16.py` (Gilmore patch in `REV/wp10_gilmore/script/patch_dyn.py`) | `REV/wp16_B4_gilmore_pavimento/data/summary_stats.csv`, `compare_*.csv` | `analyze_wp16.py` |
| Table 6: transport coefficients | `REV/wp11_trasporto_T/script/run_all.py`, `run_floor_beta.py` (package `cavbubble_T`) | `REV/wp11_trasporto_T/data/floor_beta.jsonl` | `floor_beta_table.py` → `floor_beta_table.md` |
| Table 6: post-collapse chemistry; Table S8: rebound and coupled at the calibrated β | `R2/calcoli/c3_beta_calibrato/script/run_c3.py` with `main`, `grid`, `yvar`, `refh2` (cases of `jobs.py`, identical to wp23) | `R2/calcoli/c3_beta_calibrato/data/results_*.jsonl`; β = 1 from `REV/wp23_coupled_floor/data/` | `analyze_c3.py`, `numbers_r2.py` → `numbers_r2.md`; `reproduce_numbers.py` |
| Table 6: CO₂ fraction | `REV/wp17_vdw_esteso/script/run_b4_y.py` | `REV/wp17_vdw_esteso/data/b4_y_variants.csv` | `analyze_b4.py` → `b4_analysis_out.md` |
| Table S8: series closure (α_m ≥ 1) | `REV/wp22_evaporazione/script/run_floor.py` | `REV/wp22_evaporazione/data/floor_*.jsonl` | `analyze_floor.py` → `analysis_floor.md` |
| Table S8: Hertz–Knudsen at α_m = 0.07 and 0.13 | `R2/calcoli/c9_hk_alpha/script/run_c9.py` with `top12`, `fig10`, `h2` | `R2/calcoli/c9_hk_alpha/data/floor_*.jsonl` | `reproduce_numbers.py` |
| Section 3.2.2: comparison with Colussi et al. (1998) | `R2/calcoli/c1_colussi/script/run_c1.py` with `hen`, `col`, `cpl`, `hen8` | `R2/calcoli/c1_colussi/data/*.jsonl` | `analyze_c1.py`, `analyze_hen8.py` → `analysis_c1.md`, `analysis_hen8.md` |

## About the archive

- **As run.** The archive holds the scripts and outputs exactly as they were run, unchanged. It keeps the folder structure of the authors' project (`W30/...` for the recomputation of the first revision, `paper_2026/4_revisione_R2/...` for the second), so the relative paths between the folders still resolve. `MANIFEST.csv` lists every file with its size and MD5.
  - Many comments, notes and column names are in Italian.
  - The scripts were written for the authors' machine: the interpreter paths in `W30/_guard/run_all.py`, `c1_lib.py` and `wp22_lib.py` are absolute.
  - Some campaigns were launched from folders that are not included (see below).
- **How the runs were made.** All W30 outputs were recomputed in one pass (27–28 Nov 2026) by `W30/_guard/run_all.py`, whose `TASKS` table lists every command in order. The logs of that pass are in `W30/_logs/`.
- **Model code.** The revision runs (`R2/calcoli/*`) and the coupled-floor runs (`REV/wp23_coupled_floor`, `REV/wp22_evaporazione`) use copies of `cavbubble.py` and `cavbubble_evap.py`. These copies have the same code as this repository; the R2 copies are byte-identical, as `check_rerun.py` verifies.
  - The older campaigns of the first revision used the authors' package versions of the same equations:
    - `W30/03_MODELLO/B_pacchetto_completo/cavbubble` (ideal gas);
    - `REV/wp1_fisica/codice/cavbubble` (van der Waals);
    - variants in `wp10`, `wp11`, `wp14` and `wp16` for Gilmore, transport and mechanisms;
    - `REV/wp20_eos/script/cavbubble_eos.py` for the equations of state.
  - Where the same case was run with both, the floors agree to all printed digits. For example, the lowest van der Waals floor is 19.519030131476846 kWh/kg in the outputs of wp12, wp14, wp16, wp17, wp20 and wp23, and `check_rerun.py` reproduces it with `../cavbubble.py`.
- **Not included:**
  - the mechanism files of AramcoMech 3.0 and USC Mech II (not redistributable; see `../mechanisms/README.md`), so the wp14 runs with these mechanisms need them;
  - trajectories (`.npz`);
  - logs of the runs made before the recomputation;
  - working figures and internal notes;
  - the campaigns that do not enter the energy results (calibration of the first revision, gas sweeps, hydrodynamics, Authier et al.).
  - `population_sweeps.py` and the wp3 scripts load the ideal-gas package through a link (`MODELLO_CAVITAZIONE`) of the authors' tree. To rerun them, point that path to `W30/03_MODELLO/B_pacchetto_completo`.
