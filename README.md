# cavbubble

Single-bubble model of cavitation-driven H2 production and CO2 activation: Keller–Miksis dynamics of an Ar/N2/H2O/CO2 bubble in water, water-vapour exchange and heat conduction through boundary layers, ideal or van der Waals gas, and GRI-Mech 3.0 chemistry (Cantera) after the collapse. The model is one file, `cavbubble.py` (SI units).

This repository (https://github.com/maurocapocelli-ai/cavbubble-chemistry; archived at Zenodo, all versions (resolves to the latest version): https://doi.org/10.5281/zenodo.24786870; version 1.0.0: https://doi.org/10.5281/zenodo.24786871) holds the model, the scripts that reproduce the main results and the comparisons with experiments and published models, and (from version 1.1.0) the scripts and outputs of the energy assessment and of the calculations added in revision, of

> M. Capocelli, M. Facchino, M. De Falco, M. Prisciandaro, *Cavitation-driven H2 production and CO2 activation in a single-bubble model: calibration against sonochemical data and energy assessment*, Chemical Engineering Journal (2026) [volume, pages and DOI to be inserted].

The energy assessment (cost-floor map, Figs. 10, 12 and 13, Table 6, Supplementary Tables S8 and S11) and the calculations added in revision (rebound and coupled kinetics at the calibrated β, comparison with Colussi et al. 1998, Hertz–Knudsen evaporation at the calibrated α_m) are in `energy/` (see `energy/README.md`).

## Install and test

```bash
conda env create -f environment.yml && conda activate cavbubble      # or: pip install -r requirements.txt
python tests/test_cavbubble.py                                        # 13 quick tests, about 10 s to 1 min
```

Tested with Python 3.10, NumPy 2.2.6, SciPy 1.15.3 and Cantera 3.2.0 on Windows 11. Cantera 3.0 or later is required. The tests compare trajectories bit for bit, which holds for the same platform and versions; on another machine use `CAVBUBBLE_RTOL=1e-6 python tests/test_cavbubble.py`.

## Use

```python
from cavbubble import Bubble, mix, post_collapse, collapse_flags
res = Bubble(mix(0.2), 4.5e-6, f_kHz=26.5, PA_atm=1.2, eos="vdw").solve(n_cycles=5)      # Ar-CO2, y = 0.2; R0 in metres
print(res.T.max(), res.P.max(), collapse_flags(res)["nonphysical"])
print(post_collapse(res.profile(), "frozen", density_from="V")["mol_CO"])               # mol of CO per bubble and collapse
```

- `Bubble(comp, R0, f_kHz, PA_atm, T_liquid, beta, eos, mode)`: `comp` = mole fractions [Ar, N2, H2O, CO2] of the dry nucleus; `beta` = vapour-supply factor (1 = base value); `eos` = `ideal` (default), `hardcore`, `vdw`, `cs` or `pr`; `mode` = `einstein` (default), `nasa` or `coupled` (kinetics coupled to the dynamics).
- `post_collapse(profile, mode)`: `frozen` (state of the radius minimum held for 100 ns; in all cases computed it gives the largest yields) or `rebound` (temperature and volume of the following expansion imposed, closed system). `density_from="V"` starts the chemistry from the real density of the bubble. The chemistry is always an ideal-gas mixture.
- `collapse_flags(result)`: wall Mach number, gas density against liquid density and excluded volume at the collapse, to flag states where the model is not valid.
- `python cavbubble.py --help` lists the built-in examples (reference bubble, Table 3, Henglein scan).

## Hertz–Knudsen evaporation (`cavbubble_evap.py`)

`cavbubble_evap.py` is `cavbubble.py` with an optional non-equilibrium water exchange: `vapour="beta"` (default, identical bit for bit to `cavbubble.py`), `"hks"` (Hertz–Knudsen flux at the wall with accommodation coefficient `alpha_m`) or `"hksd"` (interface resistance in series with the diffusion layer).

```python
import cavbubble_evap as cb
r = cb.Bubble(cb.mix(0.2), 4.5e-6, f_kHz=26.5, PA_atm=1.2, T_liquid=300.0, vapour="hks", alpha_m=0.13).solve(n_cycles=5)
```

In the article, β = 1 corresponds to `alpha_m` of about 0.13, and the CO/H2 ratio of Henglein (1.72 ± 21%) selects `alpha_m` = 0.06–0.14. `python tests/test_cavbubble_evap.py` (about 1 min) checks the module.

## Reproducing the results

Run from this folder. Each script prints the comparison, and writes tables and a figure to `data/results/` (the files there are the output of the last run). They need only NumPy, SciPy, Cantera and Matplotlib, and use all cores but two (`CAVBUBBLE_WORKERS=n` to change).

| script | content | article |
|---|---|---|
| `examples/fig1_reference_bubbles.py` | three reference bubbles (Ar–CO2, N2–CO2, CO2-rich; 26.5 kHz, 1.2 atm, R0 = 4.5 μm), ideal and van der Waals gas | Fig. 1, Table 3 |
| `examples/fig3_fig4_henglein.py` | calibration on Henglein (300 kHz, 3.18 atm): CO and H2 against the CO2 fraction, and CO/H2 ratio against the vapour-supply factor β | Figs. 3 and 4b |
| `examples/fig5_merouani.py` | first collapse against Merouani et al.: temperature and water fraction, 20–1100 kHz | Fig. 5a,b |
| `examples/fig6_h2_comparisons.py` | optimum radius for H2 against Merouani and Hamdaoui; H2 in 50 μs against Kerboua et al. | Fig. 6 |

Values of the literature used in the comparisons are in `data/literature/` (digitized from the figures and tables of the sources: cite the original works). The coupled kinetics of Figs. 3 and 4b and the panels 5c,d are not run by these scripts.

Agreement of the scripts with the article (all runs on the version of this repository):

- Table 3: the six cases agree in T_max (1 K), P_max (0.01 GPa) and gas density (1 kg/m3).
- Henglein, β = 1: CO/H2 ratio 1.56 (ideal gas, frozen) and 1.72 (van der Waals, actual density) against 1.57 and 1.66–1.80 in the article, 2.5–2.8 with rebound chemistry; H2 halved at y = 0.12–0.13 (frozen) and 0.05 (rebound). The ratio of 1.72 measured by Henglein (± 21%) selects β = 0.3–1.3 over the chemistry schemes and gas laws (Supplementary Table S6). The CO maximum is read on a grid of 0.05 in y.
- Merouani et al.: radius ratio R_max/R0 within 3%; T_max ratio 1.02 and 0.93 at 140 and 213 kHz, 0.62–0.80 from 355 kHz, 0.65 at 20 kHz.
- Optimum radius for H2 (frozen, rebound): 13–14, 5 and 2.25 μm at 140, 355 and 1000 kHz, against 13.25, 4.8 and 1.6 μm; H2 in 50 μs from orders of magnitude below to above Kerboua et al.

## Energy assessment and revision calculations (`energy/`, version 1.1.0)

```bash
python energy/reproduce_numbers.py     # energy numbers of the article from the archived outputs (standard library, seconds)
python energy/check_rerun.py           # reruns three archived cases with cavbubble.py / cavbubble_evap.py and compares them (1-3 min)
```

`energy/archive/` holds the scripts and outputs as they were run, with a file list and MD5 sums (`MANIFEST.csv`). `energy/README.md` maps each figure and table to its scripts and outputs.

## Changes

- **1.1.0:** added `energy/`, which holds:
  - the scripts and outputs of the energy assessment;
  - the calculations of the second revision of the article;
  - `reproduce_numbers.py` and `check_rerun.py`.
  - README updated. `cavbubble.py` and `cavbubble_evap.py` are unchanged (byte-identical to 1.0.0), so their docstrings keep the wording of 1.0.0 ("upper bound" for the frozen chemistry, "lower bound" for the rebound). The article now says that frozen chemistry gives the largest yields in all cases computed.
- **1.0.0:** model, tests and scripts for Figs. 1, 3–6 and Table 3.

## Mechanisms

GRI-Mech 3.0 comes with Cantera. AramcoMech 3.0 and USC Mech II, used for checks in the article, are not redistributed (`mechanisms/README.md`).

## Limits

- Transport and kinetics are ideal-gas expressions whatever the equation of state of the dynamics; the van der Waals constants of radicals are estimates; none of the equations of state is validated at 5000 K and 1–2 GPa.
- GRI-Mech 3.0 is used outside its range of validation (`mech="gri30_highT"` extends only the thermodynamics).
- Keller–Miksis is first order in the wall Mach number; use `collapse_flags`.
- Results at the densities of the strongest collapses are a sensitivity of the model, not a prediction.
- `cavbubble.py` also contains the Carnahan–Starling and Peng–Robinson equations, a venturi pressure history (`coherent_profile`, exploratory, not validated) and the energy functions of the article; they are not used by the scripts above.

## Citation and license

Cite the article and this repository (`CITATION.cff`). MIT license (`LICENSE`).
