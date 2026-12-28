# cavbubble — single-bubble model of cavitation-driven CO₂ / H₂O activation

Self-contained Python implementation of the model used in the manuscript *"Cavitation-driven CO₂ activation in a single-bubble model: validation against sonochemical experiments and extension to hydrodynamic forcing"* (Capocelli, Facchino, De Falco). It reproduces the main numerical results of the paper: bubble dynamics under acoustic or hydrodynamic forcing, GRI-Mech 3.0 chemistry after the collapse (frozen, imposed-rebound, adiabatic, equilibrium) and fully coupled kinetics, and the energy metrics.

(Note: comments and docstrings in the code are in Italian; this README and `docs/MODEL.md` are in English.)

## Contents

```
cavbubble/            the model (importable package)
  properties.py       constants, molecular data (Ar, N2, H2O, CO2), liquid, vapour pressure
  transport.py        Chapman-Enskog transport, Wilke/Blanc mixing rules, Einstein-oscillator thermodynamics
  forcing.py          acoustic and hydrodynamic (venturi-type) pressure P_inf(t)
  dynamics.py         Bubble class: Keller-Miksis + water-vapour exchange + thermal layer; modes einstein / nasa / coupled
  chemistry.py        post-collapse GRI-Mech 3.0 chemistry (Cantera): frozen, replay, adiabatic, TV/UV equilibrium
  energy.py           energy per collapse, kWh per kg requirements, implied bubble density
  __main__.py         command-line one-liner:  python -m cavbubble --f 26.5 --PA 1.2 --R0 4.5 --y 0.2
examples/             six scripts that reproduce the main results (see below)
tests/                regression test against the MATLAB reference runs of the paper + physics checks
reference_data/       MATLAB reference results (RelTol 1e-8) used by the regression test; coupled-kinetics reference
docs/MODEL.md         equations, assumptions, numerical settings
environment.yml       conda environment (python, numpy, scipy, cantera)
```

## Installation

```
conda env create -f environment.yml
conda activate cavbubble
```
Requirements: Python ≥ 3.10, NumPy, SciPy, Cantera ≥ 3.0 (the replay treatment uses `ExtensibleIdealGasReactor`). No other dependency; `matplotlib` is optional for your own plots.

## Quick start

```python
from cavbubble import Bubble, mix, post_collapse

bubble = Bubble(mix(0.2), 4.5e-6, f_kHz=26.5, PA_atm=1.2)          # Ar-CO2 (y = 0.2), R0 = 4.5 um
res = bubble.solve(n_cycles=5)                                       # RelTol 1e-8 (the tolerance used for all results of the paper)
print(res.T.max(), res.P.max(), res.R.max() / res.R[0])              # 5103 K, 2.13 GPa, 6.93
print(post_collapse(res.profile(), "frozen")["mol_CO"])              # 2.11e-15 mol per collapse
```
Modes of `Bubble(..., mode=...)`:
* `"einstein"` (default): 4 species, Einstein-oscillator internal energy, no chemistry; chemistry is applied afterwards with `post_collapse` (frozen = upper bound, replay = lower bound of the persistent products).
* `"nasa"`: 53 GRI-Mech species with NASA thermodynamics (capped at 5000 K), chemistry off.
* `"coupled"`: as `"nasa"` with the GRI-Mech kinetics coupled to the dynamics (reaction heat, mole change). ≈ 30 s per case.

Main parameters: `comp` = initial mole fractions `[Ar, N2, H2O, CO2]`; `R0` (m); acoustic forcing (`f_kHz`, `PA_atm`, static pressure `P0`) or a user function `forcing(t)` (e.g. `hydrodynamic_profile(...)`); `T_liquid` (K); `beta` = vapour-supply factor (0 no exchange, 1 base, ≥ 10 towards equilibrium); `P_init` = pressure at which the nucleus is in equilibrium (hydrodynamic cases).

## Reproducing the main results

| Script | What it reproduces | Paper section |
|---|---|---|
| `examples/01_reference_case.py` | reference bubble (26.5 kHz, 1.2 atm): dynamics, bubble content at collapse, all chemical treatments (`--coupled` adds the coupled kinetics) | 3.1, 3.4 |
| `examples/02_henglein_co2_sweep.py` | CO maximum at y = 0.20 (1.0 mol% in the gas for S = 26) and H₂ halved at y ≈ 0.12 (0.5 mol%) | 3.2 |
| `examples/03_optimum_radius.py` | optimum radius for H₂ at 140/355/1000 kHz (13/5/2.25 µm vs 13.25/4.8/1.6 µm) | 3.3 |
| `examples/04_vapour_supply.py` | effect of the vapour-supply factor; CO/H₂ ratio (0.54, 1.6, ≈260 for β = 0.1, 1, 10 vs 1.72 measured) | 3.2 |
| `examples/05_hydrodynamic_cavitation.py` | CO per pass versus R₀ and inlet pressure; activation threshold in the turbulent fluctuation | 3.6 |
| `examples/06_energy_matched.py` | energy requirement at matched frequency (≈ 1.4e4 kWh/kg CO₂ → CO at 300 kHz) and implied bubble density | 3.7 |
| `examples/07_gas_exchange_composition.py` | steady bubble composition from dissolved-gas exchange (Henglein, 300 kHz): CO₂ enrichment S ≈ 2–9 instead of 26 (`cavbubble.gasexchange`, five-species bubbles with H₂) | 3.2 |

Outputs are written to `examples/output/` (CSV). Sweeps run in parallel on all cores but two.

## Verification

```
python tests/test_physics.py                 # cv = du/dT, classical limits, mass/element conservation, beta = 0
python tests/test_regression.py              # 9 cases vs the MATLAB runs of the paper (agreement <= 0.1%, tolerance 0.5-1%)
python tests/test_regression.py --coupled    # adds the coupled kinetics (~1 min)
```
`reference_data/matlab_reference.csv` holds the MATLAB (`ode15s`, RelTol 1e-8) results for 9 representative cases: acoustic reference bubbles (Ar, N₂, CO₂-rich), Henglein (y = 0.2 and 0), Merouani–Hamdaoui optimum, Kerboua 20 kHz, β = 0.1 and one hydrodynamic case. Observed agreement with the Python model: ≤ 0.01% on temperature, radius and pressure, ≤ 0.1% on yields.

## Numerical notes (important)

* **Tolerance.** Peak temperatures of strongly collapsing bubbles, in particular hydrodynamic nuclei below 5 µm, change by up to 34% between RelTol 1e-5 and 1e-8. Use `rtol=1e-8` (default). Convergence was checked down to 1e-10 on representative cases.
* **Irregular dependence on R₀ and frequency is physical** for strongly driven bubbles (sawtooth T_max(R₀), see Supplementary Fig. S5 of the paper): the number of collapses per cycle changes.
* **Thermodynamic range.** GRI-Mech NASA polynomials are fitted for 200-3500 K and are unphysical above ≈ 5000 K; the `nasa`/`coupled` modes use them capped at `tcap = 5000` K. The `einstein` mode saturates at the classical limit.
* **Replay chemistry** resamples the trajectory to 1500 points (`chemistry.N_RESAMPLE`); it reproduces the raw-trajectory result within 0.03% and avoids integrator failures. Hot bubbles of 1 µm (≈ 15000 K) can still fail in `replay`.
* **Collapse selection.** Acoustic cases: global minimum radius among the points with at least 100 ns of trajectory afterwards. Hydrodynamic cases (several collapses per pass): use `how="max_temperature"`.

## Where the model does not work (validity range)

The bubble dynamics never fail; only the post-collapse chemistry can. Of 2195 chemistry evaluations behind the paper, 97 (4%) failed:
* `frozen` (26 failures): collapse temperatures above ≈ 12000-13000 K with little vapour, i.e. dry or nearly dry nuclei of ≈ 1 µm at 300 kHz / 3.2 bar (Henglein with R₀ = 1 µm, y ≤ 0.1), Harada at 3.2 atm (y ≤ 0.07) and the dry-bubble vapour tests (β = 0, 10, 1000 at y ≤ 0.05).
* `replay` (71 failures): the same hot bubbles, plus cases with less than 100 ns of trajectory after the strongest collapse (hydrodynamic cases without turbulence, threshold cases) and a few 2-4 µm bubbles at 300 kHz (CVODE step limit).
`post_collapse` raises an error in these cases; the examples skip them. Use R₀ ≳ 2 µm at 300 kHz / 3.2 bar, or accept `frozen` only, and do not extrapolate the chemistry to T ≳ 12000 K (the NASA polynomials of GRI-Mech are fitted up to 3500 K).

## Limitations (see Section 3.8 of the paper)

Single spherical bubble, ideal gas, ambient-temperature transport coefficients, first-order liquid compressibility, only water exchanges mass, no latent heat charged to the bubble, no liquid-phase chemistry, no bubble-bubble interaction; GRI-Mech 3.0 not validated at collapse pressures. The CO₂/Ar solubility ratio used to map the gas composition to the bubble composition (`bubble_composition_from_gas`) is approximate; the alternative, an explicit exchange of the dissolved gases with a Henry-law interface (`cavbubble.gasexchange`, Einstein mode only), gives a weaker CO₂ enrichment and depends on the interface pressure cap, R₀ and the cycles averaged (±20%). The bubble may also contain H₂ (five-species mode, `bubble_composition_dissolved`); it has not been validated against experiments.

## Origin and history

The dynamics follow the MATLAB model of Pandit and co-workers (first-order Keller-Miksis form, `SCM_*` files). The energy closure was corrected (energy equation written with u_i, flow enthalpies, initial pressure, CO₂ bending mode counted twice) and the code was re-implemented in Python, verified against the corrected MATLAB version (this folder's `reference_data`), and extended with the vapour-supply factor, the hydrodynamic profile and the coupled kinetics. Earlier versions of the model, manuscripts and analysis scripts are archived in `../ARCHIVIO_versioni_vecchie/` (see its `INDICE.md`).
