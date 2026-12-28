## Failures of the coupled integrations

0 of 135 runs with a problem: none

NASA cap active (coupled Tmax > 5000 K): 9 runs: ['b|vdw|300|3.18|5|H2', 'b|ideal|300|3.18|5|CO', 'b|ideal|300|3.18|5|H2', 'g|vdw|150|2.0|3|y0.2', 'g|vdw|200|2.0|3|y0.2', 'g|vdw|200|2.5|3|y0.2', 'g|vdw|300|2.5|3|y0.2', 'g|vdw|300|3.2|3|y0.2', 'a|vdw|500|2.0|3|y0.05']

Strongest collapse Tc < 3000 K (not activated): ['d|vdw|ref|CO2-rich y0.9', 'd|ideal|ref|CO2-rich y0.9', 'g|vdw|300|1.5|3|y0.2', 'g|vdw|300|1.5|5|y0.2', 'g|vdw|300|1.5|8|y0.2', 'g|vdw|300|2.0|8|y0.2', 'g|vdw|300|2.5|8|y0.2', 'g|vdw|500|1.5|3|y0.2', 'g|vdw|500|1.5|8|y0.2', 'g|vdw|500|1.5|6|y0.2', 'g|vdw|500|1.5|5|y0.2', 'g|vdw|500|2.0|8|y0.2', 'g|vdw|500|2.0|6|y0.2', 'g|vdw|500|2.0|5|y0.2', 'g|vdw|500|2.5|8|y0.2', 'g|vdw|500|2.5|6|y0.2', 'g|vdw|500|2.5|5|y0.2', 'g|vdw|500|3.2|8|y0.2']


## Twelve best conditions of the vdW map (Ar-CO2, y = 0.2): coupled / frozen and coupled / rebound


**vdw**, 12 conditions (6 periodic, W max/min <= 1.5)

- coupled (full run) / frozen (naive): all n=12: min 5.01, median 11.1, max 61.4; periodic n=6: min 5.69, median 9.31, max 16.8
- coupled (fresh gas, naive) / frozen (naive): all n=12: min 4.79, median 13.4, max 60.9; periodic n=6: min 6.46, median 10, max 24.2
- coupled (fresh gas, per cycle) / frozen (per cycle): all n=12: min 7.78, median 17.7, max 72.3; periodic n=6: min 7.78, median 13.3, max 24.7
- coupled full / rebound (naive): all n=12: min 0.495, median 0.691, max 1.3; periodic n=6: min 0.495, median 0.801, max 1.01
- coupled fresh / rebound (naive): all n=12: min 0.663, median 0.783, max 1.27; periodic n=6: min 0.717, median 0.908, max 1.14
- E coupled full: n=12: min 94.2, median 224, max 1.18e+03; fresh: n=12: min 99.8, median 235, max 1.17e+03; fresh per cycle: n=12: min 168, median 368, max 1.59e+03

**ideal**, 12 conditions (5 periodic, W max/min <= 1.5)

- coupled (full run) / frozen (naive): all n=12: min 2.63, median 5.07, max 13.3; periodic n=5: min 3.45, median 4.9, max 6.45
- coupled (fresh gas, naive) / frozen (naive): all n=12: min 2.51, median 5.65, max 13.3; periodic n=5: min 3.09, median 5.31, max 7.68
- coupled (fresh gas, per cycle) / frozen (per cycle): all n=12: min 3.62, median 7.96, max 34.2; periodic n=5: min 3.62, median 6.15, max 8.4
- coupled full / rebound (naive): all n=12: min 0.644, median 0.998, max 1.57; periodic n=5: min 0.659, median 0.846, max 1.57
- coupled fresh / rebound (naive): all n=12: min 0.642, median 0.89, max 1.42; periodic n=5: min 0.785, median 0.917, max 1.29
- E coupled full: n=12: min 48.9, median 97.5, max 270; fresh: n=12: min 46.6, median 95.7, max 270; fresh per cycle: n=12: min 85.8, median 196, max 764

## Minimum coupled floors over all CO2 conditions computed (top12, y variants, grid, Henglein, reference excluded)


vdw, E_cpl_fresh: 94 conditions; six lowest
| f kHz | PA atm | R0 um | y | E coupled | E frozen (naive) | E frozen (cyc) | E rebound (naive) | ratio c/fz | Mach | phi | W max/min | Tc K | group |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 150 | 1.5 | 6 | 0.10 | 68.1 | 21.8 | 23.4 | 47.1 | 3.13 | 0.32 | 0.39 | 1.49 | 4827 | a_yvar |
| 200 | 2.0 | 5 | 0.20 | 68.6 | 17.7 | 24.6 | nan | 3.89 | 0.53 | 0.59 | 4.21 | 4891 | g_grid |
| 300 | 2.0 | 6 | 0.10 | 86.1 | 14.9 | 19.8 | 84.7 | 5.79 | 0.25 | 0.31 | 1.89 | 4359 | a_yvar |
| 300 | 2.0 | 6 | 0.05 | 86.8 | 23.3 | 29 | 69.7 | 3.73 | 0.24 | 0.28 | 2.11 | 4599 | a_yvar |
| 150 | 1.5 | 6 | 0.05 | 87.4 | 37.7 | 38.9 | 59 | 2.32 | 0.30 | 0.34 | 1.41 | 5074 | a_yvar |
| 500 | 2.0 | 3 | 0.10 | 99.4 | 24.1 | 24.4 | 84.9 | 4.12 | 0.35 | 0.40 | 1.01 | 5286 | a_yvar |

vdw, E_cpl_full: 94 conditions; six lowest
| f kHz | PA atm | R0 um | y | E coupled | E frozen (naive) | E frozen (cyc) | E rebound (naive) | ratio c/fz | Mach | phi | W max/min | Tc K | group |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 200 | 2.0 | 5 | 0.20 | 71.8 | 17.7 | 24.6 | nan | 3.89 | 0.53 | 0.59 | 4.21 | 4891 | g_grid |
| 300 | 2.0 | 6 | 0.05 | 83.2 | 23.3 | 29 | 69.7 | 3.73 | 0.24 | 0.28 | 2.11 | 4599 | a_yvar |
| 300 | 2.0 | 6 | 0.10 | 83.7 | 14.9 | 19.8 | 84.7 | 5.79 | 0.25 | 0.31 | 1.89 | 4359 | a_yvar |
| 500 | 2.0 | 3 | 0.10 | 93.7 | 24.1 | 24.4 | 84.9 | 4.12 | 0.35 | 0.40 | 1.01 | 5286 | a_yvar |
| 300 | 2.0 | 3 | 0.20 | 94.2 | 17.5 | 22.1 | 80.8 | 5.87 | 0.53 | 0.58 | 2.02 | 5080 | a_top12 |
| 300 | 2.5 | 5 | 0.20 | 101 | 22.8 | 24.3 | nan | 4.75 | 0.47 | 0.55 | 1.15 | 4686 | g_grid |

vdw, E_cpl_fresh_cyc: 94 conditions; six lowest
| f kHz | PA atm | R0 um | y | E coupled | E frozen (naive) | E frozen (cyc) | E rebound (naive) | ratio c/fz | Mach | phi | W max/min | Tc K | group |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 150 | 1.5 | 6 | 0.10 | 92.9 | 21.8 | 23.4 | 47.1 | 3.13 | 0.32 | 0.39 | 1.49 | 4827 | a_yvar |
| 150 | 1.5 | 6 | 0.05 | 104 | 37.7 | 38.9 | 59 | 2.32 | 0.30 | 0.34 | 1.41 | 5074 | a_yvar |
| 500 | 2.0 | 3 | 0.10 | 105 | 24.1 | 24.4 | 84.9 | 4.12 | 0.35 | 0.40 | 1.01 | 5286 | a_yvar |
| 500 | 2.0 | 3 | 0.05 | 108 | 41.8 | 42.2 | 70.2 | 2.44 | 0.34 | 0.36 | 1.02 | 5783 | a_yvar |
| 150 | 2.0 | 6 | 0.20 | 127 | 29.7 | 31.7 | nan | 3.49 | 0.60 | 0.64 | 2.36 | 4809 | g_grid |
| 200 | 2.0 | 4 | 0.20 | 129 | 33.8 | 34.6 | nan | 3.47 | 0.65 | 0.64 | 1.50 | 5251 | g_grid |

vdw: lowest E_cpl_fresh among periodic (W max/min <= 1.5), Mach < 1, Tc >= 3000 K conditions: 68.1 at 150 kHz, 1.5 atm, R0 6 um, y 0.1 (frozen naive 21.8, ratio 3.13, Mach 0.32)
vdw also with phi <= 0.5: 68.1 at 150 kHz, 1.5 atm, R0 6 um (ratio 3.13, phi 0.39)

ideal, E_cpl_fresh: 15 conditions; six lowest
| f kHz | PA atm | R0 um | y | E coupled | E frozen (naive) | E frozen (cyc) | E rebound (naive) | ratio c/fz | Mach | phi | W max/min | Tc K | group |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 300 | 2.0 | 3 | 0.20 | 46.6 | 18.6 | 25.9 | 32.8 | 2.51 | 0.63 | 1.68 | 3.46 | 5384 | a_top12 |
| 150 | 1.5 | 6 | 0.10 | 57 | 23.6 | 24.7 | 40.3 | 2.41 | 0.34 | 0.62 | 1.30 | 4840 | a_yvar |
| 200 | 1.5 | 5 | 0.20 | 57.4 | 8.32 | 33.3 | 71.2 | 6.9 | 0.34 | 0.76 | 7.25 | 4162 | a_top12 |
| 300 | 2.0 | 6 | 0.10 | 59.4 | 15.3 | 20.9 | 53.7 | 3.88 | 0.27 | 0.46 | 2.12 | 4375 | a_yvar |
| 150 | 1.5 | 6 | 0.20 | 66.8 | 18.8 | 21.9 | 57.2 | 3.56 | 0.40 | 0.95 | 1.54 | 4377 | a_top12 |
| 300 | 2.0 | 5 | 0.20 | 68.2 | 22.1 | 23.7 | 52.8 | 3.09 | 0.46 | 1.14 | 1.03 | 4615 | a_top12 |

ideal, E_cpl_full: 15 conditions; six lowest
| f kHz | PA atm | R0 um | y | E coupled | E frozen (naive) | E frozen (cyc) | E rebound (naive) | ratio c/fz | Mach | phi | W max/min | Tc K | group |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 150 | 1.5 | 6 | 0.10 | 46.7 | 23.6 | 24.7 | 40.3 | 2.41 | 0.34 | 0.62 | 1.30 | 4840 | a_yvar |
| 300 | 2.0 | 3 | 0.20 | 48.9 | 18.6 | 25.9 | 32.8 | 2.51 | 0.63 | 1.68 | 3.46 | 5384 | a_top12 |
| 300 | 2.0 | 6 | 0.10 | 57.9 | 15.3 | 20.9 | 53.7 | 3.88 | 0.27 | 0.46 | 2.12 | 4375 | a_yvar |
| 200 | 3.2 | 9 | 0.20 | 79 | 29.6 | 70.7 | 61.5 | 2.74 | 0.43 | 1.13 | 3.38 | 4149 | a_top12 |
| 500 | 2.5 | 3 | 0.20 | 80.8 | 23.4 | 24 | 70.2 | 3.52 | 0.52 | 1.33 | 1.04 | 4947 | a_top12 |
| 300 | 2.0 | 5 | 0.20 | 82.8 | 22.1 | 23.7 | 52.8 | 3.09 | 0.46 | 1.14 | 1.03 | 4615 | a_top12 |

ideal, E_cpl_fresh_cyc: 15 conditions; six lowest
| f kHz | PA atm | R0 um | y | E coupled | E frozen (naive) | E frozen (cyc) | E rebound (naive) | ratio c/fz | Mach | phi | W max/min | Tc K | group |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 150 | 1.5 | 6 | 0.10 | 67.5 | 23.6 | 24.7 | 40.3 | 2.41 | 0.34 | 0.62 | 1.30 | 4840 | a_yvar |
| 300 | 2.0 | 5 | 0.20 | 85.8 | 22.1 | 23.7 | 52.8 | 3.09 | 0.46 | 1.14 | 1.03 | 4615 | a_top12 |
| 500 | 2.5 | 3 | 0.20 | 91.1 | 23.4 | 24 | 70.2 | 3.52 | 0.52 | 1.33 | 1.04 | 4947 | a_top12 |
| 300 | 2.0 | 3 | 0.20 | 94.5 | 18.6 | 25.9 | 32.8 | 2.51 | 0.63 | 1.68 | 3.46 | 5384 | a_top12 |
| 150 | 1.5 | 6 | 0.20 | 110 | 18.8 | 21.9 | 57.2 | 3.56 | 0.40 | 0.95 | 1.54 | 4377 | a_top12 |
| 500 | 2.0 | 3 | 0.20 | 134 | 21.5 | 21.8 | 149 | 5.98 | 0.44 | 1.09 | 1.00 | 4597 | a_top12 |

ideal: lowest E_cpl_fresh among periodic (W max/min <= 1.5), Mach < 1, Tc >= 3000 K conditions: 57 at 150 kHz, 1.5 atm, R0 6 um, y 0.1 (frozen naive 23.6, ratio 2.41, Mach 0.34)

## Test of the factor 2-7 (coupled / frozen, same definitions)

- CO2, 12 best conditions, vdW, ratio_fresh_over_frozen: n=12, in [2, 7]: 4, below 2: 0, above 7: 8; min 4.79, median 13.4, max 60.9
- CO2, 12 best conditions, vdW, ratio_full_over_frozen: n=12, in [2, 7]: 4, below 2: 0, above 7: 8; min 5.01, median 11.1, max 61.4
- CO2, 12 best conditions, ideal, ratio_fresh_over_frozen: n=12, in [2, 7]: 8, below 2: 0, above 7: 4; min 2.51, median 5.65, max 13.3
- CO2, 12 best conditions, ideal, ratio_full_over_frozen: n=12, in [2, 7]: 9, below 2: 0, above 7: 3; min 2.63, median 5.07, max 13.3
- CO2, vdW, all 85 conditions with a collapse (top12, y variants, grid), ratio_fresh_over_frozen: n=94, in [2, 7]: 49, below 2: 0, above 7: 45; min 2.32, median 6.69, max 1.1e+03
- CO2, vdW, all 85 conditions with a collapse (top12, y variants, grid), ratio_full_over_frozen: n=94, in [2, 7]: 43, below 2: 0, above 7: 51; min 2.58, median 9.39, max 1.1e+03
- CO2, Henglein, ratio_fresh_over_frozen: n=2, in [2, 7]: 2, below 2: 0, above 7: 0; min 2.14, median 2.54, max 2.93
- CO2, Henglein, ratio_full_over_frozen: n=2, in [2, 7]: 2, below 2: 0, above 7: 0; min 2.22, median 2.76, max 3.3
- H2, 8 minimum conditions + Henglein, vdW, ratio_fresh_over_frozen: n=9, in [2, 7]: 9, below 2: 0, above 7: 0; min 3.18, median 3.37, max 3.82
- H2, 8 minimum conditions + Henglein, vdW, ratio_full_over_frozen: n=9, in [2, 7]: 7, below 2: 0, above 7: 2; min 3.04, median 3.67, max 178
- H2, 8 minimum conditions + Henglein, ideal, ratio_fresh_over_frozen: n=9, in [2, 7]: 9, below 2: 0, above 7: 0; min 3.09, median 3.34, max 3.85
- H2, 8 minimum conditions + Henglein, ideal, ratio_full_over_frozen: n=9, in [2, 7]: 7, below 2: 0, above 7: 2; min 2.97, median 3.65, max 154
- reference Ar y = 0.2, ratio_fresh_over_frozen: n=2, in [2, 7]: 2, below 2: 0, above 7: 0; min 2.39, median 3.39, max 4.4
- reference Ar y = 0.2, ratio_full_over_frozen: n=2, in [2, 7]: 2, below 2: 0, above 7: 0; min 2.47, median 3.51, max 4.55

## Lowest coupled floors at y = 0.2 (vdW), by constraint

- all with a coupled yield: 68.6 (200 kHz, 2.0 atm, R0 5; frozen 17.7; Mach 0.53, phi 0.59, W max/min 4.21); 99.8 (200 kHz, 3.2 atm, R0 9; frozen 20.8; Mach 0.36, phi 0.50, W max/min 4.48); 103 (300 kHz, 2.0 atm, R0 3; frozen 17.5; Mach 0.53, phi 0.58, W max/min 2.02)
- periodic (W max/min <= 1.5): 108 (300 kHz, 2.5 atm, R0 5; frozen 22.8; Mach 0.47, phi 0.55, W max/min 1.15); 117 (300 kHz, 2.5 atm, R0 3; frozen 34.2; Mach 0.74, phi 0.67, W max/min 1.44); 120 (200 kHz, 2.0 atm, R0 8; frozen 20; Mach 0.34, phi 0.46, W max/min 1.19)
- periodic, Mach < 1, phi <= 0.6: 108 (300 kHz, 2.5 atm, R0 5; frozen 22.8; Mach 0.47, phi 0.55, W max/min 1.15); 120 (200 kHz, 2.0 atm, R0 8; frozen 20; Mach 0.34, phi 0.46, W max/min 1.19); 123 (150 kHz, 1.5 atm, R0 6; frozen 17.7; Mach 0.35, phi 0.46, W max/min 1.33)

CO conditions with no coupled floor (no net yield or no valid collapse, left missing): 0 of 117: []

## H2 minimum conditions (Ar-H2O)


**vdw**: 8 conditions (2 periodic)
- ratio_full_over_frozen: all n=8: min 3.04, median 3.61, max 10.2; periodic n=2: min 5.26, median 7.74, max 10.2
- ratio_fresh_over_frozen: all n=8: min 3.18, median 3.38, max 3.82; periodic n=2: min 3.37, median 3.44, max 3.5
- ratio_freshcyc_over_frozen: all n=8: min 3.01, median 3.35, max 6.58; periodic n=2: min 3.22, median 3.3, max 3.37
- ratio_fresh_over_rebound: all n=8: min 1.08, median 1.25, max 1.27; periodic n=2: min 1.26, median 1.26, max 1.27
- lowest E_cpl_fresh: 484 (140 kHz, 1.73 atm, R0 14, W max/min 3.8, frozen 150); 585 (150 kHz, 3.2 atm, R0 20, W max/min 4, frozen 172); 611 (200 kHz, 3.2 atm, R0 16, W max/min 18, frozen 187)
- lowest E_cpl_full: 458 (140 kHz, 1.73 atm, R0 14, W max/min 3.8, frozen 150); 567 (150 kHz, 3.2 atm, R0 20, W max/min 4, frozen 172); 664 (200 kHz, 3.2 atm, R0 16, W max/min 18, frozen 187)
- lowest E_cpl_fresh_cyc: 823 (200 kHz, 3.2 atm, R0 16, W max/min 18, frozen 187); 908 (150 kHz, 3.2 atm, R0 20, W max/min 4, frozen 172); 1.3e+03 (200 kHz, 3.2 atm, R0 14, W max/min 1.8, frozen 260)

**ideal**: 8 conditions (1 periodic)
- ratio_full_over_frozen: all n=8: min 2.97, median 3.58, max 13.3; periodic n=1: min 13.3, median 13.3, max 13.3
- ratio_fresh_over_frozen: all n=8: min 3.09, median 3.32, max 3.85; periodic n=1: min 3.3, median 3.3, max 3.3
- ratio_freshcyc_over_frozen: all n=8: min 2.83, median 3.2, max 6.05; periodic n=1: min 2.99, median 2.99, max 2.99
- ratio_fresh_over_rebound: all n=8: min 1.1, median 1.25, max 1.27; periodic n=1: min 1.27, median 1.27, max 1.27
- lowest E_cpl_fresh: 502 (140 kHz, 1.73 atm, R0 14, W max/min 3.4, frozen 160); 583 (200 kHz, 3.2 atm, R0 16, W max/min 35, frozen 189); 593 (150 kHz, 3.2 atm, R0 20, W max/min 5.5, frozen 177)
- lowest E_cpl_full: 474 (140 kHz, 1.73 atm, R0 14, W max/min 3.4, frozen 160); 575 (150 kHz, 3.2 atm, R0 20, W max/min 5.5, frozen 177); 661 (200 kHz, 3.2 atm, R0 16, W max/min 35, frozen 189)
- lowest E_cpl_fresh_cyc: 834 (200 kHz, 3.2 atm, R0 16, W max/min 35, frozen 189); 952 (150 kHz, 3.2 atm, R0 20, W max/min 5.5, frozen 177); 1.34e+03 (300 kHz, 2 atm, R0 6, W max/min 2.6, frozen 273)

## Tolerance check (rtol 1e-8 against 1e-10 of the radial/thermal integration)

| tag | quantity | rtol 1e-8 | rtol 1e-10 | rel. diff |
|---|---|---|---|---|
| a|ideal|500|2.0|3|y0.2 | W_J | 1.95611e-09 | 1.95626e-09 | +7.21e-05 |
| a|ideal|500|2.0|3|y0.2 | E_naive_fz_P | 21.5151 | 21.5167 | +7.45e-05 |
| a|ideal|500|2.0|3|y0.2 | E_cpl_full | 112.629 | 112.64 | +9.91e-05 |
| a|ideal|500|2.0|3|y0.2 | E_cpl_fresh | 128.681 | 128.687 | +4.62e-05 |
| a|ideal|500|2.0|3|y0.2 | E_cpl_fresh_cyc | 133.952 | 133.965 | +9.48e-05 |
| a|ideal|500|2.0|3|y0.2 | cpl_n_star | 1.09689e-16 | 1.09687e-16 | -1.29e-05 |
| a|ideal|500|2.0|3|y0.2 | fr_n | 9.59471e-17 | 9.59495e-17 | +2.58e-05 |
| a|ideal|500|2.0|3|y0.2 | Tmax_K | 4619.95 | 4619.94 | -2.15e-06 |
| a|ideal|500|2.0|3|y0.2 | cpl_Tmax_K | 4380.19 | 4380.19 | -5.65e-07 |
| c|vdw|200|1.5|8|H2 | W_J | 1.63677e-08 | 1.63696e-08 | +1.19e-04 |
| c|vdw|200|1.5|8|H2 | E_naive_fz_V | 333.473 | 333.514 | +1.23e-04 |
| c|vdw|200|1.5|8|H2 | E_naive_fz_P | 358.719 | 358.764 | +1.23e-04 |
| c|vdw|200|1.5|8|H2 | E_cpl_full | 3405.61 | 3406.06 | +1.32e-04 |
| c|vdw|200|1.5|8|H2 | E_cpl_fresh | 1123.24 | 1123.38 | +1.25e-04 |
| c|vdw|200|1.5|8|H2 | E_cpl_fresh_cyc | 1343.93 | 1344.1 | +1.24e-04 |
| c|vdw|200|1.5|8|H2 | cpl_n_star | 6.40437e-16 | 6.40436e-16 | -1.18e-06 |
| c|vdw|200|1.5|8|H2 | fr_n | 2.00781e-15 | 2.0078e-15 | -6.05e-06 |
| c|vdw|200|1.5|8|H2 | Tmax_K | 4556.53 | 4556.53 | -1.36e-06 |
| c|vdw|200|1.5|8|H2 | cpl_Tmax_K | 4048.35 | 4048.35 | -3.43e-07 |
| a|vdw|150|1.5|6|y0.2 | W_J | 1.07993e-08 | 1.07996e-08 | +2.42e-05 |
| a|vdw|150|1.5|6|y0.2 | E_naive_fz_V | 17.6701 | 17.6706 | +2.74e-05 |
| a|vdw|150|1.5|6|y0.2 | E_naive_fz_P | 20.1984 | 20.199 | +2.73e-05 |
| a|vdw|150|1.5|6|y0.2 | E_cpl_full | 106.927 | 106.934 | +5.91e-05 |
| a|vdw|150|1.5|6|y0.2 | E_cpl_fresh | 123.015 | 123.019 | +3.45e-05 |
| a|vdw|150|1.5|6|y0.2 | E_cpl_fresh_cyc | 191.617 | 191.624 | +3.70e-05 |
| a|vdw|150|1.5|6|y0.2 | cpl_n_star | 5.97836e-16 | 5.97832e-16 | -7.14e-06 |
| a|vdw|150|1.5|6|y0.2 | fr_n | 5.54104e-16 | 5.54098e-16 | -1.03e-05 |
| a|vdw|150|1.5|6|y0.2 | Tmax_K | 4312.56 | 4312.55 | -7.61e-07 |
| a|vdw|150|1.5|6|y0.2 | cpl_Tmax_K | 4088.83 | 4088.84 | +1.67e-06 |

## NASA cap check (gri30_highT, thermodynamics to 6000 K, cap 6000 K) against gri30 with cap 5000 K, conditions with Tmax > 4800 K

| tag | cpl Tmax 5000-cap | cpl Tmax highT | E_cpl_fresh 5000-cap | highT | rel. | E_cpl_full 5000-cap | highT | rel. |
|---|---|---|---|---|---|---|---|---|
| a|ideal|300|2.0|3|y0.2 | 4980 | 4977 | 46.59 | 46.72 | +0.3% | 48.89 | 48.97 | +0.2% |
| b|ideal|300|3.18|5|H2 | 6552 | 5940 | 2930 | 2899 | -1.1% | 1.262e+05 | 1.086e+05 | -13.9% |
| b|ideal|300|3.18|5|CO | 5188 | 5112 | 55.18 | 55.24 | +0.1% | 57.06 | 57.16 | +0.2% |
| b|vdw|300|3.18|5|CO | 4911 | 4910 | 71.14 | 71.31 | +0.2% | 80.04 | 80.32 | +0.3% |
| b|vdw|300|3.18|5|H2 | 6294 | 5705 | 2786 | 2764 | -0.8% | 1.505e+05 | 1.312e+05 | -12.8% |
| a|vdw|300|2.0|3|y0.2 | 4774 | 4769 | 102.5 | 103 | +0.5% | 94.15 | 93.99 | -0.2% |
## Near-minimum region: active (Tc >= 3000 K) CO2 conditions whose frozen per-cycle floor (the headline definition, same eos) is within 1.5 x the lowest frozen floor of the set

- vdw, ratio_freshcyc_over_frozen: 28 of 78 active conditions within 1.5 x 19.5: n=28: min 3.97, median 16.7, max 381; periodic only: n=18: min 3.97, median 10.1, max 381
- vdw, ratio_fresh_over_frozen: 28 of 78 active conditions within 1.5 x 19.5: n=28: min 3.13, median 10, max 221; periodic only: n=18: min 3.13, median 9.42, max 221
- vdw, ratio_full_over_frozen: 28 of 78 active conditions within 1.5 x 19.5: n=28: min 3.58, median 11.1, max 221; periodic only: n=18: min 3.89, median 9.31, max 221
- vdw, E_cpl_fresh_cyc over the same conditions: n=28: min 92.9, median 347, max 1.08e+04; E_cpl_fresh: n=28: min 68.1, median 202, max 5.69e+03; E_cpl_full: n=28: min 71.8, median 224, max 5.3e+03
- ideal, ratio_freshcyc_over_frozen: 12 of 15 active conditions within 1.5 x 20.9: n=12: min 2.73, median 7, max 34.2; periodic only: n=6: min 2.73, median 4.97, max 8.4
- ideal, ratio_fresh_over_frozen: 12 of 15 active conditions within 1.5 x 20.9: n=12: min 2.41, median 4.59, max 13.3; periodic only: n=6: min 2.41, median 4.42, max 7.68
- ideal, ratio_full_over_frozen: 12 of 15 active conditions within 1.5 x 20.9: n=12: min 1.98, median 4.7, max 13.3; periodic only: n=6: min 1.98, median 4.33, max 6.45
- ideal, E_cpl_fresh_cyc over the same conditions: n=12: min 67.5, median 160, max 764; E_cpl_fresh: n=12: min 46.6, median 95.7, max 270; E_cpl_full: n=12: min 46.7, median 92.4, max 270
