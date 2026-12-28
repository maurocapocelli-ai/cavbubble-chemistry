# Numeri R2 (finestre di beta a +-21%)

## Tab. 5: CO per collasso, accoppiata 1o ciclo (c1) e rebound (rb); H2 accoppiata 1o ciclo (fresh)

- ideal Ar y0.2: CO c1 7.84e-17-5.31e-16 (centro 2.53e-16); CO rb 7.58e-17-4.15e-16 (centro 2.02e-16); H2 c1 8.62e-17-1.22e-16 (centro 1.16e-16); T cpl c1-window 3.46e+03-4.23e+03 (centro 3.85e+03); frozen(b=1)/c1 4.02-27.2 (centro 8.41); frozen(b=1)/rb 5.13-28.1 (centro 10.5)
- ideal N2 y0.2: CO c1 1.81e-18-1.09e-17 (centro 5.18e-18); CO rb 1.28e-18-5e-18 (centro 2.75e-18); H2 c1 1.43e-17-2.38e-17 (centro 2.09e-17); T cpl c1-window 2.83e+03-3.17e+03 (centro 3.01e+03); frozen(b=1)/c1 35-211 (centro 73.9); frozen(b=1)/rb 76.6-298 (centro 139)
- ideal CO2-rich y0.9: CO c1 2.53e-20-6.43e-20 (centro 4.68e-20); CO rb 1.83e-20-3.88e-20 (centro 2.87e-20); H2 c1 1.25e-19-1.46e-19 (centro 1.56e-19); T cpl c1-window 2.19e+03-2.31e+03 (centro 2.26e+03); frozen(b=1)/c1 815-2.07e+03 (centro 1.12e+03); frozen(b=1)/rb 1.35e+03-2.87e+03 (centro 1.83e+03)
- vdw Ar y0.2: CO c1 1.34e-16-5.29e-16 (centro 3.09e-16); CO rb 9e-17-3.8e-16 (centro 1.99e-16); H2 c1 8.88e-17-1.18e-16 (centro 1.11e-16); T cpl c1-window 3.91e+03-4.53e+03 (centro 4.23e+03); frozen(b=1)/c1 4.4-17.3 (centro 7.52); frozen(b=1)/rb 6.13-25.9 (centro 11.7)
- vdw N2 y0.2: CO c1 4.05e-19-9.51e-19 (centro 6.65e-19); CO rb 2.73e-19-5.59e-19 (centro 4.01e-19); H2 c1 2.87e-18-3.42e-18 (centro 3.32e-18); T cpl c1-window 2.88e+03-3.09e+03 (centro 3e+03); frozen(b=1)/c1 364-856 (centro 521); frozen(b=1)/rb 621-1.27e+03 (centro 864)
- vdw CO2-rich y0.9: CO c1 1.42e-21-2.38e-21 (centro 1.9e-21); CO rb 1.92e-21-2.43e-21 (centro 2.2e-21); H2 c1 2.08e-21-7.06e-21 (centro 3.94e-21); T cpl c1-window 2.15e+03-2.16e+03 (centro 2.16e+03); frozen(b=1)/c1 748-1.26e+03 (centro 936); frozen(b=1)/rb 732-925 (centro 808)

## Tab. S8

- ideal: scenario rb 1.64e+03-8.98e+03 (centro 3.36e+03); scenario c1 1.28e+03-8.69e+03 (centro 2.68e+03); ref floor coupled 138-926 (centro 287)
  - coupled/frozen floor (frozen b=1 34.4): ref 4-26.9 (centro 8.34)
  - b|ideal|300|3.18|5|CO: coupled/frozen 2.68-5.15 (centro 3.49); rebound/frozen 2.2-3.76 (centro 2.75)
  - b|ideal|300|3.18|5|H2: coupled/frozen 3.55-3.75 (centro 3.63); rebound/frozen 2.89-3.02 (centro 2.94)
- vdw: scenario rb 1.79e+03-7.56e+03 (centro 3.42e+03); scenario c1 1.29e+03-5.07e+03 (centro 2.2e+03); ref floor coupled 139-542 (centro 236)
  - coupled/frozen floor (frozen b=1 31.5): ref 4.4-17.2 (centro 7.5)
  - b|vdw|300|3.18|5|CO: coupled/frozen 2.93-5.43 (centro 3.77); rebound/frozen 2.47-4.47 (centro 3.23)
  - b|vdw|300|3.18|5|H2: coupled/frozen 3.18-3.29 (centro 3.22); rebound/frozen 2.58-2.6 (centro 2.59)

## Minimi vdW

- coupled CO2 min: 68.1-132 (centro 91.4)
- rebound CO2 min naive (gruppo a): 100-251 (centro 159); cicli 6-8: 128-349 (centro 200)
- frozen CO2 min naive (gruppo a): 13.9-nan (centro 14)
- H2 coupled c|vdw|140|1.727|14|H2: 484-702 (centro 559)
- H2 coupled c|vdw|150|3.2|20|H2: 585-671 (centro 579)
- H2 coupled c|vdw|200|1.5|8|H2: 1.12e+03-2.07e+03 (centro 1.36e+03)
- H2 coupled min: 484-671 (centro 547)
- H2 rebound min naive: 470-721 (centro 557); cicli 6-8: 1.07e+03-1.62e+03 (centro 1.33e+03)
- H2 frozen min naive: 167-nan (centro 153)

## Aggiunte (27 dic, run refh2 e controlli)
- H2 rebound bolle di riferimento (results_refh2.jsonl, beta = 1 = Tab. 5 R1): ideale Ar 1.3-1.5e-16, N2 1.2-2.0e-17, CO2-rich 0.9-1.2e-19; vdW Ar 1.4-1.5e-16, N2 2.4-3.1e-18, CO2-rich 4.3-8.8e-21.
- Scenario vdW a densita' ideale (P), rebound alla finestra P 0.375-0.596: 2.7e3-5.5e4 kWh/kg.
- Henglein 300 kHz (eps 8.02 uJ): CO ideale 1.38e4-7.3e4, vdW 1.29e4-7.0e4; H2 ideale 4.64e5-1.81e6, vdW 4.7e5-1.55e6 -> vdW -14% / +1%.
- Finestre di beta +-21% anche per vdW a densita' ideale (wp2b_beta_table.csv): frozen 0.94-1.26, rebound 0.38-0.60.
- Finestre di alpha_m +-21% (pendenza locale da wp22 analysis_hen/analysis_cpl): frozen ideale 0.12-0.14, vdW 0.11-0.13; rebound 0.08-0.12 / 0.09-0.12; accoppiata 0.06-0.09.
- phi al collasso (vdW, wp23): 300/2/6 y0.2 0.39, y0.1 0.31; cinque condizioni entro il 3% del minimo (19.5-20.1 kWh/kg) 0.31-0.49, Mach 0.25-0.39.
