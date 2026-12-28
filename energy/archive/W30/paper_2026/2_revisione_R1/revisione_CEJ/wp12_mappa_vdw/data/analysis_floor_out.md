# Analisi 1 - mappa del pavimento CO2->CO, Ar-CO2 y = 0.2, vdW

Punti di griglia: 400; con run vdW: 400; con E_cyc frozen V: 372; con E_cyc rebound V: 99; con E_cyc frozen ideale: 103

## 1. Minimi globali (kWh/kg di CO2): naive (W medio / resa del collasso piu' forte dei primi 5 cicli) e per ciclo

| trattamento | contabilita' | EOS / stato | criterio (flag da vdW) | minimo | posizione | Mach vdW | phi vdW | W max/min vdW | n punti validi |
|---|---|---|---|---|---|---|---|---|---|
| frozen | naive | ideale | all | 8.316 | 200 kHz, 1.5 atm, R0 5 um | 0.30 | 0.41 | 1.67 | 376 |
| frozen | naive | ideale | Mach<=1 (ideale) | 8.316 | 200 kHz, 1.5 atm, R0 5 um | 0.30 | 0.41 | 1.67 | 263 |
| frozen | naive | ideale | periodic (W max/min<=1.5, ideale) | 13.05 | 300 kHz, 3.2 atm, R0 10 um | 0.28 | 0.39 | 1.24 | 224 |
| frozen | naive | vdW V | all | 8.964 | 150 kHz, 1.5 atm, R0 7 um | 0.30 | 0.41 | 4.44 | 372 |
| frozen | naive | vdW V | Mach<=1 | 8.964 | 150 kHz, 1.5 atm, R0 7 um | 0.30 | 0.41 | 4.44 | 305 |
| frozen | naive | vdW V | Mach<=1, phi<=0.5 | 8.964 | 150 kHz, 1.5 atm, R0 7 um | 0.30 | 0.41 | 4.44 | 179 |
| frozen | naive | vdW V | periodic (W max/min<=1.5) | 12.06 | 200 kHz, 1.5 atm, R0 4 um | 0.25 | 0.36 | 1.18 | 224 |
| frozen | naive | vdW V | Mach<=1, phi<=0.5, periodic | 12.06 | 200 kHz, 1.5 atm, R0 4 um | 0.25 | 0.36 | 1.18 | 77 |
| frozen | naive | vdW P | all | 10.12 | 150 kHz, 1.5 atm, R0 7 um | 0.30 | 0.41 | 4.44 | 372 |
| frozen | naive | vdW P | Mach<=1 | 10.12 | 150 kHz, 1.5 atm, R0 7 um | 0.30 | 0.41 | 4.44 | 305 |
| frozen | naive | vdW P | Mach<=1, phi<=0.5 | 10.12 | 150 kHz, 1.5 atm, R0 7 um | 0.30 | 0.41 | 4.44 | 179 |
| frozen | naive | vdW P | periodic (W max/min<=1.5) | 13.45 | 300 kHz, 3.2 atm, R0 10 um | 0.28 | 0.39 | 1.24 | 224 |
| frozen | naive | vdW P | Mach<=1, phi<=0.5, periodic | 13.45 | 300 kHz, 3.2 atm, R0 10 um | 0.28 | 0.39 | 1.24 | 77 |
| frozen | per ciclo | ideale (candidati WP3/WP3b) | all | 21.77 | 500 kHz, 2 atm, R0 3 um | 0.39 | 0.49 | 1.02 | 103 |
| frozen | per ciclo | ideale (candidati WP3/WP3b) | Mach<=1 (ideale) | 21.77 | 500 kHz, 2 atm, R0 3 um | 0.39 | 0.49 | 1.02 | 87 |
| frozen | per ciclo | ideale (candidati WP3/WP3b) | periodic (W max/min<=1.5, ideale) | 21.77 | 500 kHz, 2 atm, R0 3 um | 0.39 | 0.49 | 1.02 | 51 |
| frozen | per ciclo | vdW V | all | 19.52 | 200 kHz, 1.5 atm, R0 5 um | 0.30 | 0.41 | 1.67 | 372 |
| frozen | per ciclo | vdW V | Mach<=1 | 19.52 | 200 kHz, 1.5 atm, R0 5 um | 0.30 | 0.41 | 1.67 | 305 |
| frozen | per ciclo | vdW V | Mach<=1, phi<=0.5 | 19.52 | 200 kHz, 1.5 atm, R0 5 um | 0.30 | 0.41 | 1.67 | 171 |
| frozen | per ciclo | vdW V | periodic (W max/min<=1.5) | 19.88 | 150 kHz, 1.5 atm, R0 6 um | 0.35 | 0.46 | 1.33 | 224 |
| frozen | per ciclo | vdW V | Mach<=1, phi<=0.5, periodic | 19.88 | 150 kHz, 1.5 atm, R0 6 um | 0.35 | 0.46 | 1.33 | 77 |
| frozen | per ciclo | vdW P | all | 21.81 | 200 kHz, 1.5 atm, R0 5 um | 0.30 | 0.41 | 1.67 | 372 |
| frozen | per ciclo | vdW P | Mach<=1 | 21.81 | 200 kHz, 1.5 atm, R0 5 um | 0.30 | 0.41 | 1.67 | 305 |
| frozen | per ciclo | vdW P | Mach<=1, phi<=0.5 | 21.81 | 200 kHz, 1.5 atm, R0 5 um | 0.30 | 0.41 | 1.67 | 171 |
| frozen | per ciclo | vdW P | periodic (W max/min<=1.5) | 22.53 | 150 kHz, 1.5 atm, R0 6 um | 0.35 | 0.46 | 1.33 | 224 |
| frozen | per ciclo | vdW P | Mach<=1, phi<=0.5, periodic | 22.53 | 150 kHz, 1.5 atm, R0 6 um | 0.35 | 0.46 | 1.33 | 77 |
| rebound | naive | ideale | all | 27.47 | 100 kHz, 1.5 atm, R0 9 um | 0.38 | 0.50 | 6.73 | 376 |
| rebound | naive | ideale | Mach<=1 (ideale) | 27.47 | 100 kHz, 1.5 atm, R0 9 um | 0.38 | 0.50 | 6.73 | 263 |
| rebound | naive | ideale | periodic (W max/min<=1.5, ideale) | 42.68 | 300 kHz, 2.5 atm, R0 5 um | 0.47 | 0.55 | 1.15 | 224 |
| rebound | naive | vdW V | all | 34.91 | 100 kHz, 1.5 atm, R0 9 um | 0.38 | 0.50 | 6.73 | 372 |
| rebound | naive | vdW V | Mach<=1 | 34.91 | 100 kHz, 1.5 atm, R0 9 um | 0.38 | 0.50 | 6.73 | 305 |
| rebound | naive | vdW V | Mach<=1, phi<=0.5 | 34.91 | 100 kHz, 1.5 atm, R0 9 um | 0.38 | 0.50 | 6.73 | 179 |
| rebound | naive | vdW V | periodic (W max/min<=1.5) | 64.75 | 300 kHz, 2.5 atm, R0 3 um | 0.74 | 0.67 | 1.44 | 224 |
| rebound | naive | vdW V | Mach<=1, phi<=0.5, periodic | 97.62 | 150 kHz, 2 atm, R0 10 um | 0.36 | 0.49 | 1.09 | 77 |
| rebound | per ciclo | ideale (candidati WP3/WP3b) | all | 53.24 | 200 kHz, 2 atm, R0 5 um | 0.53 | 0.59 | 4.21 | 103 |
| rebound | per ciclo | ideale (candidati WP3/WP3b) | Mach<=1 (ideale) | 53.24 | 200 kHz, 2 atm, R0 5 um | 0.53 | 0.59 | 4.21 | 87 |
| rebound | per ciclo | ideale (candidati WP3/WP3b) | periodic (W max/min<=1.5, ideale) | 53.79 | 300 kHz, 2.5 atm, R0 5 um | 0.47 | 0.55 | 1.15 | 51 |
| rebound | per ciclo | vdW V (candidati) | all | 77.49 | 200 kHz, 2 atm, R0 4 um | 0.65 | 0.64 | 1.50 | 99 |
| rebound | per ciclo | vdW V (candidati) | Mach<=1 | 77.49 | 200 kHz, 2 atm, R0 4 um | 0.65 | 0.64 | 1.50 | 90 |
| rebound | per ciclo | vdW V (candidati) | Mach<=1, phi<=0.5 | 166.4 | 100 kHz, 1.5 atm, R0 10 um | 0.33 | 0.45 | 3.18 | 52 |
| rebound | per ciclo | vdW V (candidati) | periodic (W max/min<=1.5) | 80.7 | 150 kHz, 2 atm, R0 4 um | 0.77 | 0.69 | 1.48 | 49 |
| rebound | per ciclo | vdW V (candidati) | Mach<=1, phi<=0.5, periodic | 207.6 | 150 kHz, 1.5 atm, R0 6 um | 0.35 | 0.46 | 1.33 | 15 |
| rebound | per ciclo | vdW P (candidati) | all | 65.66 | 300 kHz, 2 atm, R0 4 um | 0.51 | 0.58 | 1.32 | 99 |
| rebound | per ciclo | vdW P (candidati) | Mach<=1 | 65.66 | 300 kHz, 2 atm, R0 4 um | 0.51 | 0.58 | 1.32 | 90 |
| rebound | per ciclo | vdW P (candidati) | Mach<=1, phi<=0.5 | 117.4 | 100 kHz, 1.5 atm, R0 10 um | 0.33 | 0.45 | 3.18 | 52 |
| rebound | per ciclo | vdW P (candidati) | periodic (W max/min<=1.5) | 65.66 | 300 kHz, 2 atm, R0 4 um | 0.51 | 0.58 | 1.32 | 49 |
| rebound | per ciclo | vdW P (candidati) | Mach<=1, phi<=0.5, periodic | 118.7 | 150 kHz, 1.5 atm, R0 6 um | 0.35 | 0.46 | 1.33 | 15 |

## 2. Minimo per frequenza (su PA, R0): kWh/kg, (PA atm, R0 um)

| f kHz | ideale per ciclo | vdW V per ciclo | vdW P per ciclo | ideale naive | vdW V naive | rebound ideale per ciclo | rebound vdW V per ciclo | rebound vdW P per ciclo | rebound ideale naive | rebound vdW V naive |
|---|---|---|---|---|---|---|---|---|---|---|
| 20 | - | 25.1 (1.2, 2)+ | 29.4 (1.2, 2)+ | 27.4 (1.2, 2)+ | 25.1 (1.2, 2)+ | - | - | - | 89 (1.2, 7)+ | 96.2 (1.2, 3)+ |
| 50 | 35.5 (1.5, 10)+ | 25.6 (1.2, 5) | 28.4 (1.2, 5) | 28.9 (1.2, 5) | 25.6 (1.2, 5) | 73.8 (1.5, 10)+ | 105 (1.5, 10)+ | 86.6 (1.5, 10)+ | 57.1 (1.5, 10)+ | 81.1 (1.5, 10)+ |
| 100 | 26.9 (1.5, 7) | 22.8 (1.5, 7) | 25.6 (1.5, 7) | 14.4 (1.5, 9) | 10.9 (1.5, 9) | 56.3 (1.5, 8)+ | 80.8 (1.5, 8)+ | 69.1 (1.5, 8)+ | 27.5 (1.5, 9) | 34.9 (1.5, 9) |
| 150 | 21.9 (1.5, 6) | 19.9 (1.5, 6) | 22.5 (1.5, 6) | 11.1 (1.5, 9) | 8.96 (1.5, 7) | 70.9 (2, 6)+ | 80.7 (2, 4)+ | 72.5 (2, 7)+ | 37.7 (2, 6)+ | 42.8 (2, 7)+ |
| 200 | 24.5 (1.5, 8) | 19.5 (1.5, 5) | 21.8 (1.5, 5) | 8.32 (1.5, 5) | 12.1 (1.5, 4) | 53.2 (2, 5)+ | 77.5 (2, 4)+ | 70.3 (2, 5)+ | 34.9 (2, 5)+ | 43 (2, 5)+ |
| 300 | 22.3 (2, 6) | 20 (2, 6) | 22.2 (2, 6) | 12.9 (1.5, 4) | 12 (1.5, 4) | 53.8 (2.5, 5)+ | 81.2 (2.5, 4)+ | 65.7 (2, 4)+ | 32.7 (2, 3)+ | 64.8 (2.5, 3)+ |
| 500 | 21.8 (2, 3) | 20.1 (2, 3) | 23.1 (2, 3) | 16.2 (2, 4) | 14.9 (2, 4) | 55.5 (3.2, 3)+ | 137 (3.2, 3)+ | 76.3 (3.2, 3)+ | 46.1 (2.5, 2)+ | 114 (3.2, 2)+ |
| 1000 | 37.7 (2.5, 2) | 30.8 (3.2, 2) | 34.6 (3.2, 2) | 22.3 (2.5, 2) | 20.5 (2.5, 2) | 5.53e+04 (2.5, 2) | 7.71e+04 (2.5, 2) | 5.04e+04 (2.5, 2) | 152 (3.2, 1)+ | 1.22e+03 (3.2, 1)+ |

(* = Mach vdW > 1; + = phi = n b > 0.5 nel run vdW)

## 3. Rapporti vdW/ideale punto per punto (400 punti; mediana e percentili 10-90%)

| grandezza | n punti | min | 10% | mediana | 90% | max |
|---|---|---|---|---|---|---|
| all: r_W | 400 | 0.268 | 0.926 | 1 | 1.07 | 2.81 |
| all: r_n_fz_V | 400 | 3.1e-88 | 0.913 | 1.13 | 1.42 | 10.7 |
| all: r_n_fz_P | 400 | 3.09e-88 | 0.782 | 0.978 | 1.48 | 9.13 |
| all: r_E_naive_fz_V | 372 | 0.0464 | 0.642 | 0.894 | 1.11 | 3.72e+03 |
| all: r_E_naive_fz_P | 372 | 0.0541 | 0.653 | 1.04 | 1.38 | 3.17e+03 |
| all: r_n_rb_V | 400 | 1.31e-87 | 0.335 | 0.935 | 1.41 | 20.7 |
| all: r_E_naive_rb_V | 372 | 0.0239 | 0.692 | 1.11 | 3.16 | 5.15e+05 |
| all: r_E_cyc_fz_V | 103 | 0.000816 | 0.587 | 0.896 | 1.23 | 367 |
| all: r_E_cyc_fz_P | 103 | 0.000852 | 0.66 | 1.05 | 1.46 | 305 |
| all: r_E_cyc_rb_V | 99 | 0.00175 | 0.583 | 1.35 | 3.95 | 2.03e+03 |
| all: r_E_cyc_rb_P | 99 | 0.00153 | 0.458 | 1.24 | 2.57 | 1.77e+03 |

Solo punti rilevanti (E naive frozen < 100 kWh/kg in almeno uno dei due modelli):

| E<100: r_W | 138 | 0.388 | 0.889 | 1.01 | 1.06 | 2.81 |
| E<100: r_n_fz_V | 138 | 0.674 | 1.07 | 1.12 | 1.22 | 1.46 |
| E<100: r_n_fz_P | 138 | 0.721 | 0.905 | 0.961 | 1.06 | 1.23 |
| E<100: r_E_naive_fz_V | 138 | 0.323 | 0.761 | 0.91 | 0.996 | 2.19 |
| E<100: r_E_naive_fz_P | 138 | 0.38 | 0.888 | 1.05 | 1.16 | 2.52 |
| E<100: r_E_naive_rb_V | 138 | 0.408 | 0.917 | 1.41 | 2.87 | 8.07 |
| E<100: r_E_cyc_fz_V | 75 | 0.000816 | 0.596 | 0.897 | 1.04 | 29 |
| E<100: r_E_cyc_fz_P | 75 | 0.000852 | 0.664 | 1.03 | 1.19 | 22.2 |

Spearman E_naive_fz_i vs E_naive_fz_V: 0.995 (n = 372)

Spearman E_naive_fz_i vs E_naive_fz_P: 0.996 (n = 372)

Spearman E_naive_rb_i vs E_naive_rb_V: 0.983 (n = 372)

Spearman W_i vs W_v: 0.999 (n = 400)

## 4. Regione vicina al minimo (per ciclo frozen, vdW V, y = 0.2)

- vdW V per ciclo: min 19.5 (200 kHz, 1.5 atm, R0 5 um); entro +15%: 10 punti, f 150-500 kHz, PA 1.5-2.5 atm, R0 2-8 um; Mach vdW>1: 0, phi>0.5: 4, periodici: 6
- vdW V per ciclo: min 19.5 (200 kHz, 1.5 atm, R0 5 um); entro +30%: 25 punti, f 20-500 kHz, PA 1.2-2.5 atm, R0 2-9 um; Mach vdW>1: 0, phi>0.5: 12, periodici: 13
- vdW P per ciclo: min 21.8 (200 kHz, 1.5 atm, R0 5 um); entro +15%: 7 punti, f 150-500 kHz, PA 1.5-2 atm, R0 3-8 um; Mach vdW>1: 0, phi>0.5: 1, periodici: 5
- vdW P per ciclo: min 21.8 (200 kHz, 1.5 atm, R0 5 um); entro +30%: 25 punti, f 100-500 kHz, PA 1.5-3.2 atm, R0 2-10 um; Mach vdW>1: 0, phi>0.5: 9, periodici: 11
- ideale per ciclo (candidati): min 21.8 (500 kHz, 2 atm, R0 3 um); entro +15%: 11 punti, f 150-500 kHz, PA 1.5-3.2 atm, R0 2-8 um; Mach vdW>1: 0, phi>0.5: 4, periodici: 7
- ideale per ciclo (candidati): min 21.8 (500 kHz, 2 atm, R0 3 um); entro +30%: 22 punti, f 100-500 kHz, PA 1.5-3.2 atm, R0 2-9 um; Mach vdW>1: 0, phi>0.5: 9, periodici: 11
- vdW V naive: min 8.96 (150 kHz, 1.5 atm, R0 7 um); entro +15%: 1 punti, f 150-150 kHz, PA 1.5-1.5 atm, R0 7-7 um; Mach vdW>1: 0, phi>0.5: 0, periodici: 0
- vdW V naive: min 8.96 (150 kHz, 1.5 atm, R0 7 um); entro +30%: 2 punti, f 100-150 kHz, PA 1.5-1.5 atm, R0 7-9 um; Mach vdW>1: 0, phi>0.5: 0, periodici: 0
- ideale naive: min 8.32 (200 kHz, 1.5 atm, R0 5 um); entro +15%: 1 punti, f 200-200 kHz, PA 1.5-1.5 atm, R0 5-5 um; Mach vdW>1: 0, phi>0.5: 0, periodici: 0
- ideale naive: min 8.32 (200 kHz, 1.5 atm, R0 5 um); entro +30%: 1 punti, f 200-200 kHz, PA 1.5-1.5 atm, R0 5-5 um; Mach vdW>1: 0, phi>0.5: 0, periodici: 0
- rebound vdW V per ciclo (candidati): min 77.5 (200 kHz, 2 atm, R0 4 um); entro +15%: 8 punti, f 100-300 kHz, PA 1.5-2.5 atm, R0 3-9 um; Mach vdW>1: 0, phi>0.5: 8, periodici: 4
- rebound vdW V per ciclo (candidati): min 77.5 (200 kHz, 2 atm, R0 4 um); entro +30%: 14 punti, f 100-300 kHz, PA 1.5-3.2 atm, R0 3-9 um; Mach vdW>1: 0, phi>0.5: 14, periodici: 7
- rebound ideale per ciclo (candidati): min 53.2 (200 kHz, 2 atm, R0 5 um); entro +15%: 7 punti, f 100-500 kHz, PA 1.5-3.2 atm, R0 3-8 um; Mach vdW>1: 0, phi>0.5: 7, periodici: 3
- rebound ideale per ciclo (candidati): min 53.2 (200 kHz, 2 atm, R0 5 um); entro +30%: 9 punti, f 100-500 kHz, PA 1.5-3.2 atm, R0 3-8 um; Mach vdW>1: 0, phi>0.5: 9, periodici: 5
- rebound vdW V naive: min 34.9 (100 kHz, 1.5 atm, R0 9 um); entro +15%: 1 punti, f 100-100 kHz, PA 1.5-1.5 atm, R0 9-9 um; Mach vdW>1: 0, phi>0.5: 0, periodici: 0
- rebound vdW V naive: min 34.9 (100 kHz, 1.5 atm, R0 9 um); entro +30%: 3 punti, f 100-200 kHz, PA 1.5-2 atm, R0 5-9 um; Mach vdW>1: 0, phi>0.5: 2, periodici: 0
- rebound ideale naive: min 27.5 (100 kHz, 1.5 atm, R0 9 um); entro +15%: 1 punti, f 100-100 kHz, PA 1.5-1.5 atm, R0 9-9 um; Mach vdW>1: 0, phi>0.5: 0, periodici: 0
- rebound ideale naive: min 27.5 (100 kHz, 1.5 atm, R0 9 um); entro +30%: 3 punti, f 100-300 kHz, PA 1.5-2 atm, R0 3-9 um; Mach vdW>1: 0, phi>0.5: 2, periodici: 0

Dieci migliori (frozen per ciclo, vdW V): 19.5 (200/1.5/5; M 0.30, phi 0.41, Wr 1.67); 19.9 (150/1.5/6; M 0.35, phi 0.46, Wr 1.33); 20 (300/2/6; M 0.28, phi 0.39, Wr 1.58); 20.1 (500/2/3; M 0.39, phi 0.49, Wr 1.02); 21.6 (150/1.5/3; M 0.37, phi 0.48, Wr 1.00); 21.6 (300/2/5; M 0.40, phi 0.50, Wr 1.02); 21.8 (200/1.5/8; M 0.28, phi 0.40, Wr 1.06); 22 (500/2/2; M 0.39, phi 0.50, Wr 1.53); 22.1 (300/2/3; M 0.53, phi 0.58, Wr 2.02); 22.3 (500/2.5/3; M 0.45, phi 0.54, Wr 1.02)

Dieci migliori (frozen per ciclo, vdW P): 21.8 (200/1.5/5; M 0.30, phi 0.41, Wr 1.67); 22.2 (300/2/6; M 0.28, phi 0.39, Wr 1.58); 22.5 (150/1.5/6; M 0.35, phi 0.46, Wr 1.33); 23.1 (500/2/3; M 0.39, phi 0.49, Wr 1.02); 24.4 (200/1.5/8; M 0.28, phi 0.40, Wr 1.06); 24.9 (150/1.5/3; M 0.37, phi 0.48, Wr 1.00); 24.9 (300/2/5; M 0.40, phi 0.50, Wr 1.02); 25.3 (150/1.5/7; M 0.30, phi 0.41, Wr 4.44); 25.5 (300/2/3; M 0.53, phi 0.58, Wr 2.02); 25.6 (500/2/2; M 0.39, phi 0.50, Wr 1.53)

Dieci migliori (frozen per ciclo, ideale; candidati): 21.8 (500/2/3; ratio vdW V 0.92); 21.9 (150/1.5/6; ratio vdW V 0.91); 22.3 (300/2/6; ratio vdW V 0.90); 22.4 (300/2/4; ratio vdW V 1.10); 23.7 (300/2/5; ratio vdW V 0.91); 23.7 (150/1.5/3; ratio vdW V 0.91); 24 (500/2.5/3; ratio vdW V 0.93); 24 (500/3.2/4; ratio vdW V 1.53); 24.3 (500/2/2; ratio vdW V 0.91); 24.4 (150/1.5/5; ratio vdW V 1.10)

## 5. Flag (punti con run vdW)

- vdW: Mach>1 in 67/400; phi>0.5 in 201/400; phi>0.7 in 141; W max/min>1.5 in 165
- ideale (WP3): Mach>1 in 113/400

## 6. Varianti di y sui candidati (per ciclo)

| y | f | PA | R0 | frozen ideale | frozen vdW V | frozen vdW P | rebound ideale | rebound vdW V | rebound vdW P | Mach | phi |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.1 | 300 | 2 | 6 | 20.9 | 19.8 | 21 | 386 | 541 | 347 | 0.25 | 0.31 |
| 0.1 | 500 | 2 | 2 | 24.7 | 23.4 | 24.9 | 139 | 308 | 157 | 0.35 | 0.40 |
| 0.1 | 150 | 1.5 | 6 | 24.7 | 23.4 | 24.9 | 50.5 | 72.6 | 58.9 | 0.32 | 0.39 |
| 0.1 | 500 | 2 | 3 | 25.2 | 24.4 | 25.8 | 52.6 | 91.7 | 60.4 | 0.35 | 0.40 |
| 0.1 | 200 | 1.5 | 8 | 26.9 | 24.9 | 26.7 | 126 | 172 | 121 | 0.26 | 0.33 |
| 0.1 | 150 | 1.5 | 3 | 26.6 | 25.6 | 27.1 | 68.6 | 123 | 76.8 | 0.33 | 0.38 |
| 0.1 | 300 | 2 | 5 | 29.1 | 27.8 | 29.8 | 47 | 61.3 | 52.3 | 0.37 | 0.43 |
| 0.1 | 200 | 1.5 | 5 | 23.8 | 30 | 31.5 | 94 | 433 | 274 | 0.27 | 0.33 |
| 0.1 | 200 | 2 | 5 | 28.7 | 31.2 | 33.4 | 52.7 | 61 | 66.2 | 0.48 | 0.51 |
| 0.1 | 100 | 1.5 | 9 | 35.3 | 37.6 | 40.3 | 72 | 90.9 | 92.5 | 0.35 | 0.43 |
| 0.1 | 150 | 2 | 6 | 50.6 | 46.6 | 51 | 78.2 | 79.4 | 91.9 | 0.57 | 0.59 |
| 0.1 | 150 | 2 | 7 | 66.1 | 54.9 | 61.4 | 106 | 87.4 | 111 | 0.53 | 0.58 |
| 0.3 | 150 | 1.5 | 6 | 29.9 | 26 | 31.6 | 395 | 1.33e+03 | 506 | 0.39 | 0.54 |
| 0.3 | 300 | 2 | 5 | 30.6 | 27.1 | 33.6 | 264 | 1.11e+03 | 387 | 0.43 | 0.58 |
| 0.3 | 500 | 2 | 3 | 31.2 | 28 | 35.3 | 992 | 4.9e+03 | 1.67e+03 | 0.42 | 0.58 |
| 0.3 | 200 | 1.5 | 8 | 33.1 | 28.3 | 33.2 | 1.12e+03 | 2.55e+03 | 1.13e+03 | 0.30 | 0.46 |
| 0.3 | 300 | 2 | 6 | 34.6 | 29.8 | 34.4 | 6.66e+03 | 1.1e+04 | 6.34e+03 | 0.30 | 0.47 |
| 0.3 | 200 | 2 | 5 | 30.4 | 29.9 | 37.9 | 150 | 359 | 165 | 0.56 | 0.65 |
| 0.3 | 150 | 1.5 | 3 | 34.7 | 30.6 | 38.4 | 1.57e+03 | 6.53e+03 | 2.38e+03 | 0.40 | 0.56 |
| 0.3 | 100 | 1.5 | 9 | 49.1 | 31.9 | 38 | 705 | 372 | 192 | 0.40 | 0.56 |
| 0.3 | 200 | 1.5 | 5 | 40.6 | 31.9 | 38.2 | 5.22e+03 | 5.14e+03 | 2.18e+03 | 0.33 | 0.49 |
| 0.3 | 500 | 2 | 2 | 39 | 34.4 | 43.6 | 4.72e+03 | 2.23e+04 | 9.23e+03 | 0.42 | 0.58 |
| 0.3 | 150 | 2 | 6 | 39 | 37 | 48.2 | 90.9 | 198 | 129 | 0.62 | 0.68 |
| 0.3 | 150 | 2 | 7 | 35.2 | 41.2 | 54.2 | 81.6 | 179 | 126 | 0.61 | 0.68 |
