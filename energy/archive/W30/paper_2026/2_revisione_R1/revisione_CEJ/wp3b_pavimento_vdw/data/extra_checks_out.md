### Verifica: pavimento per ciclo ideale (questo lavoro) contro WP3 floor_refined.csv: 86 confronti, scarto relativo max 0.00e+00, mediana 0.00e+00

### Regione vicina al minimo (CO2->CO, y=0.2, frozen/rebound, tutti i punti calcolati = mini-griglia + extra)

| trattamento | EOS | minimo | punti entro +15% | punti entro +30% | elenco entro +15% (f kHz/PA atm/R0 um) |
|---|---|---|---|---|---|
| frozen | ideale | 21.8 | 14 | 24 | 150/1.5/3 (23.7); 150/1.5/5 (24.4); 150/1.5/6 (21.9); 200/1.5/8 (24.5); 300/2/4 (22.4); 300/2/5 (23.7); 300/2/6 (22.3); 400/2/3 (23.4); 400/2.5/4 (22); 500/2/2 (24.3); 500/2/3 (21.8); 500/2/3.5 (22.5); 500/2.5/3 (24); 500/3.2/4 (24) |
| frozen | vdW(V) | 19.5 | 13 | 24 | 150/1.5/3 (21.6); 150/1.5/6 (19.9); 200/1.5/5 (19.5); 200/1.5/8 (21.8); 300/2/3 (22.1); 300/2/5 (21.6); 300/2/6 (20); 400/2/3 (21.6); 400/2.5/4 (20.4); 500/2/2 (22); 500/2/3 (20.1); 500/2/3.5 (20.2); 500/2.5/3 (22.3) |
| frozen | vdW(P) | 21.8 | 10 | 26 | 150/1.5/3 (24.9); 150/1.5/6 (22.5); 200/1.5/5 (21.8); 200/1.5/8 (24.4); 300/2/5 (24.9); 300/2/6 (22.2); 400/2/3 (24.9); 400/2.5/4 (23.5); 500/2/3 (23.1); 500/2/3.5 (22.7) |
| rebound | ideale | 53.2 | 7 | 9 | 26.5/1.2/4.5 (55.6); 200/2/3 (60); 200/2/4 (56.4); 200/2/5 (53.2); 300/2.5/5 (53.8); 300/3.2/5 (60.1); 500/3.2/3 (55.5) |
| rebound | vdW(V) | 77.5 | 6 | 12 | 150/2/4 (80.7); 150/2/6 (81.5); 200/2/3 (88.4); 200/2/4 (77.5); 300/2.5/3 (86.2); 300/2.5/4 (81.2) |
| rebound | vdW(P) | 65.7 | 4 | 11 | 26.5/1.2/4.5 (71.6); 200/2/5 (70.3); 300/2/4 (65.7); 300/2.5/5 (69.2) |

Intervalli (punti entro +30% del minimo, frozen):

- ideale: f 100-500 kHz, PA 1.5-3.2 atm, R0 2-9 um (24 punti)
- vdW(V): f 100-500 kHz, PA 1.5-2.5 atm, R0 2-9 um (24 punti)
- vdW(P): f 100-500 kHz, PA 1.5-3.2 atm, R0 2-10 um (26 punti)

Punti con pavimento frozen < 30 kWh/kg in almeno uno dei tre trattamenti: rapporto vdW(V)/ideale e vdW(P)/ideale

- n = 35; vdW(V)/ideale: min 0.06, mediana 0.90, max 367.09; vdW(P)/ideale: min 0.06, mediana 1.03, max 305.09

### Henglein: massimo di CO su y (dati WP1 henglein_chem.csv, gri30; stesso profilo a 5 cicli) e E a frequenza abbinata (eps_M = 8.02e-06 J)

| EOS (stato) | trattamento | y del massimo | CO max (mol) | E = eps_M/(n M) (kWh/kg CO2) | CO a y=0.2 |
|---|---|---|---|---|---|
| ideale | frozen | 0.25 | 3.703e-15 | 1.368e+04 | 3.674e-15 |
| ideale | rebound | 0.20 | 2.381e-15 | 2.127e+04 | 2.381e-15 |
| vdW(V) | frozen | 0.25 | 4.054e-15 | 1.249e+04 | 3.933e-15 |
| vdW(V) | rebound | 0.15 | 2.246e-15 | 2.255e+04 | 2.168e-15 |
| vdW(P) | frozen | 0.20 | 3.5e-15 | 1.447e+04 | 3.5e-15 |
| vdW(P) | rebound | 0.20 | 1.988e-15 | 2.548e+04 | 1.988e-15 |
