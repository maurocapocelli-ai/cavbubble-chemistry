# WP17 blocco 1 - pavimento H2 (Ar-H2O) con vdW sulla griglia completa

Punti vdW: 595 (di cui nei 595 originali: 595; i 51 aggiunti sono a 20 kHz, PA >= 2 atm); gia' in WP12/WP3b: 141; nuovi: 454.
Con E per ciclo frozen V: 507; frozen P: 507; ideale per ciclo frozen: 65; naive frozen V valido: 525; naive ideale valido: 525

| trattamento | contabilita' | EOS | insieme | criterio | minimo | posizione | Mach vdW | phi vdW | W max/min vdW |
|---|---|---|---|---|---|---|---|---|---|
| frozen | naive | ideale | 646 | tutti | 177.3 | 150 kHz, 3.2 atm, R0 20 um | 0.20 | 0.26 | 3.99 |
| frozen | naive | ideale | 646 | Mach<=1 | 177.3 | 150 kHz, 3.2 atm, R0 20 um | 0.20 | 0.26 | 3.99 |
| frozen | naive | ideale | 646 | Mach<=1, phi<=0.5 | 177.3 | 150 kHz, 3.2 atm, R0 20 um | 0.20 | 0.26 | 3.99 |
| frozen | naive | ideale | 646 | periodico (W max/min<=1.5) | 304.8 | 200 kHz, 3.2 atm, R0 12 um | 0.22 | 0.24 | 1.15 |
| frozen | naive | ideale | 595 | tutti | 177.3 | 150 kHz, 3.2 atm, R0 20 um | 0.20 | 0.26 | 3.99 |
| frozen | naive | ideale | 595 | Mach<=1 | 177.3 | 150 kHz, 3.2 atm, R0 20 um | 0.20 | 0.26 | 3.99 |
| frozen | naive | ideale | 595 | Mach<=1, phi<=0.5 | 177.3 | 150 kHz, 3.2 atm, R0 20 um | 0.20 | 0.26 | 3.99 |
| frozen | naive | ideale | 595 | periodico (W max/min<=1.5) | 304.8 | 200 kHz, 3.2 atm, R0 12 um | 0.22 | 0.24 | 1.15 |
| frozen | naive | vdW V | 646 | tutti | 136.5 | 50 kHz, 1.5 atm, R0 20 um | 0.26 | 0.34 | 295.94 |
| frozen | naive | vdW V | 646 | Mach<=1 | 136.5 | 50 kHz, 1.5 atm, R0 20 um | 0.26 | 0.34 | 295.94 |
| frozen | naive | vdW V | 646 | Mach<=1, phi<=0.5 | 136.5 | 50 kHz, 1.5 atm, R0 20 um | 0.26 | 0.34 | 295.94 |
| frozen | naive | vdW V | 646 | periodico (W max/min<=1.5) | 285.3 | 200 kHz, 3.2 atm, R0 12 um | 0.22 | 0.24 | 1.15 |
| frozen | naive | vdW V | 595 | tutti | 136.5 | 50 kHz, 1.5 atm, R0 20 um | 0.26 | 0.34 | 295.94 |
| frozen | naive | vdW V | 595 | Mach<=1 | 136.5 | 50 kHz, 1.5 atm, R0 20 um | 0.26 | 0.34 | 295.94 |
| frozen | naive | vdW V | 595 | Mach<=1, phi<=0.5 | 136.5 | 50 kHz, 1.5 atm, R0 20 um | 0.26 | 0.34 | 295.94 |
| frozen | naive | vdW V | 595 | periodico (W max/min<=1.5) | 285.3 | 200 kHz, 3.2 atm, R0 12 um | 0.22 | 0.24 | 1.15 |
| frozen | naive | vdW P | 646 | tutti | 151.8 | 50 kHz, 1.5 atm, R0 20 um | 0.26 | 0.34 | 295.94 |
| frozen | naive | vdW P | 646 | Mach<=1 | 151.8 | 50 kHz, 1.5 atm, R0 20 um | 0.26 | 0.34 | 295.94 |
| frozen | naive | vdW P | 646 | Mach<=1, phi<=0.5 | 151.8 | 50 kHz, 1.5 atm, R0 20 um | 0.26 | 0.34 | 295.94 |
| frozen | naive | vdW P | 646 | periodico (W max/min<=1.5) | 302.7 | 200 kHz, 3.2 atm, R0 12 um | 0.22 | 0.24 | 1.15 |
| frozen | naive | vdW P | 595 | tutti | 151.8 | 50 kHz, 1.5 atm, R0 20 um | 0.26 | 0.34 | 295.94 |
| frozen | naive | vdW P | 595 | Mach<=1 | 151.8 | 50 kHz, 1.5 atm, R0 20 um | 0.26 | 0.34 | 295.94 |
| frozen | naive | vdW P | 595 | Mach<=1, phi<=0.5 | 151.8 | 50 kHz, 1.5 atm, R0 20 um | 0.26 | 0.34 | 295.94 |
| frozen | naive | vdW P | 595 | periodico (W max/min<=1.5) | 302.7 | 200 kHz, 3.2 atm, R0 12 um | 0.22 | 0.24 | 1.15 |
| frozen | per ciclo | ideale | 646 | tutti | 284 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| frozen | per ciclo | ideale | 646 | Mach<=1 | 284 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| frozen | per ciclo | ideale | 646 | Mach<=1, phi<=0.5 | 284 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| frozen | per ciclo | ideale | 646 | periodico (W max/min<=1.5) | 452.2 | 200 kHz, 1.5 atm, R0 8 um | 0.23 | 0.27 | 1.21 |
| frozen | per ciclo | ideale | 595 | tutti | 284 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| frozen | per ciclo | ideale | 595 | Mach<=1 | 284 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| frozen | per ciclo | ideale | 595 | Mach<=1, phi<=0.5 | 284 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| frozen | per ciclo | ideale | 595 | periodico (W max/min<=1.5) | 452.2 | 200 kHz, 1.5 atm, R0 8 um | 0.23 | 0.27 | 1.21 |
| frozen | per ciclo | vdW V | 646 | tutti | 261 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| frozen | per ciclo | vdW V | 646 | Mach<=1 | 261 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| frozen | per ciclo | vdW V | 646 | Mach<=1, phi<=0.5 | 261 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| frozen | per ciclo | vdW V | 646 | periodico (W max/min<=1.5) | 417.2 | 200 kHz, 1.5 atm, R0 8 um | 0.23 | 0.27 | 1.21 |
| frozen | per ciclo | vdW V | 595 | tutti | 261 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| frozen | per ciclo | vdW V | 595 | Mach<=1 | 261 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| frozen | per ciclo | vdW V | 595 | Mach<=1, phi<=0.5 | 261 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| frozen | per ciclo | vdW V | 595 | periodico (W max/min<=1.5) | 417.2 | 200 kHz, 1.5 atm, R0 8 um | 0.23 | 0.27 | 1.21 |
| frozen | per ciclo | vdW P | 646 | tutti | 276.3 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| frozen | per ciclo | vdW P | 646 | Mach<=1 | 276.3 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| frozen | per ciclo | vdW P | 646 | Mach<=1, phi<=0.5 | 276.3 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| frozen | per ciclo | vdW P | 646 | periodico (W max/min<=1.5) | 445.1 | 200 kHz, 1.5 atm, R0 8 um | 0.23 | 0.27 | 1.21 |
| frozen | per ciclo | vdW P | 595 | tutti | 276.3 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| frozen | per ciclo | vdW P | 595 | Mach<=1 | 276.3 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| frozen | per ciclo | vdW P | 595 | Mach<=1, phi<=0.5 | 276.3 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| frozen | per ciclo | vdW P | 595 | periodico (W max/min<=1.5) | 445.1 | 200 kHz, 1.5 atm, R0 8 um | 0.23 | 0.27 | 1.21 |
| rebound | naive | ideale | 646 | tutti | 476.2 | 150 kHz, 3.2 atm, R0 20 um | 0.20 | 0.26 | 3.99 |
| rebound | naive | ideale | 646 | Mach<=1 | 476.2 | 150 kHz, 3.2 atm, R0 20 um | 0.20 | 0.26 | 3.99 |
| rebound | naive | ideale | 646 | Mach<=1, phi<=0.5 | 476.2 | 150 kHz, 3.2 atm, R0 20 um | 0.20 | 0.26 | 3.99 |
| rebound | naive | ideale | 646 | periodico (W max/min<=1.5) | 884.1 | 300 kHz, 3.2 atm, R0 9 um | 0.18 | 0.18 | 1.32 |
| rebound | naive | ideale | 595 | tutti | 476.2 | 150 kHz, 3.2 atm, R0 20 um | 0.20 | 0.26 | 3.99 |
| rebound | naive | ideale | 595 | Mach<=1 | 476.2 | 150 kHz, 3.2 atm, R0 20 um | 0.20 | 0.26 | 3.99 |
| rebound | naive | ideale | 595 | Mach<=1, phi<=0.5 | 476.2 | 150 kHz, 3.2 atm, R0 20 um | 0.20 | 0.26 | 3.99 |
| rebound | naive | ideale | 595 | periodico (W max/min<=1.5) | 884.1 | 300 kHz, 3.2 atm, R0 9 um | 0.18 | 0.18 | 1.32 |
| rebound | naive | vdW V | 646 | tutti | 417.9 | 150 kHz, 1.5 atm, R0 7 um | 0.23 | 0.25 | 4.18 |
| rebound | naive | vdW V | 646 | Mach<=1 | 417.9 | 150 kHz, 1.5 atm, R0 7 um | 0.23 | 0.25 | 4.18 |
| rebound | naive | vdW V | 646 | Mach<=1, phi<=0.5 | 417.9 | 150 kHz, 1.5 atm, R0 7 um | 0.23 | 0.25 | 4.18 |
| rebound | naive | vdW V | 646 | periodico (W max/min<=1.5) | 885.3 | 200 kHz, 1.5 atm, R0 8 um | 0.23 | 0.27 | 1.21 |
| rebound | naive | vdW V | 595 | tutti | 417.9 | 150 kHz, 1.5 atm, R0 7 um | 0.23 | 0.25 | 4.18 |
| rebound | naive | vdW V | 595 | Mach<=1 | 417.9 | 150 kHz, 1.5 atm, R0 7 um | 0.23 | 0.25 | 4.18 |
| rebound | naive | vdW V | 595 | Mach<=1, phi<=0.5 | 417.9 | 150 kHz, 1.5 atm, R0 7 um | 0.23 | 0.25 | 4.18 |
| rebound | naive | vdW V | 595 | periodico (W max/min<=1.5) | 885.3 | 200 kHz, 1.5 atm, R0 8 um | 0.23 | 0.27 | 1.21 |
| rebound | per ciclo | ideale | 646 | tutti | 746.3 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| rebound | per ciclo | ideale | 646 | Mach<=1 | 746.3 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| rebound | per ciclo | ideale | 646 | Mach<=1, phi<=0.5 | 746.3 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| rebound | per ciclo | ideale | 646 | periodico (W max/min<=1.5) | 1098 | 200 kHz, 1.5 atm, R0 8 um | 0.23 | 0.27 | 1.21 |
| rebound | per ciclo | ideale | 595 | tutti | 746.3 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| rebound | per ciclo | ideale | 595 | Mach<=1 | 746.3 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| rebound | per ciclo | ideale | 595 | Mach<=1, phi<=0.5 | 746.3 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| rebound | per ciclo | ideale | 595 | periodico (W max/min<=1.5) | 1098 | 200 kHz, 1.5 atm, R0 8 um | 0.23 | 0.27 | 1.21 |
| rebound | per ciclo | vdW V | 646 | tutti | 736.2 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| rebound | per ciclo | vdW V | 646 | Mach<=1 | 736.2 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| rebound | per ciclo | vdW V | 646 | Mach<=1, phi<=0.5 | 736.2 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| rebound | per ciclo | vdW V | 646 | periodico (W max/min<=1.5) | 1102 | 200 kHz, 1.5 atm, R0 8 um | 0.23 | 0.27 | 1.21 |
| rebound | per ciclo | vdW V | 595 | tutti | 736.2 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| rebound | per ciclo | vdW V | 595 | Mach<=1 | 736.2 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| rebound | per ciclo | vdW V | 595 | Mach<=1, phi<=0.5 | 736.2 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| rebound | per ciclo | vdW V | 595 | periodico (W max/min<=1.5) | 1102 | 200 kHz, 1.5 atm, R0 8 um | 0.23 | 0.27 | 1.21 |
| rebound | per ciclo | vdW P | 646 | tutti | 750.6 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| rebound | per ciclo | vdW P | 646 | Mach<=1 | 750.6 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| rebound | per ciclo | vdW P | 646 | Mach<=1, phi<=0.5 | 750.6 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| rebound | per ciclo | vdW P | 646 | periodico (W max/min<=1.5) | 1152 | 200 kHz, 1.5 atm, R0 8 um | 0.23 | 0.27 | 1.21 |
| rebound | per ciclo | vdW P | 595 | tutti | 750.6 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| rebound | per ciclo | vdW P | 595 | Mach<=1 | 750.6 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| rebound | per ciclo | vdW P | 595 | Mach<=1, phi<=0.5 | 750.6 | 200 kHz, 3.2 atm, R0 16 um | 0.18 | 0.22 | 17.87 |
| rebound | per ciclo | vdW P | 595 | periodico (W max/min<=1.5) | 1152 | 200 kHz, 1.5 atm, R0 8 um | 0.23 | 0.27 | 1.21 |

Rapporto r_W [tutti]: n 595, min 0.532, 10% 0.974, mediana 1, 90% 1.03, max 1.51

Rapporto r_W [rilevanti: naive frozen V o ideale < 1000]: n 176, min 0.532, 10% 0.866, mediana 1, 90% 1.05, max 1.24

Rapporto r_naive_fz_V [tutti]: n 525, min 0.18, 10% 0.733, mediana 0.922, 90% 1.08, max 18

Rapporto r_naive_fz_V [rilevanti: naive frozen V o ideale < 1000]: n 176, min 0.446, 10% 0.76, mediana 0.925, 90% 0.991, max 1.1

Rapporto r_naive_fz_P [tutti]: n 525, min 0.181, 10% 0.787, mediana 0.967, 90% 1.18, max 17.2

Rapporto r_naive_fz_P [rilevanti: naive frozen V o ideale < 1000]: n 176, min 0.483, 10% 0.833, mediana 0.99, 90% 1.07, max 1.31

Rapporto r_cyc_fz_V [tutti]: n 65, min 0.357, 10% 0.854, mediana 0.923, 90% 1.08, max 2.06e+06

Rapporto r_cyc_fz_V [rilevanti: naive frozen V o ideale < 1000]: n 61, min 0.357, 10% 0.844, mediana 0.923, 90% 1, max 2.06e+06

Dieci migliori H2 (E_cyc_fz_V): 261 (200/3.2/16; ideale per ciclo 284; naive ideale 189; Mach 0.18; phi 0.22; Wr 17.9); 302 (150/3.2/20; ideale per ciclo 336; naive ideale 177; Mach 0.20; phi 0.26; Wr 4.0); 336 (200/3.2/14; ideale per ciclo 375; naive ideale 267; Mach 0.25; phi 0.33; Wr 1.8); 380 (150/3.2/18; ideale per ciclo 436; naive ideale 260; Mach 0.27; phi 0.35; Wr 2.1); 392 (300/3.2/6; ideale per ciclo 1.1e+03; naive ideale 439; Mach 0.31; phi 0.35; Wr 50.0); 394 (150/3.2/22.5; ideale per ciclo 447; naive ideale 275; Mach 0.13; phi 0.15; Wr 3.2); 395 (300/2/6; ideale per ciclo 415; naive ideale 273; Mach 0.22; phi 0.24; Wr 2.4); 417 (200/1.5/8; ideale per ciclo 452; naive ideale 356; Mach 0.23; phi 0.27; Wr 1.2); 425 (200/2/9; ideale per ciclo 453; naive ideale 244; Mach 0.22; phi 0.26; Wr 5.8); 436 (100/1.5/12; ideale per ciclo 615; naive ideale 226; Mach 0.14; phi 0.15; Wr 17.1)

Dieci migliori H2 (E_cyc_fz_P): 276 (200/3.2/16; ideale per ciclo 284; naive ideale 189; Mach 0.18; phi 0.22; Wr 17.9); 323 (150/3.2/20; ideale per ciclo 336; naive ideale 177; Mach 0.20; phi 0.26; Wr 4.0); 369 (200/3.2/14; ideale per ciclo 375; naive ideale 267; Mach 0.25; phi 0.33; Wr 1.8); 408 (150/3.2/22.5; ideale per ciclo 447; naive ideale 275; Mach 0.13; phi 0.15; Wr 3.2); 414 (300/2/6; ideale per ciclo 415; naive ideale 273; Mach 0.22; phi 0.24; Wr 2.4); 421 (300/3.2/6; ideale per ciclo 1.1e+03; naive ideale 439; Mach 0.31; phi 0.35; Wr 50.0); 423 (150/3.2/18; ideale per ciclo 436; naive ideale 260; Mach 0.27; phi 0.35; Wr 2.1); 445 (200/1.5/8; ideale per ciclo 452; naive ideale 356; Mach 0.23; phi 0.27; Wr 1.2); 446 (200/2/9; ideale per ciclo 453; naive ideale 244; Mach 0.22; phi 0.26; Wr 5.8); 452 (100/1.5/12; ideale per ciclo 615; naive ideale 226; Mach 0.14; phi 0.15; Wr 17.1)

Dieci migliori H2 (E_naive_fz_V): 136 (50/1.5/20; ideale per ciclo 585; naive ideale 248; Mach 0.26; phi 0.34; Wr 295.9); 157 (150/1.5/7; ideale per ciclo 526; naive ideale 243; Mach 0.23; phi 0.25; Wr 4.2); 172 (150/3.2/20; ideale per ciclo 336; naive ideale 177; Mach 0.20; phi 0.26; Wr 4.0); 174 (150/1.5/8; ideale per ciclo 467; naive ideale 319; Mach 0.17; phi 0.18; Wr 28.5); 187 (200/3.2/16; ideale per ciclo 284; naive ideale 189; Mach 0.18; phi 0.22; Wr 17.9); 210 (200/1.5/6; ideale per ciclo 523; naive ideale 228; Mach 0.17; phi 0.18; Wr 3.8); 232 (200/2/9; ideale per ciclo 453; naive ideale 244; Mach 0.22; phi 0.26; Wr 5.8); 237 (150/2/12; ideale per ciclo 598; naive ideale 282; Mach 0.20; phi 0.26; Wr 141.3); 238 (100/1.5/10; ideale per ciclo 440; naive ideale 311; Mach 0.27; phi 0.32; Wr 4.6); 249 (100/1.5/9; ideale per ciclo 510; naive ideale 275; Mach 0.32; phi 0.38; Wr 292.5)

Mach>1: 44/595 (nuovi 44/454); phi>0.5: 140 (nuovi 127); non periodici W max/min>1.5: 338

Minimo per ciclo frozen V sui soli punti NUOVI (fuori dai punti di WP12): 597 a 150/1.2/12
Minimo naive frozen V sui soli punti NUOVI: 623.7 a 100/2.5/16 (W max/min 5.5)

| f kHz | min per ciclo frozen ideale | V | P | min naive frozen V (periodico) |
|---|---|---|---|---|
| 20 | - | 762 (1.2, 10) | 875 (1.2, 12) | 740 (1.2, 18) |
| 50 | 528 (1.2, 18) | 491 (1.2, 18) | 518 (1.2, 18) | 573 (1.2, 8) |
| 100 | 440 (1.5, 10) | 436 (1.5, 12) | 452 (1.5, 12) | 416 (1.5, 18) |
| 150 | 336 (3.2, 20) | 302 (3.2, 20) | 323 (3.2, 20) | 355 (3.2, 16) |
| 200 | 284 (3.2, 16) | 261 (3.2, 16) | 276 (3.2, 16) | 285 (3.2, 12) |
| 300 | 415 (2, 6) | 392 (3.2, 6) | 414 (2, 6) | 356 (3.2, 9) |
| 500 | 583 (2, 4) | 554 (2, 4) | 573 (2, 4) | 519 (1.5, 4) |
| 1000 | - | 803 (2.5, 2) | 833 (2.5, 2) | 746 (2, 2) |
