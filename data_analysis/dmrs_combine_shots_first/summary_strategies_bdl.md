# Shot-combination strategies, cohort bdl: 5 subjects, 5 sessions, 105 scans

Constrained LCModel pass (shift ±0.08 ppm) unless stated. Medians over the scans per b (n per b: 0.05: 15, 1.5: 15, 4: 15, 8: 15, 15: 15, 22: 15, 30: 15).

### LCModel FWHM (ppm), median

| bvalue   |   separate |   phase_ml |   no_alignment |
|:---------|-----------:|-----------:|---------------:|
| 50.0     |      0.024 |      0.024 |          0.024 |
| 1500.0   |      0.024 |      0.024 |          0.024 |
| 4000.0   |      0.024 |      0.021 |          0.024 |
| 8000.0   |      0.027 |      0.024 |          0.024 |
| 15000.0  |      0.027 |      0.021 |          0.021 |
| 22000.0  |      0.03  |      0.024 |          0.021 |
| 30000.0  |      0.03  |      0.03  |          0.024 |
| all      |      0.027 |      0.024 |          0.024 |

### LCModel S/N, median

| bvalue   |   separate |   phase_ml |   no_alignment |
|:---------|-----------:|-----------:|---------------:|
| 50.0     |         31 |         30 |             31 |
| 1500.0   |         26 |         26 |             27 |
| 4000.0   |         23 |         22 |             22 |
| 8000.0   |         19 |         19 |             17 |
| 15000.0  |         16 |         17 |             14 |
| 22000.0  |         15 |         15 |             10 |
| 30000.0  |         14 |         15 |              8 |
| all      |         19 |         20 |             17 |

### NAA peak per shot (model-free, 5 Hz LB), median

| bvalue   |   separate |   phase_ml |   no_alignment |
|:---------|-----------:|-----------:|---------------:|
| 50.0     |    685.142 |    677.564 |       690.822  |
| 1500.0   |    584.078 |    585.494 |       543.303  |
| 4000.0   |    468.401 |    470.234 |       388.909  |
| 8000.0   |    373.851 |    373.537 |       260.489  |
| 15000.0  |    281.419 |    281.485 |       177.205  |
| 22000.0  |    222.7   |    222.042 |       109.753  |
| 30000.0  |    197.643 |    198.264 |        83.2193 |
| all      |    373.851 |    373.537 |       272.818  |

### rejected pairs (fraction), mean

| bvalue   |   separate |   phase_ml |   no_alignment |
|:---------|-----------:|-----------:|---------------:|
| 50.0     |     0.1583 |     0.1625 |              0 |
| 1500.0   |     0.1938 |     0.1917 |              0 |
| 4000.0   |     0.1792 |     0.1889 |              0 |
| 8000.0   |     0.1625 |     0.1694 |              0 |
| 15000.0  |     0.1698 |     0.1688 |              0 |
| 22000.0  |     0.1663 |     0.1707 |              0 |
| 30000.0  |     0.1512 |     0.1602 |              0 |
| all      |     0.1687 |     0.1732 |              0 |

### applied phase corrections, circular SD (deg), median

| bvalue   |   separate |   phase_ml |   no_alignment |
|:---------|-----------:|-----------:|---------------:|
| 50.0     |    14.3141 |    14.4153 |              0 |
| 1500.0   |    24.9191 |    29.3204 |              0 |
| 4000.0   |    31.2129 |    28.9588 |              0 |
| 8000.0   |    36.701  |    34.1328 |              0 |
| 15000.0  |    44.7616 |    43.0415 |              0 |
| 22000.0  |    49.9529 |    51.9095 |              0 |
| 30000.0  |    55.1139 |    57.9756 |              0 |
| all      |    35.3014 |    34.1328 |              0 |

### SD of applied frequency corrections (Hz), median

| bvalue   |   separate |   phase_ml |   no_alignment |
|:---------|-----------:|-----------:|---------------:|
| 50.0     |     0.1076 |          0 |              0 |
| 1500.0   |     5.1019 |          0 |              0 |
| 4000.0   |     5.6136 |          0 |              0 |
| 8000.0   |     5.4796 |          0 |              0 |
| 15000.0  |     9.1304 |          0 |              0 |
| 22000.0  |     7.6944 |          0 |              0 |
| 30000.0  |     7.5482 |          0 |              0 |
| all      |     5.7043 |          0 |              0 |

### default LCModel pass locked on a wrong peak (count of 12)

| bvalue   |   separate |   phase_ml |   no_alignment |
|:---------|-----------:|-----------:|---------------:|
| 50.0     |          0 |          0 |              0 |
| 1500.0   |          0 |          0 |              0 |
| 4000.0   |          0 |          0 |              0 |
| 8000.0   |          0 |          1 |              0 |
| 15000.0  |          0 |          0 |              0 |
| 22000.0  |          1 |          1 |              1 |
| 30000.0  |          2 |          1 |              0 |
| all      |          3 |          3 |              1 |

Scans with > 30 % rejected pairs (consensus: discard): separate 0, phase_ml 0, no_alignment 0

### Paired comparison with the current pipeline (per scan)

| variant | FWHM better / equal / worse | Wilcoxon p (FWHM) | S/N higher / equal / lower | median NAA peak ratio to current |
|---|---|---|---|---|
| φ only (ML) | 56 / 36 / 13 | 3.2e-08 | 46 / 42 / 17 | 1.004 |
| no alignment | 58 / 29 / 18 | 1.6e-07 | 36 / 7 / 62 | 0.791 |

### Ratio to current: model-free integral (±0.2 ppm) vs LCModel concentration, median per b

|   bvalue |   phase_ml: NAA int |   phase_ml: NAA LCM |   phase_ml: Cr int |   phase_ml: Cr LCM |   no_alignment: NAA int |   no_alignment: NAA LCM |   no_alignment: Cr int |   no_alignment: Cr LCM |
|---------:|--------------------:|--------------------:|-------------------:|-------------------:|------------------------:|------------------------:|-----------------------:|-----------------------:|
|       50 |               0.999 |               1     |              0.999 |              1     |                   1.005 |                   0.996 |                  1     |                  0.992 |
|     1500 |               1.017 |               1.009 |              1.005 |              1.005 |                   0.936 |                   0.909 |                  0.938 |                  0.892 |
|     4000 |               1.002 |               0.991 |              0.999 |              0.978 |                   0.844 |                   0.826 |                  0.824 |                  0.804 |
|     8000 |               1.002 |               0.975 |              0.996 |              0.975 |                   0.77  |                   0.72  |                  0.772 |                  0.724 |
|    15000 |               1.005 |               0.991 |              0.995 |              0.98  |                   0.651 |                   0.619 |                  0.634 |                  0.607 |
|    22000 |               0.999 |               0.984 |              0.994 |              0.966 |                   0.507 |                   0.491 |                  0.541 |                  0.482 |
|    30000 |               1.002 |               0.995 |              0.997 |              0.971 |                   0.428 |                   0.458 |                  0.419 |                  0.415 |

### Concentrations (7 metabolites)

| variant | median %SD | median conc / current, b ≤ 1.5 | median conc / current, b ≥ 15 |
|---|---|---|---|
| current (FID-A f + φ) | 4 % | 1.000 | 1.000 |
| φ only (ML) | 4 % | 1.000 | 0.986 |
| no alignment | 5 % | 0.976 | 0.553 |

### Diffusion (105 decays: session × TM × metabolite; ADC from b ≤ 8 ms/µm²)

Between-session SD of the ADC (current, median over TM × metabolite): 0.0079 µm²/ms

| variant | median ADC (µm²/ms) | median ΔADC vs current | 90th pct |ΔADC| | median S(bmax)/S(bmin) | median ΔS(bmax)/S(bmin) | ΔS(bmax)/S(bmin) per subject |
|---|---|---|---|---|---|---|
| current (FID-A f + φ) | 0.0861 | +0.0000 | 0.0000 | 0.216 | +0.000 | +0.000 / +0.000 / +0.000 / +0.000 / +0.000 |
| φ only (ML) | 0.0894 | +0.0029 | 0.0139 | 0.219 | -0.002 | -0.004 / +0.001 / +0.018 / -0.006 / -0.003 |
| no alignment | 0.1224 | +0.0382 | 0.1205 | 0.093 | -0.109 | -0.051 / -0.109 / -0.151 / -0.136 / -0.084 |
