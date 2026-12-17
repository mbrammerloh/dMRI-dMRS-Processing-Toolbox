# Shot-combination strategies, cohort ctd: 14 subjects, 27 sessions, 519 scans

Constrained LCModel pass (shift ±0.08 ppm) unless stated. Medians over the scans per b (n per b: 0.4: 85, 1.5: 83, 4: 82, 8: 82, 15: 82, 22: 51, 30: 54).

### LCModel FWHM (ppm), median

| bvalue   |   separate |   phase_ml |   no_alignment |
|:---------|-----------:|-----------:|---------------:|
| 400.0    |     0.018  |      0.018 |         0.021  |
| 1500.0   |     0.018  |      0.021 |         0.021  |
| 4000.0   |     0.018  |      0.021 |         0.018  |
| 8000.0   |     0.018  |      0.021 |         0.0195 |
| 15000.0  |     0.021  |      0.021 |         0.021  |
| 22000.0  |     0.021  |      0.021 |         0.018  |
| 30000.0  |     0.0225 |      0.021 |         0.024  |
| all      |     0.021  |      0.021 |         0.021  |

### LCModel S/N, median

| bvalue   |   separate |   phase_ml |   no_alignment |
|:---------|-----------:|-----------:|---------------:|
| 400.0    |       26   |         26 |           27   |
| 1500.0   |       26   |         26 |           25   |
| 4000.0   |       23   |         22 |           21.5 |
| 8000.0   |       20.5 |         20 |           18   |
| 15000.0  |       17   |         17 |           14   |
| 22000.0  |       15   |         15 |           11   |
| 30000.0  |       15   |         15 |           10.5 |
| all      |       21   |         20 |           19   |

### NAA peak per shot (model-free, 5 Hz LB), median

| bvalue   |   separate |   phase_ml |   no_alignment |
|:---------|-----------:|-----------:|---------------:|
| 400.0    |    845.84  |    839.285 |        810.656 |
| 1500.0   |    759.26  |    746.948 |        678.927 |
| 4000.0   |    611.456 |    601.465 |        510.234 |
| 8000.0   |    477.516 |    474.337 |        370.138 |
| 15000.0  |    372.118 |    371.311 |        241.858 |
| 22000.0  |    371.28  |    371.684 |        231.271 |
| 30000.0  |    312.222 |    313.909 |        178.171 |
| all      |    596.515 |    591.159 |        511.237 |

### rejected pairs (fraction), mean

| bvalue   |   separate |   phase_ml |   no_alignment |
|:---------|-----------:|-----------:|---------------:|
| 400.0    |     0.1651 |     0.1665 |              0 |
| 1500.0   |     0.1635 |     0.1625 |              0 |
| 4000.0   |     0.1536 |     0.1596 |              0 |
| 8000.0   |     0.1566 |     0.1587 |              0 |
| 15000.0  |     0.1555 |     0.1574 |              0 |
| 22000.0  |     0.148  |     0.1477 |              0 |
| 30000.0  |     0.1559 |     0.1552 |              0 |
| all      |     0.1575 |     0.1591 |              0 |

### applied phase corrections, circular SD (deg), median

| bvalue   |   separate |   phase_ml |   no_alignment |
|:---------|-----------:|-----------:|---------------:|
| 400.0    |     7.0258 |     7.3628 |              0 |
| 1500.0   |    12.5898 |    12.6333 |              0 |
| 4000.0   |    20.3274 |    20.4401 |              0 |
| 8000.0   |    26.4298 |    26.6285 |              0 |
| 15000.0  |    37.4571 |    37.4435 |              0 |
| 22000.0  |    40.0797 |    40.4464 |              0 |
| 30000.0  |    47.0061 |    47.8416 |              0 |
| all      |    23.3316 |    23.5827 |              0 |

### SD of applied frequency corrections (Hz), median

| bvalue   |   separate |   phase_ml |   no_alignment |
|:---------|-----------:|-----------:|---------------:|
| 400.0    |     0.921  |          0 |              0 |
| 1500.0   |     1.018  |          0 |              0 |
| 4000.0   |     1.0208 |          0 |              0 |
| 8000.0   |     1.1831 |          0 |              0 |
| 15000.0  |     1.6189 |          0 |              0 |
| 22000.0  |     1.8735 |          0 |              0 |
| 30000.0  |     2.8026 |          0 |              0 |
| all      |     1.3263 |          0 |              0 |

### default LCModel pass locked on a wrong peak (count of 12)

| bvalue   |   separate |   phase_ml |   no_alignment |
|:---------|-----------:|-----------:|---------------:|
| 400.0    |          1 |          1 |              1 |
| 1500.0   |          3 |          1 |              2 |
| 4000.0   |          3 |          3 |              3 |
| 8000.0   |          1 |          2 |              1 |
| 15000.0  |          5 |          5 |              6 |
| 22000.0  |          4 |          4 |              4 |
| 30000.0  |          3 |          4 |              5 |
| all      |         20 |         20 |             22 |

Scans with > 30 % rejected pairs (consensus: discard): separate 1, phase_ml 2, no_alignment 0

### Paired comparison with the current pipeline (per scan)

| variant | FWHM better / equal / worse | Wilcoxon p (FWHM) | S/N higher / equal / lower | median NAA peak ratio to current |
|---|---|---|---|---|
| φ only (ML) | 101 / 291 / 127 | 9.3e-01 | 79 / 291 / 149 | 0.995 |
| no alignment | 115 / 260 / 144 | 5.0e-01 | 114 / 126 / 279 | 0.873 |

### Ratio to current: model-free integral (±0.2 ppm) vs LCModel concentration, median per b

|   bvalue |   phase_ml: NAA int |   phase_ml: NAA LCM |   phase_ml: Cr int |   phase_ml: Cr LCM |   no_alignment: NAA int |   no_alignment: NAA LCM |   no_alignment: Cr int |   no_alignment: Cr LCM |
|---------:|--------------------:|--------------------:|-------------------:|-------------------:|------------------------:|------------------------:|-----------------------:|-----------------------:|
|      400 |               0.999 |               1     |              1     |              1     |                   0.992 |                   0.989 |                  0.992 |                  0.986 |
|     1500 |               1     |               1     |              0.999 |              1     |                   0.973 |                   0.963 |                  0.979 |                  0.96  |
|     4000 |               1.001 |               1.003 |              0.998 |              1     |                   0.923 |                   0.925 |                  0.932 |                  0.915 |
|     8000 |               1     |               1.003 |              0.999 |              1     |                   0.847 |                   0.843 |                  0.842 |                  0.83  |
|    15000 |               1     |               1.001 |              0.998 |              1.004 |                   0.775 |                   0.778 |                  0.754 |                  0.753 |
|    22000 |               1     |               1.006 |              0.999 |              1.002 |                   0.662 |                   0.653 |                  0.653 |                  0.616 |
|    30000 |               1     |               1     |              0.999 |              0.997 |                   0.582 |                   0.584 |                  0.571 |                  0.548 |

### Concentrations (7 metabolites)

| variant | median %SD | median conc / current, b ≤ 1.5 | median conc / current, b ≥ 15 |
|---|---|---|---|
| current (FID-A f + φ) | 5 % | 1.000 | 1.000 |
| φ only (ML) | 5 % | 1.000 | 1.002 |
| no alignment | 5 % | 0.974 | 0.688 |

### Diffusion (567 decays: session × TM × metabolite; ADC from b ≤ 8 ms/µm²)

Between-session SD of the ADC (current, median over TM × metabolite): 0.0117 µm²/ms

| variant | median ADC (µm²/ms) | median ΔADC vs current | 90th pct |ΔADC| | median S(bmax)/S(bmin) | median ΔS(bmax)/S(bmin) | ΔS(bmax)/S(bmin) per subject |
|---|---|---|---|---|---|---|
| current (FID-A f + φ) | 0.0872 | +0.0000 | 0.0000 | 0.267 | +0.000 | 0 lower, 0 higher of 14 |
| φ only (ML) | 0.0865 | -0.0005 | 0.0074 | 0.271 | +0.002 | 6 lower, 8 higher of 14 |
| no alignment | 0.1148 | +0.0220 | 0.0774 | 0.160 | -0.076 | 14 lower, 0 higher of 14 |
