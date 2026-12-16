### LCModel FWHM (ppm), median over 12 scans

| bvalue   |   separate |   combined_2sd |   combined_1p5sd |   separate_noalign |   no_alignment |
|:---------|-----------:|---------------:|-----------------:|-------------------:|---------------:|
| 50.0     |     0.018  |         0.03   |           0.03   |             0.018  |         0.018  |
| 1500.0   |     0.021  |         0.034  |           0.032  |             0.018  |         0.018  |
| 4000.0   |     0.024  |         0.0285 |           0.03   |             0.018  |         0.0165 |
| 8000.0   |     0.024  |         0.03   |           0.027  |             0.018  |         0.0165 |
| 15000.0  |     0.0255 |         0.034  |           0.034  |             0.0195 |         0.018  |
| 22000.0  |     0.03   |         0.0335 |           0.0355 |             0.021  |         0.021  |
| 30000.0  |     0.03   |         0.037  |           0.037  |             0.021  |         0.018  |
| all      |     0.024  |         0.03   |           0.03   |             0.018  |         0.018  |

### LCModel S/N, median

| bvalue   |   separate |   combined_2sd |   combined_1p5sd |   separate_noalign |   no_alignment |
|:---------|-----------:|---------------:|-----------------:|-------------------:|---------------:|
| 50.0     |       26.5 |           23   |             23   |               26   |           29   |
| 1500.0   |       25.5 |           23   |             22.5 |               26   |           28   |
| 4000.0   |       22.5 |           23   |             23   |               23   |           24   |
| 8000.0   |       17.5 |           20.5 |             20   |               21.5 |           22.5 |
| 15000.0  |       16   |           15   |             15   |               15.5 |           17   |
| 22000.0  |       14.5 |           15.5 |             15.5 |               16.5 |           17.5 |
| 30000.0  |       15   |           15.5 |             14   |               15.5 |           15.5 |
| all      |       18   |           17.5 |             17   |               19   |           20.5 |

### rejected pairs, mean

| bvalue   |   separate |   combined_2sd |   combined_1p5sd |   separate_noalign |   no_alignment |
|:---------|-----------:|---------------:|-----------------:|-------------------:|---------------:|
| 50.0     |     5      |         1.75   |           2.3333 |             5.25   |              0 |
| 1500.0   |     6.9167 |         1.6667 |           3.5833 |             6.75   |              0 |
| 4000.0   |     8.5    |         2.5    |           3.9167 |             9.25   |              0 |
| 8000.0   |     8.6667 |         2.3333 |           4.4167 |             8.9167 |              0 |
| 15000.0  |    10.4167 |         3.1667 |           5.4167 |             9.4167 |              0 |
| 22000.0  |    12.8333 |         3.6667 |           6.5833 |            13.25   |              0 |
| 30000.0  |    16.8333 |         4.5833 |           9.6667 |            18.1667 |              0 |
| all      |     9.881  |         2.8095 |           5.131  |            10.1429 |              0 |

### SD of fitted frequency shifts (Hz), median

| bvalue   |   separate |   combined_2sd |   combined_1p5sd |   separate_noalign |   no_alignment |
|:---------|-----------:|---------------:|-----------------:|-------------------:|---------------:|
| 50.0     |     0.0837 |         7.2274 |           7.2274 |                  0 |              0 |
| 1500.0   |     2.3325 |         8.1327 |           8.1327 |                  0 |              0 |
| 4000.0   |     9.6531 |         4.7765 |           4.7765 |                  0 |              0 |
| 8000.0   |     7.1718 |         5.1158 |           5.1158 |                  0 |              0 |
| 15000.0  |     8.2224 |         5.203  |           5.203  |                  0 |              0 |
| 22000.0  |     9.097  |         6.2954 |           6.2954 |                  0 |              0 |
| 30000.0  |     9.4246 |         6.2239 |           6.2239 |                  0 |              0 |
| all      |     7.2737 |         6.1193 |           6.1193 |                  0 |              0 |

### Paired comparison with the current pipeline (84 scans)

| variant | FWHM better / equal / worse | Wilcoxon p (FWHM) | S/N higher / equal / lower |
|---|---|---|---|
| ON+OFF first, 2 SD (EM3) | 12 / 16 / 56 | 2.4e-09 | 30 / 10 / 44 |
| ON+OFF first, 1.5 SD | 13 / 12 / 59 | 1.1e-09 | 23 / 16 / 45 |
| no alignment, current outlier removal | 59 / 18 / 7 | 2.2e-09 | 41 / 18 / 25 |
| no alignment, no outlier removal | 61 / 19 / 4 | 5.0e-11 | 64 / 12 / 8 |

### Concentrations (7 analysed metabolites × 84 scans)

| variant | median %SD (analysed metabolites) | median |Δconc| vs current | 90th pct |Δconc| |
|---|---|---|---|
| current (ON/OFF separately) | 5 % | 0.0 % | 0.0 % |
| ON+OFF first, 2 SD (EM3) | 5 % | 6.7 % | 45.8 % |
| ON+OFF first, 1.5 SD | 5 % | 7.0 % | 66.5 % |
| no alignment, current outlier removal | 4 % | 8.6 % | 30.3 % |
| no alignment, no outlier removal | 4 % | 10.0 % | 35.4 % |

### Diffusion (3 rats × 4 TM × 7 metabolites = 84 decays)

Between-rat SD of the ADC (current pipeline, median over TM × metabolite): 0.0075 µm²/ms

| variant | median ADC (µm²/ms) | median |ΔADC| vs current | 90th pct |ΔADC| | median S(30)/S(0.05) | median |ΔS(30)/S(0.05)| |
|---|---|---|---|---|---|
| current (ON/OFF separately) | 0.079 | 0.0000 | 0.0000 | 0.257 | 0.000 |
| ON+OFF first, 2 SD (EM3) | 0.078 | 0.0130 | 0.0494 | 0.280 | 0.046 |
| ON+OFF first, 1.5 SD | 0.079 | 0.0100 | 0.0372 | 0.271 | 0.059 |
| no alignment, current outlier removal | 0.096 | 0.0162 | 0.0328 | 0.219 | 0.040 |
| no alignment, no outlier removal | 0.097 | 0.0202 | 0.0383 | 0.202 | 0.054 |
