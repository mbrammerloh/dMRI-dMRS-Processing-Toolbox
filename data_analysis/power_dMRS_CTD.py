#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
CTD cohort, dMRS: sample size for a prospective study (2026-12-15).

Power of a two-sided Mann-Whitney test between two equal groups, by simulation with normally distributed data, for
(a) one pre-specified test (e.g. Gln DKI D at 125 ms, KI vs WT males) at alpha = 0.05, and
(b) repeating the screen of 63 tests per sex with Bonferroni alpha = 0.05 / 63.
The observed effect (Hedges g = 2.5, 6 KI vs 5 WT males) is the best of 126 tests and therefore inflated; plan with
g = 1.2-1.5 and add 15-20 % for unusable scans.
@author: Malte
"""

import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import mannwhitneyu

results_folder = Path("/media/localadmin/DATA/data/CTD/results/sex_matched_2026-12-14")
effect_sizes = [2.5, 2.0, 1.5, 1.2, 1.0, 0.8]
designs = {'single test': 0.05, 'screen of 63 tests (Bonferroni)': 0.05 / 63}
target_power = 0.8
n_sim = 4000
rng = np.random.default_rng(1)

# uncertainty of the observed effect (normal approximation of the SE of g)
g, n1, n2 = 2.5, 6, 5
se = np.sqrt((n1 + n2) / (n1 * n2) + g ** 2 / (2 * (n1 + n2)))
print(f'observed g = {g}, SE = {se:.2f}, 95% CI = [{g - 1.96 * se:.1f}, {g + 1.96 * se:.1f}]')

records = []
for design, alpha in designs.items():
    for d in effect_sizes:
        n_needed, power = np.nan, np.nan
        for n in range(3, 61):
            x = rng.normal(0, 1, (n_sim, n))
            y = rng.normal(d, 1, (n_sim, n))
            power = np.mean(mannwhitneyu(y, x, alternative='two-sided', axis=1).pvalue < alpha)
            if power >= target_power:
                n_needed = n
                break
        records.append({'design': design, 'alpha': alpha, 'effect_size_d': d, 'n_per_group': n_needed,
                        'power': power})
        print(f'{design:32s} d = {d:3.1f}: n per group = {n_needed} (power {power:.2f})')
pd.DataFrame(records).to_csv(results_folder / 'power_sample_size.csv', index=False)
