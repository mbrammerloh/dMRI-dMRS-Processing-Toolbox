# Combining ON and OFF before alignment (EM3 variant): what changes, and its impact

**Question.** E. Mougel's `b_Preprocessing_FidA_9p4T_EM3.m` (19.03.2026; option `combshot1stOn = 1`) proposes to sum
the ON and OFF acquisitions of each SPECIAL pair *before* frequency/phase alignment and outlier removal. How does
this differ from the current preprocessing, and what does it do to our data?

**Decision (2026-12-17): keep the current alignment** (ON and OFF aligned and cleaned separately, then summed).

| strategy | high-b signal | linewidth | CRLB | verdict |
|---|---|---|---|---|
| current alignment | recovered, ≈ 5 % overshoot (simulation) | broadens with b (0.018 → 0.030 ppm) | reference | **keep** |
| combine ON+OFF first (EM3) | gross overshoot: the large signal from outside the voxel does not cancel | broader at all b (56/84 scans) | slightly worse (tCho) | reject |
| no alignment | 15–20 % lost (ADC +22 %) | narrowest | slightly lower, but only through the signal loss | reject |

- **EM3 fails for a structural reason.** The ON and OFF shot phases of one pair are uncorrelated (r ≈ 0 at every b,
  section 4d), so summing them before phase correction leaves the signal from outside the voxel uncancelled.
- **The current alignment's remaining flaw** is its frequency fits on single high-b shots (noise; true drift
  ≤ 0.1 Hz). They broaden the lines. A better combination strategy is the topic of the follow-up exploration
  (`NEXT_combination_strategy.md`).

Code: branch `dmrs-combine-shots-first` (based on `dmrs-python-preproc`, commit 069fe59 + this branch's
commit), `src/dmri_dmrs_toolbox/dmrs/preproc/preprocess.py` (`combine_shots_first`),
`data_analysis/dmrs_combine_shots_first/run_variants.py` and `analyze.py`.
Data: the 84 HC metabolite scans of 30 Jun, 4 Jul and 11 Jul 2025 (3 rats × TM {41, 150, 250, 500} ms ×
7 b-values).

## 1. The difference
Both pipelines use the same conversion, line broadening (10 Hz, removed after alignment), alignment function
(`op_alignAverages_fd_jm_conj`: fit to the mean, 5.2–9.0 ppm, t < 0.5 s) and outlier function
(`op_rmbadaverages_jm`). All of these files are identical between the colleague's copy and the toolbox.

| step | current (compiled app, EM2) | EM3, `combshot1stOn = 1` |
|---|---|---|
| what is aligned | every ON shot to the mean ON; every OFF shot to the mean OFF (2 × N fits) | the N pair sums ON+OFF to their mean (N fits) |
| outlier test | on ON and on OFF separately, 1.5 SD above a quadratic trend | on the pair sums, **2 SD** (`thresholdout = 2`) |
| pair dropped if | ON *or* OFF is an outlier | the pair sum is an outlier |
| what is summed | aligned ON + aligned OFF | aligned pair sums |
| saved `fidaprocess` | `fsa, phsa, metrica, badAveragesa`, `…b` | `fsc, phsc, metricc, badAveragesc` |

The motivation given in the code (J. Mosso): in *small* voxels, one of the two shots has almost no signal, so
single shots cannot be aligned.

**A bug in EM3 as written.** The combined result (`fidmocor_c`) is computed but never saved: the save section
writes `fidmocor` from the separate pipeline, which still runs unconditionally. It also sets
`nt = raw nt − 2·#outliers`. Run as it is, EM3 therefore outputs the *current* spectra with a different
normalisation. The port implements the evident intention: save the kept pair sums with `nt = 2 × kept pairs`.
The colleague should be told.

## 2. Why combining first fails on these data
In our voxels the single shots are dominated by signal that cancels in ON+OFF (signal from outside the voxel).
At b = 50, one shot carries 6–18× more energy in the alignment window than a pair sum. The stable part of the
signal relative to its shot-to-shot fluctuation drops from 10–80 (single shots) to < 1 (pair sums). The pair-sum
fits therefore chase noise and cancellation residue:
- the fitted shifts have an SD of 7.2 Hz at b = 50, against 0.08 Hz for single shots;
- frequency and phase are strongly coupled, a sign of an ill-determined fit (e.g. +18 Hz with −106°);
- applying these "corrections" broadens the lines.

The EM3 rationale (a weak single shot) does not hold here. It may hold for small mouse voxels.

## 3. Results (84 scans; five variants)
Variants:
- **current**: the compiled-app logic.
- **EM3**: combine first, 2 SD.
- **EM3 1.5 SD**: combine first with the current threshold, which isolates the effect of alignment from the effect
  of the outlier rule.
- **Two controls without alignment**: one with the current outlier removal, one with none.

![variants](fig_alignment_variants.png)

(a) LCModel linewidth, median per b. (b) Rejected pairs, mean per b. (c) ADC difference to the current pipeline per
rat × TM × metabolite (ADC from a log-linear fit over b ≤ 8 ms/µm²; bar = median).

| variant | FWHM vs current: better / equal / worse (Wilcoxon p) | median FWHM (ppm) | S/N | rejected pairs | median ADC (µm²/ms) | median \|ΔADC\| | median \|Δconc\| |
|---|---|---|---|---|---|---|---|
| current | – | 0.024 | 18 | 9.9 | 0.079 | – | – |
| EM3 (combine first, 2 SD) | 12 / 16 / 56 (2e-9) | 0.030 | 17.5 | 2.8 | 0.078 | 0.013 | 6.7 % |
| combine first, 1.5 SD | 13 / 12 / 59 (1e-9) | 0.030 | 17 | 5.1 | 0.079 | 0.010 | 7.0 % |
| no alignment, current outlier removal | 59 / 18 / 7 (2e-9) | 0.018 | 19 | 10.1 | 0.096 | 0.016 | 8.6 % |
| no alignment, no outlier removal | 61 / 19 / 4 (5e-11) | 0.018 | 20.5 | 0 | 0.097 | 0.020 | 10.0 % |

Between-rat SD of the ADC (current pipeline, median over TM × metabolite): 0.0075 µm²/ms. Full tables per b:
`summary.md`. Per scan × metabolite: `metrics.csv`.

### Example spectra
![examples](fig_example_spectra.png)

Rat 20250630, TM 41 ms. The curves are LCModel's phased data (`.coord`) with the current alignment and without
alignment (plain sum of all pairs).
- **(a) b = 0.05 ms/µm²:** the two are indistinguishable (FWHM 0.018 ppm both).
- **(b) b = 15 ms/µm²:** the aligned spectrum has broadened, partly dispersive peaks (Cr at 3.0 ppm, NAA at
  2.0 ppm; FWHM 0.037 vs 0.018 ppm). Peak heights are not areas: the higher ADC without alignment (section 4)
  refers to LCModel concentrations, not to these heights.

Files (.coord, .RAW, .CONTROL, .ps, summed .mat):
`/media/localadmin/DATA/data/HC/20250630/derivatives/alignment_variants_examples/20250630_E{52,55}/{separate,no_alignment}/`.
Script: `plot_example_spectra.py`.

## 4. Interpretation
- **EM3 versus current.** EM3 broadens the lines most at low b, where the data are best. It rejects fewer pairs
  (2.8 vs 9.9), because the 2-SD test is laxer and there is one test instead of two. The threshold is not the
  cause, though: the 1.5-SD version is just as broad. The ADC is unbiased in the median, but individual decays move
  by up to 0.17 µm²/ms (0.24 at 1.5 SD; panel c), which is noise added to the diffusion data.
- **The current alignment** is near-perfect at b = 50: the fitted shifts are ≈ 0, so it changes nothing there.
  With increasing b, its single-shot frequency fits become noisy as well: SD 7–9 Hz at b ≥ 4 ms/µm², and 709 of
  10 512 fits stop at the 200-iteration cap. The lines broaden from 0.018 to 0.030 ppm. Without alignment the
  lines stay at ≈ 0.018 ppm at all b.
- **Phase correction is still needed.** Without any alignment the median ADC rises by 22 % (0.079 → 0.097) and the
  signal at b = 30 drops. Shot-to-shot phase scatter grows with b (motion during the diffusion gradients), and an
  uncorrected sum partly cancels. That signal loss looks like faster diffusion. The narrow lines of the
  no-alignment control therefore come with a biased amplitude.
- **Likely better option.** Correct the phase of every shot, but constrain or skip the frequency correction at
  high b (the true drift is ≈ 0.1 Hz, as seen at b = 50). Examples: phase-only alignment, or a frequency fitted
  once per block of shots. This is not tested yet.

## 4b. Impact on the CRLB (LCModel %SD) of tNAA, tCr, tCho, Glu, Ins, Gln and Tau
![crlb](fig_crlb.png)

Median %SD per b (12 scans per point). Code: `crlb.py`; tables: `crlb_summary.md`.

**Conclusion.** The alignment strategy barely changes the CRLBs. It is therefore not where the strategies differ:
they differ in linewidth and in bias (section 4), not in precision.

| | tNAA | tCr | tCho | Glu | Ins | Gln | Tau |
|---|---|---|---|---|---|---|---|
| median %SD: current / EM3 2 SD / no alignment | 2 / 2 / 2 | 3 / 3 / 2 | 7 / 7 / 7 | 4 / 4 / 4 | 4 / 4 / 4 | 15 / 15.5 / 12.5 | 7 / 7 / 6.5 |
| EM3 2 SD vs current: %SD lower / equal / higher | 6 / 59 / 19 | 8 / 58 / 18 | 16 / 25 / 43 | 11 / 55 / 18 | 14 / 46 / 24 | 35 / 14 / 35 | 26 / 33 / 25 |
| no alignment vs current: %SD lower / equal / higher | 9 / 66 / 9 | 13 / 64 / 7 | 32 / 34 / 18 | 13 / 62 / 9 | 25 / 53 / 6 | 54 / 13 / 17 | 30 / 40 / 14 |
| fits with %SD ≥ 20 %: current / EM3 / no alignment | 0 / 2 / 0 | 0 / 2 / 0 | 3 / 5 / 1 | 0 / 2 / 0 | 0 / 2 / 0 | 22 / 30 / 17 | 5 / 7 / 3 |

- **EM3 (combine first)** makes the CRLBs slightly worse. The clearest case is tCho (higher %SD in 43 of 84 fits,
  Wilcoxon p = 3e-4; at b = 30, 14.5 vs 11.5 %). tNAA and tCr are 19/84 and 18/84 higher. It adds unreliable fits
  (Gln 30 vs 22 of 84).
- **No alignment** has slightly lower CRLBs (Gln: lower in 54/84 fits, p = 6e-3; tCho, Ins, Tau similar). This
  is not a gain in data quality. Its absolute CRLB (%SD × conc) falls with b by the same factor as its
  concentration estimate:

  | b (ms/µm²) | 0.05 | 1.5 | 4 | 8 | 15 | 22 | 30 |
  |---|---|---|---|---|---|---|---|
  | absolute CRLB ratio to current | 1.00 | 0.95 | 0.90 | 0.84 | 0.82 | 0.86 | 0.79 |
  | concentration ratio to current | 1.01 | 0.96 | 0.93 | 0.87 | 0.87 | 0.87 | 0.81 |

  This is the high-b signal loss of the uncorrected phase scatter (biased ADC, section 4). The CRLB, a precision
  measure, cannot see this bias.
- **Caveat: resolution.** LCModel reports %SD as whole percent (2–4 % for tNAA, tCr, Glu, Ins), so most
  comparisons for these metabolites are ties. Differences below ~1 percentage point are not resolvable.

## 4c. Do the higher aligned concentrations at high b mean recovered signal? (ground-truth simulation)
`simulate_bias.py` builds single shots from the clean mean ON and OFF FIDs of 20250630 E52 (b = 0.05), scaled by
k. It adds the single-shot noise level of the b = 30 scan E50 and independent random phases per shot. The
recovered amplitude of each strategy is compared with the true pair signal (1 = unbiased; 5 seeds; same results
for k = 0.25 and 1):

| phase scatter per shot (SD) | current alignment | no alignment | EM3 (combine first) |
|---|---|---|---|
| 0° | 1.00 | 1.00 | 1.00 |
| 10° | 1.00 | 0.99 | 1.18 |
| 30° | 1.03 | 0.92 | 1.95 |
| 60° | 1.09 | 0.73 | 3.2 |
| 90° | 1.23 | 0.55 | 4.3 |

Fitted phases in the real data (circular SD per scan) are 6–18° at b = 0.05, 15–40° at b = 8 and 20–77° at
b = 30. The observed no-alignment / current concentration ratio at b = 30 (0.81) matches the simulation at about
45° (0.78).

At that scatter:
- **No alignment** underestimates the high-b signal by roughly 15–20 %. Phase correction is needed.
- **The current alignment** recovers most of it but overshoots by roughly 5 % (amplitude added by phase-fitting
  noisy shots).
- **EM3** overshoots grossly. The phase difference between ON and OFF stops the large signal from outside the voxel
  from cancelling.

The true high-b signal, and hence the ADC, is therefore between the two, closer to the current pipeline.

**Limitation.** The simulation does not reproduce the noisy frequency fits of the real data. At b = 30 the real
shifts scatter by 1–4 Hz (ON) and 10–26 Hz (OFF), with 80–90 % of OFF shots > 2 Hz, while the true drift is
≤ 0.1 Hz. In the simulation they scatter by 0.1–0.25 Hz. Something in real high-b shots (non-white noise,
lineshape changes from motion, residual water) is missing, so the ~5 % overshoot is indicative, not a measured
bias.

**Practical consequence.** Keep the alignment, but correct phase only (or estimate the frequency once per block
or per scan). That should keep the signal recovery while removing the line broadening caused by the frequency
fits. This is to be tested next, with the same simulation plus a realistic model of the frequency-fit failures.

## 4d. Are ON and OFF phases of one pair correlated?
No. Correlation of the per-shot phase deviations (fitted by the current alignment) between the ON and OFF shot of
the same pair, 12 scans per b (`phase_correlation.py`):

| b (ms/µm²) | median r, same pair [range] | median r, unrelated shots |
|---|---|---|
| 0.05 | -0.07 [-0.52, +0.23] | +0.08 |
| 1.5 | -0.25 [-0.76, +0.42] | +0.01 |
| 4 | +0.04 [-0.50, +0.28] | +0.01 |
| 8 | -0.01 [-0.33, +0.19] | +0.01 |
| 15 | -0.15 [-0.25, +0.20] | +0.01 |
| 22 | +0.00 [-0.26, +0.33] | +0.03 |
| 30 | -0.02 [-0.24, +0.14] | +0.03 |

At b = 0.05 the fits are precise and r is still ≈ 0, so the independence is real, not fit noise. The simulation's
assumption of independent ON/OFF phases therefore holds.

## 5. How solid is this
- **Sample size.** n = 3 rats, 84 scans, one session each. The linewidth difference is consistent across scans
  (56/84 worse, 12 better).
- **LCModel FWHM resolution.** LCModel reports FWHM to 0.001 ppm, so 16–19 scans per comparison are ties.
- **No ground truth.** "Better" is judged by linewidth and S/N, which are proxies. The ADC bias of the
  no-alignment controls is an inference from the direction of the effect (lower high-b signal, higher ADC); a
  phantom or a simulation would be needed to measure the true bias.
- **ADC definition.** The ADC is a 4-point log-linear fit (b ≤ 8 ms/µm²), meant for comparison only, not the
  diffusion models of Step2. One decay (Gln, combine first at 1.5 SD) has an LCModel concentration of 0 and no
  ADC.
- **Variants run in Python only.** The EM3 bug means no MATLAB reference exists for the intended EM3 output. The
  shared functions are the validated port (see `tests/dmrs_preproc/VALIDATION.md` on `dmrs-python-preproc`).

## Rerun
```
uv run python data_analysis/dmrs_combine_shots_first/run_variants.py --out <dir> --workers 8   # ~3 min
uv run python data_analysis/dmrs_combine_shots_first/analyze.py <dir>
uv run python data_analysis/dmrs_combine_shots_first/crlb.py <dir>
uv run python data_analysis/dmrs_combine_shots_first/simulate_bias.py <dir>          # ~15 s
uv run python data_analysis/dmrs_combine_shots_first/phase_correlation.py <dir>
uv run pytest tests/dmrs_preproc/test_combine_shots_first.py
```

## Next step
Done 2026-12-17: see `COMBINATION_STRATEGIES.md` (recommendation: phase-only ML alignment; open item: 3.7 % lower
high-b concentrations than the current pipeline). Show this to E. Mougel together with the EM3 save bug.
