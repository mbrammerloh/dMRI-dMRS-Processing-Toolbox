# Shot-combination strategies for dSPECIAL (follow-up to the EM3 study, README.md)

**Question.** The current alignment (FID-A: frequency + phase fitted per shot, ON and OFF separately) broadens the
lines at high b (0.018 → 0.030 ppm) because single-shot frequency fits are noise (true drift ≤ 0.1 Hz). Which
combination strategy gives the narrowest lines without biasing the high-b signal?

**Recommendation: phase-only alignment (`phase_ml`).** f = 0, closed-form maximum-likelihood phase per shot over the
current 0.5–4.3 ppm window, reference re-estimated once from the phase-aligned shots; ON/OFF separate, 1.5-SD
outliers and pair rule unchanged. Open item before adopting it: it gives 3.7 % lower high-b concentrations
(ADC +0.004 µm²/ms, half the between-rat SD) than the current pipeline, and the data cannot tell which is closer
to the truth (section 4).

| strategy (code name) | linewidth b = 30 | S/N | conc. b ≥ 15 vs current | ΔADC vs current | verdict |
|---|---|---|---|---|---|
| current: FID-A f + φ (`separate`) | 0.030 ppm | 18 | 1 | 0 | reference |
| **φ only, ML (`phase_ml`)** | **0.0195** | **20** | 0.963 | +0.004 | **recommend** |
| φ only + robust outliers (`phase_ml_mad`) | 0.0195 | 20 | 0.958 | +0.004 | reject: 11 scans > 30 % rejected at low b |
| f per 8-shot block + φ (`block_freq`) | 0.024 | 19 | 0.970 | +0.003 | reject: still 1.6–2.7 Hz frequency jitter |
| φ of the localized part (`inner_phase`) | 0.0195 | 17.5 | 0.910 | +0.009 | reject: noisy phases, S/N lower in 43/84 scans |
| MRS4Brain published: NAA window, median, 12 Hz (`mrs4brain_pub`) | 0.024 | 20 | 1.017 | +0.004 | reject: f scatter up to 13 Hz, rat-inconsistent high-b signal |
| no alignment (`no_alignment`) | 0.018 | 20.5 | 0.842 | +0.020 | reject (phase loss) |

Linewidth and S/N: medians of the constrained LCModel pass (section 3), 84 scans (S/N: all b).

Code: toolbox repo, commit c8fb60d (+ the commit that adds this report), branch `dmrs-combination-strategy`
(based on `dmrs-combine-shots-first`, a83243a): `data_analysis/dmrs_combine_shots_first/strategies.py`,
`run_variants.py`, `analyze_strategies.py`, `simulate_strategies.py`, `tests/dmrs_preproc/test_strategies.py`.
Data: `/media/localadmin/DATA/data/HC/combination_strategies/` (21 GB; `metrics.csv` copied here as
`metrics_strategies.csv`). Tables: `summary_strategies.md`, `simulate_strategies.md`. Figure: `fig_strategies.pdf`.

## 1. What the literature recommends, and what applies here
- **Near et al. 2021** (NMR Biomed 34:e4257, SVS preprocessing consensus): full-spectrum spectral registration;
  if single transients lack SNR, align sums of 4–8 transients; unsupervised outlier removal, discard a dataset
  with > 30 % corrupted transients; combine by the arithmetic mean divided by the number kept (already true here:
  `lcmodel.py` divides by nt = 2K). SPECIAL needs a dedicated alignment.
- **Ligneul et al. 2024** (MRM 91:860, dMRS consensus): per-shot phase/frequency correction, most important at high
  b; outlier removal per b; keep phase cycles complete when dropping shots (the pair rule does). Motion amplitude
  rescaling needs water (metabolite cycling), which these data do not have.
- **Mosso et al. 2023** (MRM, DW-SPECIAL) and **Alves et al. 2026** (MAGMA, MRS4Brain): align on the NAA peak
  (2.01 ppm) to the median with 12 Hz LB; frequency corrections small (navigator B0 update every TR), phase
  corrections growing with b. The compiled app we ported uses 0.5–4.3 ppm, the mean and 10 Hz instead. MRS4Brain
  also recommends combining ON+OFF first ("small voxel"), which the EM3 study rejected for these data.

## 2. Signal-processing findings that shaped the strategies
- **Single ISIS shots are dominated by signal that cancels in ON+OFF.** In 0.5–4.3 ppm, (ON − OFF)/2 carries 12×
  the energy of the localized (ON + OFF)/2 at b = 0.05 (18× in the Cr/Cho band, 3.4× even at NAA) and 2.4× at
  b = 30 (20250630 E52, E50). This is metabolite signal from outside the voxel along the ISIS direction (and
  lipids at high b). Per-shot alignment of ON or OFF therefore mostly locks the phase of that signal; this is what
  makes it cancel, and why aligning pair sums (EM3) fails. An NAA-only window does not avoid it.
- **Frequency per shot is not worth estimating.** True drift ≤ 0.1 Hz, single-shot fit error 1–26 Hz: estimating f
  only adds noise. FID-A's warm start is not the cause (cold-start fits scatter identically).
- **Phase with f = 0 has a closed form** (ML: φ_k = angle⟨shot_k, ref⟩), no local minima, no iterations. The mean
  of phase-scattered shots is an attenuated reference (halved at b = 30), hence one re-estimation pass.
- **Localized and cancelling parts do not share one phase per shot at high b**: their phase difference has a
  circular SD of 20–60° at b = 30 (5–23° at b = 0.05) in a per-shot two-component fit. The ground-truth
  simulation reproduces the real frequency-fit scatter of the current pipeline only with such decorrelation
  (OFF: 8.9 Hz simulated at 45° vs 10.5 Hz real), which supports it as the cause of the fit failures.
- **LCModel locks on a wrong singlet** in some high-b spectra with its default shift range (−0.2…+0.3 ppm): data
  shift 0.12–0.15 ppm, FWHM ≈ 0.22 ppm, concentrations ÷ 10. This happens with every strategy (2–4 of 84 scans,
  b = 15–30; the current pipeline: 2 scans at b = 22) and made two strategies look broken in a first test. All
  numbers here use a second, constrained LCModel pass (SHIFMN/SHIFMX = ∓0.08 ppm); correct fits shift
  0.015–0.018 ppm.

## 3. Real data (84 scans, 3 rats × 4 TM × 7 b), `summary_strategies.md`
- **Linewidth**: `phase_ml` median FWHM 0.018 ppm (current 0.024), at b = 30 0.0195 vs 0.030; narrower in 63/84
  scans, wider in 3 (Wilcoxon p = 3e-11). S/N 20 vs 18. Model-free NAA peak height +1.7 % overall (+11 % at
  b = 8). Rejected pairs unchanged (16 %).
- **Concentrations**: unchanged at b ≤ 1.5 (0.997), −3.7 % at b ≥ 15; S(30)/S(0.05) −0.008, the same sign in all
  3 rats (−0.007/−0.008/−0.008); ADC (b ≤ 8) +0.004 µm²/ms (between-rat SD 0.008).
- **Robust outliers** (modified z > 3.5 on the FID-A metric) reject 25 % at b = 1.5 (11 scans above the 30 %
  consensus limit): at high SNR the metric is dominated by physiology and its MAD is small. At high b they keep
  more pairs (5 % rejected) but S/N gains only 0.5.
- **`inner_phase`** works in simulation but not on real data: its applied phases scatter 43° (vs 25°), S/N is
  lower in 43/84 scans and high-b concentrations drop 9 %. The two-component model is too noisy (condition 2–3)
  or too simple for real single shots.
- **`mrs4brain_pub`**: frequency fits on the narrow NAA window scatter up to 13 Hz at b = 30, lines 0.024 ppm, and
  the high-b signal differs between rats (+0.019/−0.006/+0.049); on one scan NAA was +32 % (self-alignment bias of
  a narrow window).

## 4. Ground-truth simulation (`simulate_strategies.md`)
Shots built from the real localized and cancelling spectra of E52 (b = 0.05) and E50 (b = 30) with their noise,
per-shot phase SD 8° / 60°, an extra phase of the cancelling part (σ_Δ = 0, 20, 45°) and optionally 10 %
corrupted shots; 5 seeds. Amplitude ratio = projection of the sum on the true pair signal (1 = unbiased; the
metric has a +3–5 % floor from leakage, compare strategies with each other).
- σ_Δ = 0 (one phase per shot): current, `phase_ml`, `block_freq`, `inner_phase` identical (1.05 at b = 30);
  `mrs4brain_pub` 0.985; no alignment 0.63.
- σ_Δ = 20 / 45° at b = 30: `inner_phase` 1.045 / 1.048, current 1.018 / 0.976, `phase_ml` 1.015 / 0.929 (seed SD
  0.06–0.14). The current pipeline's frequency freedom partly follows the decorrelated part, at the cost of
  8.9 Hz jitter and broader lines.
- The real-data difference (current 3.7 % above `phase_ml` at high b) matches σ_Δ between 20 and 45°. If that is
  the truth, both underestimate the high-b signal there, `phase_ml` by ~5 % more; if σ_Δ is small, they are
  equal and `phase_ml` is simply cleaner.
- With 10 % corrupted shots the MAD rule rejects about the corrupted ones (80/98 pairs kept) and keeps 97.8/98
  without corruption (1.5 SD: 84.8) — correct in simulation, but see its failure at low b on real data.

## 5. How solid is this
- **n = 3 rats**, one session each; per-scan differences are consistent (63/84), the ADC shift is half the
  between-rat SD.
- **No ground truth in vivo.** The decorrelation σ_Δ is estimated from a two-component fit whose noise-only
  expectation ignores model misfit (lower bound), and the simulation is an idealised two-component model.
- **LCModel**: FWHM reported in 0.0015-ppm steps (ties); results depend on the constrained shift range.
- **Python only**; `preprocess.py` is unchanged, the strategies are patched in for this study.

## 6. Next steps
1. Decide whether the 3.7 % high-b difference matters for the Step2 models; if yes, measure σ_Δ independently
   (e.g. a scan with metabolite cycling, or a phantom with controlled motion).
2. If `phase_ml` is adopted: add it to `preprocess.py` as an option (default unchanged, so `test_against_matlab`
   still holds), then rerun Step1/Step2 for the HC data.
3. Independently of the strategy: constrain the LCModel shift range in `lcmodel.py` (wrong-peak fits in 2/84
   scans of the current pipeline).

## Rerun
```
uv run python data_analysis/dmrs_combine_shots_first/run_variants.py --out <dir> --workers 8 \
    --variants separate no_alignment mrs4brain_pub phase_ml block_freq inner_phase phase_ml_mad   # ~10 min, 21 GB
uv run --with tabulate python data_analysis/dmrs_combine_shots_first/analyze_strategies.py <dir> \
    --fig-dir data_analysis/dmrs_combine_shots_first
uv run --with tabulate python data_analysis/dmrs_combine_shots_first/simulate_strategies.py --workers 8   # ~2 min
uv run pytest tests/dmrs_preproc/test_strategies.py
```
