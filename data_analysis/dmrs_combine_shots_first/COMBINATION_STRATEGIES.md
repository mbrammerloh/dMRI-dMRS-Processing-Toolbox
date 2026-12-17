# Shot-combination strategies for dSPECIAL (follow-up to the EM3 study, README.md)

**Question.** The current alignment (FID-A: frequency + phase fitted per shot, ON and OFF separately) broadens the
lines at high b (0.018 → 0.030 ppm) because single-shot frequency fits are noise (true drift ≤ 0.1 Hz). Which
combination strategy gives the narrowest lines without biasing the high-b signal?

**Recommendation: phase-only alignment (`phase_ml`).** f = 0, closed-form maximum-likelihood phase per shot over the
current 0.5–4.3 ppm window, reference re-estimated once from the phase-aligned shots; ON/OFF separate, 1.5-SD
outliers and pair rule unchanged. **Implemented** as a preprocessing option (2026-12-17, section 5):
`cfg['dmrs_alignment'] = 'phase_ml'` (default `'fida'` unchanged, MATLAB comparison still passes).

**Generalises to all cohorts (section 6; 729 scans: HC June/July, HC April, CTD, BDL).** `phase_ml` never loses
signal: its model-free NAA/Cr integrals equal the current pipeline's within −1 to +2 % (Cr up to +9 % in April)
at every b in every cohort. It narrows the lines where FID-A's
single-shot frequency fits are noise (HC, April, BDL) and changes nothing where they are well behaved (CTD).
**The earlier open item is largely resolved:** the 4–12 % lower LCModel concentrations at higher b (HC, April,
BDL) are not lost signal (the integrals are equal) but LCModel quantifying the current pipeline's broader lines
higher; because that broadening grows with b, the current pipeline carries a b-dependent LCModel bias that
`phase_ml` avoids. Which absolute LCModel value is right remains unknown.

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
`metrics_strategies_hc.csv`). Tables: `summary_strategies_hc.md`, `simulate_strategies.md`. Figure:
`fig_strategies_hc.pdf`. Other cohorts: section 6 (data in `<cohort>/combination_strategies*` on DATA).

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

## 3. Real data (84 scans, 3 rats × 4 TM × 7 b), `summary_strategies_hc.md`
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

## 5. Implementation (toolbox code)
- `fida.op_align_averages_phase_ml` (same signature and output convention as `op_align_averages_fd_jm_conj`;
  fs = 0), selected by `preprocess(..., alignment='phase_ml')` in both the separate and the combine-first branch.
- `processing_dmrs(..., alignment=..., lcmodel_shift_max=...)`; Step1: `cfg['dmrs_alignment']` (`'fida'` |
  `'phase_ml'`) and `cfg['dmrs_lcmodel_shift_max']` (`None` = app default −0.2…+0.3 ppm; `0.08` recommended,
  wrong-peak fits in 3–20 scans per cohort otherwise). Both need the python backend. Documented in
  `README_dMRS.md`.
- Tests (`tests/dmrs_preproc/test_strategies.py`): the production function equals the analysis strategy
  bit-for-bit on synthetic data; on real data (20250630 E50) `preprocess(alignment='phase_ml')` gives the same
  summed FID as the analysis patch; the default LCModel control file is unchanged and `shift_max` changes only the
  two SHIF lines. `test_against_matlab.py`: 549 passed (default path unchanged; FILBAS is now compared by file
  name, because the reference holds the absolute basis path of the checkout it was made from).
- To assess the downstream impact, run Step1 twice into different `prep_foldername`s, once with
  `dmrs_alignment='phase_ml'` (and the same `dmrs_lcmodel_shift_max` in both runs).

## 6. All cohorts (`summary_strategies_{hc,hc_april,ctd,bdl}.md`, `fig_strategies_*.pdf`)
Scans enumerated by `cohorts.py`: Method `special*`, water suppression on (`PVM_WsOnOff`; the CTD water references
also have 4–8 repetitions), ≥ 16 ON/OFF pairs; coil type from the number of receive channels (CTD Nov 2025
sessions: 2 channels = `'mouse'`, as in the CTD ScanList). For decays, one scan per (session, TM, b) (most
repetitions, then the later scan; 15 repeats in CTD). 2 of 521 CTD scans could not be read (E30 of rat 1836: no
fid; E43 of 20251210: truncated rawdata.job0). Basis sets exist for TM 41/150/250/500: CTD TM 120 and 245 use
150 and 250, April TM 350 uses 250 (Step1's nearest-TM rule; same basis for all variants, so comparisons hold).
CTD and BDL: 3 variants (current, `phase_ml`, none); April: all 7.

| cohort | scans (subjects) | FID-A f SD lowest b / b = 30 | FWHM `phase_ml` better / equal / worse (p) | integral ratio NAA (Cr), all b | LCModel conc ratio, high b | ΔADC (between-session SD) |
|---|---|---|---|---|---|---|
| HC Jun/Jul | 84 (3) | 0.08 / 9.4 Hz | 63 / 18 / 3 (3e-11) | 0.998–1.005 (1.00–1.02) | 0.94–0.97 | +0.004 (0.008) |
| HC April | 21 (1) | 1.2 / – Hz (b ≤ 22) | 17 / 1 / 3 (3e-4) | 1.00–1.02 (1.00–1.09) | 0.87–0.95 (b 1.5–22) | +0.028 (–; 3-point ADC) |
| CTD | 519 (14) | 0.9 / 2.8 Hz | 101 / 291 / 127 (0.93) | 0.999–1.001 (0.998–1.000) | 1.00 | −0.0005 (0.012) |
| BDL | 105 (5) | 0.11 / 7.5 Hz | 56 / 36 / 13 (3e-8) | 1.00–1.02 (0.99–1.01) | 0.97–0.99 | +0.003 (0.008) |

- **Model-free check.** Complex integrals |Σ S| over ±0.2 ppm around NAA and Cr are unchanged by frequency jitter
  inside the window and reduced only by phase incoherence. For HC, widening the NAA window from ±0.1 to ±0.4 ppm
  keeps the ratio at 1.000 ± 0.007 (no area hidden in the broader lines' tails); at ±0.05 ppm it is 0.96–0.99
  (not understood; the narrower window is most sensitive to the line centre).
- **CTD**: the current FID-A fits stay at 0.5–1.9 Hz at all b and are white (lag-1 autocorrelation ≈ 0): no drift,
  and no broadening for `phase_ml` to remove. The per-b median linewidths differ only by LCModel's 0.003-ppm
  reporting step. The two strategies are equivalent there.
- **April**: frequency fits are white too (lag-1 ≈ 0.1, no drift), but noisier at b = 0.05 (1.2 Hz vs 0.1 Hz in
  June/July); the current pipeline broadens already at b = 4 (0.029 ppm vs 0.015). Its LCModel concentrations
  are 7–12 % above `phase_ml` at b = 1.5–4 while the integrals are equal or lower; the ADC (only b = 0.05, 1.5, 4
  ≤ 8 ms/µm², one rat) therefore shifts by +0.028 µm²/ms — the largest LCModel-linewidth effect seen.
- **Phase correction is indispensable everywhere**: without it the NAA integral at b = 30 is 58 % (CTD), 43 %
  (BDL) and 82 % (HC) of the aligned one.
- **LCModel wrong-peak fits** with the default shift range, current pipeline: HC 2/84, April 1/21, CTD 20/519,
  BDL 3/105.

## 7. How solid is this
- **n = 3 rats**, one session each; per-scan differences are consistent (63/84), the ADC shift is half the
  between-rat SD.
- **No ground truth in vivo.** The decorrelation σ_Δ is estimated from a two-component fit whose noise-only
  expectation ignores model misfit (lower bound), and the simulation is an idealised two-component model.
- **LCModel**: FWHM reported in 0.0015-ppm steps (ties); results depend on the constrained shift range.
- **Python only**; `preprocess.py` is unchanged, the strategies are patched in for this study.

## 8. Next steps
1. (Next chat) Downstream impact: run Step1 with `dmrs_alignment='phase_ml'` into a separate `prep_foldername`,
   then the Step2 models, and compare with the default; use `dmrs_lcmodel_shift_max = 0.08` in both runs.
2. Understand why LCModel quantifies broader lines higher (lineshape/baseline/MM interplay); a simulation with
   known areas and broadened lines through the same LCModel control would settle which absolute value is right.
3. Optional: measure the localized-vs-cancelling phase decorrelation σ_Δ independently (metabolite cycling or a
   motion phantom).
4. ~~Add `phase_ml` to `preprocess.py`~~ done (section 5); ~~constrain the LCModel shift~~ available as option.

## Rerun
```
# all cohorts: --cohort hc | hc_april | ctd | bdl (CTD ~30 min with 3 variants on 8 workers)
uv run python data_analysis/dmrs_combine_shots_first/run_variants.py --cohort ctd --out <dir> --workers 8 \
    --variants separate phase_ml no_alignment
uv run --with tabulate python data_analysis/dmrs_combine_shots_first/analyze_strategies.py <dir> \
    --fig-dir data_analysis/dmrs_combine_shots_first --tag _ctd
uv run python data_analysis/dmrs_combine_shots_first/run_variants.py --out <dir> --workers 8 \
    --variants separate no_alignment mrs4brain_pub phase_ml block_freq inner_phase phase_ml_mad   # ~10 min, 21 GB
uv run --with tabulate python data_analysis/dmrs_combine_shots_first/analyze_strategies.py <dir> \
    --fig-dir data_analysis/dmrs_combine_shots_first
uv run --with tabulate python data_analysis/dmrs_combine_shots_first/simulate_strategies.py --workers 8   # ~2 min
uv run pytest tests/dmrs_preproc/test_strategies.py
```
