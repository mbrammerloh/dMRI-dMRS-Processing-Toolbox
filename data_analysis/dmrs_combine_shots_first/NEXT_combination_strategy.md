# Handoff: exploration of an optimal dMRS shot-combination strategy

Start here in a new session; everything below is established, do not re-derive.

## Done (2026-12-17, branch `dmrs-combination-strategy`, worktree `.claude/worktrees/dmrs-combination-strategy`)
Report: `COMBINATION_STRATEGIES.md`. Phase-only ML alignment is implemented as `cfg['dmrs_alignment'] =
'phase_ml'` (default unchanged; optional `cfg['dmrs_lcmodel_shift_max'] = 0.08`). Checked on all cohorts
(HC Jun/Jul + April, CTD, BDL; 729 scans): model-free integrals equal to the current pipeline, narrower lines where
FID-A frequency fits are noise, equivalent in CTD; lower LCModel concentrations at high b come from LCModel's
linewidth dependence, not lost signal. Next (user, new chat): downstream impact on the Step2 models (run Step1
into a separate prep_foldername with dmrs_alignment='phase_ml'). Scan enumeration for all cohorts:
`cohorts.py`. The sections below describe the state before this exploration.

## State (2026-12-17)
- Toolbox repo `~/Software/dMRI-dMRS-Processing-Toolbox`. Branches (unmerged, by user's choice):
  `dmrs-python-preproc` (validated Python port of the compiled MATLAB preprocessing; report
  `tests/dmrs_preproc/VALIDATION.md`) and `dmrs-combine-shots-first` (this folder; based on the first).
  Worktree: `.claude/worktrees/dmrs-combine-shots-first`. Work on a new branch off `dmrs-combine-shots-first`.
- Data: 84 HC metabolite scans (3 rats × TM {41,150,250,500} × b {0.05,1.5,4,8,15,22,30} ms/µm², NR 64–256 =
  32–128 ON/OFF pairs), enumerated by `tests/dmrs_preproc/hc_data.py:hc_scans()` (`s.is_metab`).
  Raw data via symlinks `<HC>/<session>/derivatives/matlab_reference_6838f04/raw_link/`.
- Stage-b code to modify: `src/dmri_dmrs_toolbox/dmrs/preproc/preprocess.py` (`preprocess()`), helpers in
  `preproc/fida.py` (`op_align_averages_fd_jm_conj`, `op_rmbadaverages_jm`, `nlinfit` with MaxIter 200).

## Findings to build on (README.md here)
- Current: ON and OFF aligned separately (freq + phase, nlinfit to the mean, 5.2–9.0 ppm window on FID-A's
  ppm axis, t < 0.5 s, 10 Hz LB), outliers 1.5 SD per series, pair dropped if ON or OFF bad, then summed.
- Real per-shot phase scatter grows with b (circular SD 6–18° at b 0.05, 15–40° at 8, 20–77° at 30); ON/OFF
  phases of a pair uncorrelated. Phase correction is required (without it: −15–20 % high-b signal, ADC +22 %).
- True frequency drift ≤ 0.1 Hz (b 0.05 fits), but single-shot frequency fits at high b scatter 1–4 Hz (ON),
  10–26 Hz (OFF) → line broadening 0.018 → 0.030 ppm. This is the main thing to fix.
- Alignment of phase-scattered shots overshoots by ~5 % (simulation, `simulate_bias.py`); the simulation does
  NOT reproduce the real frequency-fit failures yet.
- CRLB barely discriminates strategies (`crlb.py`); use linewidth, S/N, high-b signal and ADC instead.

## Candidate strategies to test (same metrics as run_variants.py / analyze.py)
1. Phase-only alignment (frequency fixed at 0, or one frequency per scan from the b = 0.05-like mean).
2. Block-wise frequency (e.g. per 8–16 shots) + per-shot phase.
3. Phase from a high-SNR peak only (e.g. NAA/Cr region magnitude-weighted) instead of a broad window.
4. Weighted averaging (weights from per-shot residual/SNR) instead of hard 1.5-SD rejection.

## Cheapest workflow
- Add a variant to `VARIANTS` in `run_variants.py` (monkeypatch pattern as for `no_alignment`), run
  `uv run python data_analysis/dmrs_combine_shots_first/run_variants.py --out /media/localadmin/DATA/data/HC/alignment_variants --workers 8`
  (~3 min, 15 GB for 5 variants; write to DATA, not to a job tmp dir), then `analyze.py`, `crlb.py` on that dir.
- Ground truth: extend `simulate_bias.py` (add realistic frequency-fit failures before trusting overshoot numbers).
- Tests: `uv run pytest tests/dmrs_preproc/test_units.py tests/dmrs_preproc/test_combine_shots_first.py` (fast);
  the default (`combine_shots_first=False`) must keep matching MATLAB (`test_against_matlab.py`, ~4 min).
