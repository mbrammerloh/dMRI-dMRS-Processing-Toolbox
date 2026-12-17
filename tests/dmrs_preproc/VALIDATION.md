# Validation of the Python dMRS preprocessing port against the compiled MATLAB app

Port: `src/dmri_dmrs_toolbox/dmrs/preproc/` (commit 069fe59, branch `dmrs`). Reference: the compiled app
`processing_dmrs_matlab` (MRS4Brain/FID-A scripts) of toolbox commit 6838f04, run with MATLAB Runtime R2025a on this
machine. Data: all 96 dSPECIAL scans of the HC rats of 30 Jun, 4 Jul and 11 Jul 2025:
- 84 metabolite scans: 3 rats × TM {41, 150, 250, 500} ms × 7 b-values, NR 64–256.
- 12 b = 50, NR = 1 scans.

Validated on 2026-12-16.

## How the comparison is done
- **References.** Generated once per scan with the compiled app (`tests/dmrs_preproc/make_matlab_reference.py`)
  and cached on `/media/localadmin/DATA/data/HC/<session>/derivatives/matlab_reference_6838f04/scans/<scan>/`
  (3.6 GB). The Bruker study folders are reached through symlinks that carry the original
  `yyyyMMdd_HHmmss_...` study names (`raw_link/`), because the MATLAB code takes the date from the folder name.
- **Comparison.** The port is run on every scan (`validate_against_matlab.py`), and every saved `.mat` field,
  `.RAW`, `.CONTROL` and LCModel `.coord` is compared with the reference. Per-scan numbers:
  `validation_results_hc.jsonl`, `validation_results_synthetic.jsonl`.
- **Tests.** `uv run pytest tests/dmrs_preproc` (592 tests, ~4 min, 8 workers):
  - T0 `test_units.py`: no data needed.
  - T1/T3 `test_against_matlab.py`: cached references.
  - T2 `test_end_to_end.py`: `Step1_preproc` with a generated ScanList. One test needs the MATLAB Runtime.

## Result
| what | result (96 scans; 84 for LCModel) |
|---|---|
| stage a: every field and array of `raw/*.mat` (header values, ser/fid data, coil-combined `datajob0`) | **bit-identical in 96/96** |
| stage b: rejected averages (`badAveragesa/b`) | **identical in 96/96** |
| stage b: all non-data fields of processed / summed `.mat` (nt, multiplicity, process.*, params) | **identical** |
| stage b: alignment frequency / phase per average | max \|Δ\| 1.0e-5 Hz / 7e-6° (median over scans 1.3e-7 Hz) |
| stage b: outlier metric | max 2.7e-8 relative |
| stage b: processed FIDs (per pair) / summed FID | max 4.3e-6 / 1.4e-7 relative to the maximum |
| stage c: `.CONTROL` (TITLE date masked) | **identical in 84/84** |
| stage c: `.RAW` writer given MATLAB's summed FID | **byte-identical in 84/84** |
| stage c: `.RAW` from the Python pipeline | never byte-identical: median 374 of 4103 lines differ in the 6th significant digit; max 3.3e-7 relative to the maximum |
| LCModel concentration tables (`.coord`) | **identical in 80/84**; 4 differ (see below) |
| `Step1_preproc` → `nifti_quantified/dmrs_<metab>.nii.gz` (20250630, TM 41, Python vs MATLAB backend) | 22/23 series bit-identical; Asp (not analysed, %SD 999) differs by 0.3 % |
| runtime per scan (stages a+b, 1 thread) | Python median 1.5 s (max 5.2 s); MATLAB app median 21 s wall incl. Runtime start-up and LCModel |

The four LCModel tables that differ:
| scan | difference |
|---|---|
| 20250704 E41 (TM 41, b = 22000) | all concentrations scaled by ~1 % (Cr+PCr 8.51e-4 → 8.60e-4). Ratios to Cr+PCr change ≤ 0.1 % (NAA+NAAG/Cr 12.848 → 12.851) |
| 20250630 E52 | Asp only (%SD 999) |
| 20250630 E34 | Lac only (%SD 999) |
| 20250704 E38 | Asc only, ratio 1.422 → 1.423 |

## Why the floating-point results are not bit-identical (and cannot be made so)
- **Stage a is bit-identical**, which shows that the parser, the int32 reading and the arithmetic order all
  match. Two MATLAB specifics had to be reproduced for that:
  - MATLAB evaluates scalar `cos`/`sin` with **fdlibm**, not glibc. For one coil phase of 20250704 the two differ
    by 1 ulp. `fdlibm.py` matches Java StrictMath bit for bit on 5 685 test arguments.
  - The MATLAB colon operator, `round` and `str2double` semantics.
- **The `nlinfit` port follows MATLAB's iteration path exactly.** For a fit that needs 125 Levenberg–Marquardt
  iterations, MATLAB's result lies on the port's iteration path to 5e-9 at iteration 125. This is also how the
  effective **MaxIter = 200** of the R2025a Runtime was found:
  - with MaxIter 200: max \|Δf\| 3.7e-7 Hz on 20250630 E50;
  - with 199 or 201: 2.8e-3 Hz;
  - with 100 (the old documented default): 1.7 Hz.
- **The remaining differences start in the FFTs.** numpy uses pocketfft; MATLAB uses FFTW 3.3.8 and MKL. Swapping
  in pyFFTW (FFTW 3.3.x) does not reduce them, and neither does using fdlibm for the complex exponentials of the
  alignment. They are last-bit differences (well-conditioned fits agree to ~1e-9 Hz, the scale of nlinfit's TolX).
- **Noisy fits amplify these last-bit differences.** 709 of the 10 512 alignment fits are single averages so noisy
  that SSE ≈ signal energy. They hit MaxIter unconverged, in MATLAB as in the port, and there last-bit differences
  grow to ≤ 1e-5 Hz. The summed FID then differs at ≤ 1.4e-7 relative. That is enough to flip the 6th printed digit
  of some `.RAW` values.
- **LCModel amplifies tiny input differences on some scans.** LCModel itself is deterministic: re-running it on
  MATLAB's `.RAW` reproduces MATLAB's `.coord` exactly. But adding 1e-7 relative noise to MATLAB's own summed FID of
  20250704 E41 moves the analysed metabolites by up to 1.3 %, the same size as the Python-vs-MATLAB difference
  there (1.4 %). For 20250630 E50 the same noise changes nothing. So the 4 differing tables are LCModel's
  sensitivity to input noise at the 1e-7 level, not a porting error.

## Adversarial cases (T3)
Perturbed copies of real scans (`synthetic.py`), processed by both the compiled app and the port:
- ±20 Hz linear frequency drift plus phase jumps (on a high-SNR and a low-SNR scan);
- injected outliers, one near the 1.5-SD threshold;
- NR = 8 and NR = 4;
- a 2-coil "mouse" layout.

| case | stage a | bad averages (on / off) | max Δf (Hz) | summed FID | LCModel table |
|---|---|---|---|---|---|
| syn101_drift_from_E52 | exact | [3, 23, 27] / [3] (same) | 9.3e-04 | 1.1e-05 | max 0.47 % (fits at MaxIter: 4) |
| syn102_drift_from_E50 | exact | [9, 29, 68, 71, 72, 91] / [28, 45, 49, 71, 76, 95] (same) | 3.8e-06 | 3.7e-08 | max 0.33 % (fits at MaxIter: 89) |
| syn103_outliers_from_E52 | exact | [6, 13] / [23] (same) | 6.1e-07 | 8.1e-09 | identical |
| syn104_nr8_from_E52 | exact | [] / [] (same) | 1.5e-08 | 1.6e-09 | identical |
| syn105_nr4_from_E52 | exact | [] / [] (same) | 4.4e-09 | 1.4e-09 | identical |
| syn106_mouse2coil_from_E52 | exact | [3, 23, 27] / [3] (same) | 3.0e-07 | 6.8e-09 | identical |

## Per scan (HC)
Δ = Python − MATLAB, maximum over averages; summed FID: max |Δ| relative to the maximum.

| scan | TM | b | NR | stage a | bad avg | max Δf (Hz) | max Δφ (°) | summed FID | .RAW lines ≠ | LCModel table |
|---|---|---|---|---|---|---|---|---|---|---|
| 20250630 E26 | 500 | 30000 | 256 | exact | same | 4.0e-07 | 3.0e-07 | 8.9e-09 | 612 | identical |
| 20250630 E27 | 500 | 8000 | 128 | exact | same | 1.8e-07 | 1.5e-07 | 4.3e-09 | 417 | identical |
| 20250630 E28 | 500 | 50 | 64 | exact | same | 9.9e-08 | 3.5e-08 | 3.5e-09 | 407 | identical |
| 20250630 E29 | 500 | 22000 | 196 | exact | same | 2.1e-06 | 1.7e-06 | 6.6e-08 | 2008 | identical |
| 20250630 E30 | 500 | 4000 | 128 | exact | same | 7.7e-07 | 4.1e-07 | 1.3e-08 | 1095 | identical |
| 20250630 E31 | 500 | 15000 | 128 | exact | same | 8.0e-06 | 3.9e-06 | 2.8e-09 | 217 | identical |
| 20250630 E32 | 500 | 1500 | 96 | exact | same | 1.7e-06 | 6.7e-07 | 1.9e-08 | 1875 | identical |
| 20250630 E33 | 500 | 50 | 1 | exact | same | 1.1e-08 | 1.2e-09 | 4.8e-11 | — | — (NR=1: no LCModel, as MATLAB) |
| 20250630 E34 | 150 | 30000 | 196 | exact | same | 3.2e-07 | 6.2e-07 | 4.2e-09 | 627 | max 0.0 % |
| 20250630 E35 | 150 | 8000 | 96 | exact | same | 9.3e-08 | 4.9e-08 | 1.5e-09 | 336 | identical |
| 20250630 E36 | 150 | 50 | 64 | exact | same | 5.0e-07 | 1.5e-07 | 9.0e-09 | 1155 | identical |
| 20250630 E37 | 150 | 22000 | 128 | exact | same | 5.4e-08 | 4.2e-08 | 1.1e-09 | 190 | identical |
| 20250630 E38 | 150 | 4000 | 96 | exact | same | 8.7e-08 | 4.1e-08 | 1.8e-09 | 330 | identical |
| 20250630 E39 | 150 | 15000 | 128 | exact | same | 5.0e-08 | 3.0e-08 | 1.3e-09 | 166 | identical |
| 20250630 E40 | 150 | 1500 | 64 | exact | same | 4.3e-06 | 1.3e-06 | 4.9e-08 | 2612 | identical |
| 20250630 E41 | 150 | 50 | 1 | exact | same | 1.2e-08 | 3.3e-09 | 7.0e-11 | — | — (NR=1: no LCModel, as MATLAB) |
| 20250630 E42 | 250 | 30000 | 256 | exact | same | 2.3e-07 | 1.8e-07 | 4.9e-09 | 477 | identical |
| 20250630 E43 | 250 | 8000 | 128 | exact | same | 1.8e-07 | 7.3e-08 | 2.7e-09 | 417 | identical |
| 20250630 E44 | 250 | 50 | 64 | exact | same | 4.9e-07 | 1.5e-07 | 1.5e-08 | 1235 | identical |
| 20250630 E45 | 250 | 22000 | 196 | exact | same | 1.1e-07 | 7.7e-08 | 1.5e-09 | 257 | identical |
| 20250630 E46 | 250 | 4000 | 96 | exact | same | 1.5e-07 | 4.9e-08 | 2.4e-09 | 430 | identical |
| 20250630 E47 | 250 | 15000 | 128 | exact | same | 5.4e-08 | 2.1e-07 | 1.3e-09 | 234 | identical |
| 20250630 E48 | 250 | 1500 | 96 | exact | same | 6.5e-07 | 2.0e-07 | 1.7e-08 | 1334 | identical |
| 20250630 E49 | 250 | 50 | 1 | exact | same | 4.5e-09 | 1.8e-09 | 4.8e-10 | — | — (NR=1: no LCModel, as MATLAB) |
| 20250630 E50 | 41 | 30000 | 196 | exact | same | 3.7e-07 | 2.6e-07 | 5.9e-09 | 815 | identical |
| 20250630 E51 | 41 | 8000 | 96 | exact | same | 9.0e-08 | 4.6e-08 | 1.6e-09 | 374 | identical |
| 20250630 E52 | 41 | 50 | 64 | exact | same | 2.6e-07 | 8.3e-08 | 3.3e-09 | 735 | max 0.3 % |
| 20250630 E53 | 41 | 22000 | 128 | exact | same | 2.9e-08 | 4.4e-08 | 5.9e-10 | 137 | identical |
| 20250630 E54 | 41 | 4000 | 64 | exact | same | 8.1e-08 | 3.0e-08 | 8.6e-10 | 271 | identical |
| 20250630 E55 | 41 | 15000 | 128 | exact | same | 4.2e-07 | 2.0e-07 | 9.0e-09 | 715 | identical |
| 20250630 E56 | 41 | 1500 | 64 | exact | same | 1.9e-07 | 2.0e-07 | 1.7e-09 | 330 | identical |
| 20250630 E57 | 41 | 50 | 1 | exact | same | 1.3e-08 | 4.9e-09 | 7.7e-10 | — | — (NR=1: no LCModel, as MATLAB) |
| 20250704 E14 | 500 | 50 | 1 | exact | same | 1.4e-09 | 8.4e-10 | 3.9e-11 | — | — (NR=1: no LCModel, as MATLAB) |
| 20250704 E15 | 500 | 30000 | 256 | exact | same | 1.4e-07 | 1.2e-07 | 5.4e-09 | 328 | identical |
| 20250704 E16 | 500 | 8000 | 128 | exact | same | 5.5e-07 | 5.9e-07 | 8.7e-10 | 127 | identical |
| 20250704 E17 | 500 | 50 | 64 | exact | same | 5.3e-07 | 3.3e-07 | 1.3e-08 | 995 | identical |
| 20250704 E18 | 500 | 22000 | 196 | exact | same | 1.8e-06 | 1.8e-06 | 3.5e-08 | 1656 | identical |
| 20250704 E19 | 500 | 4000 | 128 | exact | same | 1.5e-07 | 2.6e-07 | 2.3e-09 | 337 | identical |
| 20250704 E20 | 500 | 15000 | 128 | exact | same | 6.0e-08 | 3.8e-07 | 1.9e-09 | 217 | identical |
| 20250704 E21 | 500 | 1500 | 96 | exact | same | 3.7e-07 | 2.4e-07 | 9.1e-09 | 752 | identical |
| 20250704 E22 | 150 | 30000 | 196 | exact | same | 1.0e-05 | 7.0e-06 | 9.0e-08 | 2935 | identical |
| 20250704 E23 | 150 | 8000 | 96 | exact | same | 2.4e-07 | 1.8e-07 | 3.2e-09 | 607 | identical |
| 20250704 E24 | 150 | 50 | 64 | exact | same | 6.6e-08 | 4.3e-08 | 1.2e-09 | 227 | identical |
| 20250704 E25 | 150 | 22000 | 128 | exact | same | 1.3e-07 | 1.8e-07 | 3.0e-09 | 409 | identical |
| 20250704 E26 | 150 | 4000 | 96 | exact | same | 2.9e-06 | 2.5e-06 | 3.6e-08 | 2230 | identical |
| 20250704 E27 | 150 | 15000 | 128 | exact | same | 6.1e-08 | 3.3e-07 | 9.9e-10 | 191 | identical |
| 20250704 E28 | 150 | 1500 | 64 | exact | same | 1.3e-07 | 7.7e-08 | 1.4e-09 | 262 | identical |
| 20250704 E29 | 150 | 50 | 1 | exact | same | 4.9e-09 | 9.5e-08 | 3.3e-10 | — | — (NR=1: no LCModel, as MATLAB) |
| 20250704 E30 | 250 | 30000 | 256 | exact | same | 2.6e-07 | 2.0e-07 | 2.3e-09 | 373 | identical |
| 20250704 E31 | 250 | 8000 | 128 | exact | same | 4.2e-08 | 1.7e-07 | 1.2e-09 | 188 | identical |
| 20250704 E32 | 250 | 50 | 64 | exact | same | 2.5e-08 | 5.8e-07 | 3.6e-09 | 151 | identical |
| 20250704 E33 | 250 | 22000 | 196 | exact | same | 3.4e-06 | 2.6e-06 | 3.0e-08 | 2124 | identical |
| 20250704 E34 | 250 | 4000 | 96 | exact | same | 8.7e-08 | 1.1e-07 | 1.5e-09 | 302 | identical |
| 20250704 E35 | 250 | 15000 | 128 | exact | same | 6.9e-07 | 8.3e-07 | 6.2e-10 | 156 | identical |
| 20250704 E36 | 250 | 1500 | 96 | exact | same | 2.4e-07 | 1.7e-07 | 5.6e-09 | 621 | identical |
| 20250704 E37 | 250 | 50 | 1 | exact | same | 1.7e-09 | 3.7e-09 | 2.4e-11 | — | — (NR=1: no LCModel, as MATLAB) |
| 20250704 E38 | 41 | 30000 | 196 | exact | same | 9.4e-06 | 6.1e-06 | 1.0e-07 | 2919 | max 0.0 % |
| 20250704 E39 | 41 | 8000 | 96 | exact | same | 4.1e-08 | 4.3e-08 | 1.2e-09 | 212 | identical |
| 20250704 E40 | 41 | 50 | 64 | exact | same | 1.8e-07 | 1.2e-07 | 2.8e-09 | 512 | identical |
| 20250704 E41 | 41 | 22000 | 128 | exact | same | 5.9e-06 | 4.2e-06 | 1.1e-07 | 2666 | max 1.4 % |
| 20250704 E42 | 41 | 4000 | 64 | exact | same | 1.0e-07 | 9.1e-08 | 8.9e-10 | 223 | identical |
| 20250704 E43 | 41 | 15000 | 128 | exact | same | 1.2e-07 | 2.8e-07 | 1.6e-09 | 286 | identical |
| 20250704 E44 | 41 | 1500 | 64 | exact | same | 9.6e-08 | 7.4e-08 | 2.3e-09 | 461 | identical |
| 20250704 E45 | 41 | 50 | 1 | exact | same | 2.6e-09 | 6.9e-10 | 1.7e-10 | — | — (NR=1: no LCModel, as MATLAB) |
| 20250711 E16 | 500 | 50 | 1 | exact | same | 5.0e-09 | 2.3e-09 | 1.0e-10 | — | — (NR=1: no LCModel, as MATLAB) |
| 20250711 E20 | 500 | 30000 | 256 | exact | same | 2.2e-07 | 5.1e-07 | 3.7e-09 | 506 | identical |
| 20250711 E22 | 500 | 8000 | 128 | exact | same | 2.1e-07 | 1.3e-07 | 9.4e-10 | 127 | identical |
| 20250711 E24 | 500 | 50 | 64 | exact | same | 1.2e-07 | 1.0e-07 | 1.8e-09 | 308 | identical |
| 20250711 E26 | 500 | 22000 | 196 | exact | same | 9.0e-08 | 1.5e-07 | 1.9e-09 | 222 | identical |
| 20250711 E29 | 500 | 4000 | 128 | exact | same | 6.3e-06 | 2.8e-06 | 1.4e-07 | 2713 | identical |
| 20250711 E30 | 500 | 15000 | 128 | exact | same | 4.4e-08 | 5.2e-08 | 4.2e-10 | 71 | identical |
| 20250711 E31 | 500 | 1500 | 96 | exact | same | 3.5e-07 | 3.3e-07 | 6.6e-09 | 695 | identical |
| 20250711 E34 | 150 | 50 | 1 | exact | same | 2.0e-09 | 4.6e-09 | 4.2e-11 | — | — (NR=1: no LCModel, as MATLAB) |
| 20250711 E35 | 150 | 30000 | 196 | exact | same | 5.8e-08 | 6.8e-08 | 5.8e-10 | 165 | identical |
| 20250711 E36 | 150 | 8000 | 96 | exact | same | 1.6e-07 | 6.8e-08 | 2.9e-09 | 473 | identical |
| 20250711 E37 | 150 | 50 | 64 | exact | same | 4.5e-08 | 3.3e-08 | 1.3e-10 | 42 | identical |
| 20250711 E38 | 150 | 22000 | 128 | exact | same | 2.8e-07 | 1.9e-06 | 3.7e-09 | 559 | identical |
| 20250711 E39 | 150 | 4000 | 96 | exact | same | 5.3e-06 | 5.2e-06 | 1.0e-08 | 1427 | identical |
| 20250711 E40 | 150 | 15000 | 128 | exact | same | 6.9e-08 | 1.3e-07 | 4.1e-10 | 101 | identical |
| 20250711 E41 | 150 | 1500 | 64 | exact | same | 3.0e-08 | 3.1e-08 | 6.3e-10 | 184 | identical |
| 20250711 E43 | 250 | 50 | 1 | exact | same | 6.7e-09 | 7.6e-09 | 7.3e-11 | — | — (NR=1: no LCModel, as MATLAB) |
| 20250711 E44 | 250 | 30000 | 256 | exact | same | 2.8e-06 | 1.0e-06 | 3.2e-09 | 539 | identical |
| 20250711 E45 | 250 | 8000 | 128 | exact | same | 4.9e-08 | 4.9e-08 | 1.0e-09 | 149 | identical |
| 20250711 E46 | 250 | 50 | 64 | exact | same | 3.2e-08 | 2.4e-08 | 7.9e-10 | 159 | identical |
| 20250711 E47 | 250 | 22000 | 196 | exact | same | 5.7e-08 | 4.5e-08 | 1.2e-09 | 224 | identical |
| 20250711 E48 | 250 | 4000 | 96 | exact | same | 1.7e-06 | 2.2e-06 | 1.3e-09 | 215 | identical |
| 20250711 E49 | 250 | 15000 | 128 | exact | same | 1.2e-07 | 2.6e-07 | 2.3e-09 | 308 | identical |
| 20250711 E50 | 250 | 1500 | 96 | exact | same | 8.5e-08 | 1.1e-07 | 1.4e-09 | 298 | identical |
| 20250711 E52 | 41 | 50 | 1 | exact | same | 1.2e-09 | 1.3e-09 | 2.5e-11 | — | — (NR=1: no LCModel, as MATLAB) |
| 20250711 E53 | 41 | 30000 | 196 | exact | same | 5.1e-07 | 2.6e-07 | 5.4e-09 | 824 | identical |
| 20250711 E54 | 41 | 8000 | 96 | exact | same | 7.7e-07 | 4.6e-07 | 7.9e-09 | 1247 | identical |
| 20250711 E55 | 41 | 50 | 64 | exact | same | 3.6e-08 | 2.4e-08 | 4.9e-10 | 142 | identical |
| 20250711 E56 | 41 | 22000 | 128 | exact | same | 2.5e-06 | 1.2e-06 | 3.4e-09 | 476 | identical |
| 20250711 E57 | 41 | 4000 | 64 | exact | same | 2.7e-07 | 3.1e-07 | 6.3e-09 | 768 | identical |
| 20250711 E58 | 41 | 15000 | 128 | exact | same | 3.7e-08 | 4.9e-08 | 4.8e-10 | 163 | identical |
| 20250711 E59 | 41 | 1500 | 64 | exact | same | 6.4e-08 | 4.5e-08 | 1.1e-09 | 324 | identical |

## Not covered
- **No test data exist** for PV360 v1 `ser` / `fid.refscan`, `pv2tsdata`, `pdata/1/fid_proc.64`, `acqus`
  group delay or `ppm_ref ≠ 0`. These code paths are ported line by line but untested; see `preproc/QUIRKS.md`.
- **Not ported:** `job0 = 0` (ser data) is ported but only tested indirectly, since Step1_preproc uses `job0 = 1`.
  `job0 = 2` is not ported.
- **QC figures are not compared.** The port draws simpler matplotlib versions.

## Rerun
```
uv run pytest tests/dmrs_preproc                                     # everything, ~4 min
uv run pytest tests/dmrs_preproc/test_units.py                       # without data
uv run python tests/dmrs_preproc/validate_against_matlab.py --out /tmp/val --workers 8   # numbers above
uv run python tests/dmrs_preproc/make_matlab_reference.py [--synthetic] --force          # regenerate references (needs the Runtime)
```
