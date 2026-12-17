# 🟡 dMRS Processing overview

This pipeline is designed to process **multi–diffusion-time** and **multi–b-value** dMRS data acquired using the **SPECIAL** sequence.

## 🗒️ Description of analysis steps:

### **Step1_preproc**
Processes raw dMRS data using MATLAB scripts developed by Jessie Mosso, Toi Phan, and Éloïse Mougel, based on the [**MRS4Brain Toolbox**](https://github.com/AlvBrayan/MRS4Brain-toolbox/?tab=readme-ov-file) from the **EPFL group of Cristina Cudalbu**. These scripts were curated by Malte Brammerloh and integrated into this pipeline by Rita Oliveira, to:
  - Convert Bruker raw data to MATLAB (`.mat`) format  
  - Pre-process dMRS data  
  - Quantify metabolites using **LCModel**

By default (`cfg['dmrs_preproc_backend'] = 'python'`) these steps run in a **pure-Python port**
(`src/dmri_dmrs_toolbox/dmrs/preproc/`), which needs neither MATLAB nor the MATLAB Runtime, only the `lcmodel` binary.
The port reproduces the compiled MATLAB app of toolbox commit 6838f04, including its quirks
(`preproc/QUIRKS.md`). It was validated against that app on the 96 dSPECIAL scans of the HC rats of
30 Jun, 4 Jul and 11 Jul 2025 (`tests/dmrs_preproc/VALIDATION.md`):
- Bruker import: bit-identical.
- Rejected averages: identical.
- Aligned and summed spectra: agree to ≤ 1.4e-7 relative.
- LCModel tables: 80 of 84 identical; the other 4 differ within LCModel's own sensitivity to 1e-7 input noise
  (≤ 1.4 %).

`cfg['dmrs_combine_shots_first'] = True` sums ON and OFF before alignment and outlier removal (variant of
E. Mougel's EM3 script). It is off by default because it degraded the HC spectra; see
`data_analysis/dmrs_combine_shots_first/README.md`.

`cfg['dmrs_alignment'] = 'phase_ml'` (default `'fida'`) replaces FID-A's per-shot frequency + phase fit by a
phase-only, closed-form maximum-likelihood alignment. On the HC data it narrows the lines at high b
(0.030 → 0.0195 ppm at b = 30) and gives ~4 % lower high-b concentrations than the default; see
`data_analysis/dmrs_combine_shots_first/COMBINATION_STRATEGIES.md`. Write its results to a separate
`prep_foldername` to compare with the default.

`cfg['dmrs_lcmodel_shift_max'] = 0.08` (default `None` = the compiled app's −0.2…+0.3 ppm) constrains LCModel's
frequency referencing; with the default range LCModel locks on a wrong singlet in a few high-b spectra.

Note: the Bruker study folder name must contain the `yyyyMMdd_HHmmss` acquisition time stamp (as the MATLAB
code requires).

`cfg['dmrs_preproc_backend'] = 'matlab'` still runs the *compiled MATLAB executables*. For these you **do not need a
MATLAB license**, but you must install the **MATLAB Runtime (R2025a)** (⚠️ you need this specific runtime version):
https://ch.mathworks.com/products/compiler/matlab-runtime.html

Tests: `uv run pytest tests/dmrs_preproc/test_units.py` runs without data. The full suite (`uv run pytest
tests/dmrs_preproc`, ~4 min) needs the HC data and the cached MATLAB references on `/media/localadmin/DATA`.


### **Step2_fitting**
Fits the quantified dMRS data using diffusion models (developed by Malte Brammerloh), including:

  - `DTI`
  - `Stick`
  - `DKI`
  - `Cylinder`
  - `Cylinder–Sphere`
  - `Stick–Sphere`

