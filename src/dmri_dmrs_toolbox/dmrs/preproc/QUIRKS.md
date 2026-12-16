# Behaviour of the compiled MATLAB app that the Python port reproduces on purpose

The port is bug-compatible with `processing_dmrs_matlab` (toolbox commit 6838f04, MATLAB Runtime R2025a, Linux).
Fixing any of these changes the output. Each fix should be its own commit, made after the equivalence tests pass.

## Stage a: `a_Create_study_Bruker_RatCryo_9p4T_EM_MB.m` → `bruker.py`
- **Date from the folder name.** The date comes from a `yyyyMMdd_HHmmss` token in the *path* of the Bruker study
  folder. Without it, MATLAB fails at line 269. The port raises `ValueError`. Renamed study folders such as
  `20250630_rat1` therefore cannot be processed directly. The tests use symlinks carrying the original study name,
  which is recorded in `acqp`.
- **Character-scanner header parser.** Arrays are read up to the next `#`, so a `$$` comment line directly after
  one of the parsed arrays becomes part of it (NaN entries). This does not happen in the HC method files.
  Commas are dropped by `str2double` (`76.125,` → 76.125, which is how the group delay is read).
- **Typo `stuy=rmfield(study,'te')`:** `te` stays in `study`.
- **Backslash paths on Linux.** `isfile(folder+"\ser")` and `isfile(...+"\fid.refscan")` are never true, so
  PV360 v1 `ser`/`fid.refscan` data are never used. The `pv2tsdata/1/fid` branch opens `pv2tsdata/1fid` (missing
  slash) and gives up. Neither branch, nor `pdata/1/fid_proc.64`, occurs in the HC data; they are ported but
  untested.
- **The refscan section only feeds a figure.** Its `study.refdata` and process fields are set after the last save,
  so the port skips it. One consequence: a method file without `PVM_RefScanNA` makes MATLAB crash there, while the
  port does not.
- **Scalar `cos`/`sin` are fdlibm, not glibc.** For the 20250704 coil phases they differ by 1 ulp
  (`cos(331.800077619045°)`). The port uses an fdlibm port (`fdlibm.py`) for the coil-phase rotation.

## Stage b: `b_Preprocessing_FidA_9p4T_EM_MB.m` (+ FID-A) → `preprocess.py`, `fida.py`, `nlinfit.py`
- **`nlinfit` MaxIter is 200**, not the 100 documented for older releases. This was established empirically:
  MATLAB's results match only with 200. 709 of the 10 512 alignment fits on the HC data hit the cap, i.e. they stop
  unconverged. These are single noisy averages where SSE ≈ signal energy.
- **The sum uses the aligned FIDs with the line broadening removed** (`out1a/out1b`), not the outlier-removed
  structures (`out2a/out2b`). Outliers are dropped by pair index: pair k is dropped if the on *or* the off
  acquisition k is an outlier.
- **The `_jm` FID-A variants conjugate their output.** The pipeline conjugates once more at the end.
- **The alignment window is 5.2–9.0 ppm** (4.7 + [0.5, 4.3]) on a ppm axis built with `Bo = resfreq/42.576`,
  while `op_freqrange` uses 42.577.
- **Single-repetition scans** (the b = 50, NR = 1 water references): the processed and summed `.mat` files are
  written, then MATLAB crashes in the QC plot (`MATLAB:samelen`), so no LCModel run. The port writes the same files
  and raises `MatlabPlotError`.
- **`job0 = 2`** (process ser and job0 data together) is unfinished in MATLAB: its `rmfield` calls discard their
  result, and the branch is never used by Step1_preproc. It is not ported and raises `NotImplementedError`.

## Stage c: `c_Quantif_LCModel_noabsquant_MB.m` → `lcmodel.py`
- `.CONTROL` hard-codes `DELTAT = 1/5000`, `HZPPPM = 400.264` (9.4 T) and `NUNFIL = 2048`, while the data have
  4096 points. `DELTAT` is written with `%.2i`, which MATLAB turns into `2.00e-04`.
- `NRATIO`, `NSIMUL` and `NOMIT` lines have no leading space.
- The `TITLE` carries the current date and time, so CONTROL files differ between runs on that line only.
- LCModel runs with its working directory set to `LCMpath` and writes scratch files there. Parallel runs need
  separate copies of the binary.
