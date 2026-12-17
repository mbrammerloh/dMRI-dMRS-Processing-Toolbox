"""Run the HC dSPECIAL scans through three stage-b variants and collect quality metrics.

  separate        current pipeline (= compiled MATLAB app): ON and OFF aligned and cleaned separately (1.5 SD),
                  pair dropped if ON or OFF is an outlier, then ON+OFF summed
  combined_2sd    EM3 combshot1stOn=1: ON+OFF summed first, pair sums aligned, outliers on pair sums (2 SD)
  combined_1p5sd  as combined_2sd but with the 1.5-SD threshold (separates alignment from outlier rule)
  no_alignment    control: plain sum of all ON+OFF pairs, no alignment, no outlier removal
  separate_noalign  control: current outlier removal (ON / OFF separately, 1.5 SD), but no alignment
  mrs4brain_pub, phase_ml, block_freq, inner_phase, phase_ml_mad: shot-combination strategies (strategies.py)

Usage: uv run python data_analysis/dmrs_combine_shots_first/run_variants.py --out <dir> [--workers 8]
       [--variants separate no_alignment phase_ml ...] [--cohort hc|hc_april|ctd|bdl] [--limit N]
Writes <out>/metrics.csv (one row per scan x variant x metabolite).
"""

import argparse
import os
import re
import shutil
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'tests' / 'dmrs_preproc'))
from hc_data import LCM_DIR, basis_for_tm, hc_scans  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cohorts  # noqa: E402
import strategies  # noqa: E402

VARIANTS = {'separate': dict(combine_shots_first=False),
            'combined_2sd': dict(combine_shots_first=True, outlier_nsd_combined=2.0),
            'combined_1p5sd': dict(combine_shots_first=True, outlier_nsd_combined=1.5),
            'no_alignment': dict(combine_shots_first=True, outlier_nsd_combined=1.5, control='none'),
            'separate_noalign': dict(combine_shots_first=False, control='align')}
VARIANTS.update({name: dict(combine_shots_first=False, control='strategy') for name in strategies.STRATEGIES
                 if name != 'separate'})


def _identity_align(inp, *a, fit_info=None, **k):
    out = inp.copy()
    out.fids = np.conj(inp.fids)                      # same output convention as op_alignAverages_fd_jm_conj
    n = inp.sz[1]
    return out, np.zeros((n, 1)), np.zeros((n, 1))


def _no_outliers(inp, nsd, domain):
    return inp, np.zeros((inp.sz[1], 1)), np.zeros((0, 1))
ANALYSED = ['NAA+NAAG', 'Glu', 'Ins', 'GPC+PCho', 'Cr+PCr', 'Tau', 'Gln']
SHIFT_MAX = 0.08   # ppm: constrained second LCModel pass; correct fits shift 0.015-0.018 ppm, wrong locks 0.12-0.15


def _constrained_control(write_control):
    """LCModel's referencing sometimes locks on a wrong singlet at high b (data shift 0.12-0.15 ppm, FWHM 0.2):
    same control file but SHIFMN/SHIFMX = -/+ SHIFT_MAX for both passes."""
    def wrapped(path, *a, **k):
        write_control(path, *a, **k)
        text = Path(path).read_text()
        text = text.replace(' SHIFMN = -0.2,-0.1\n', f' SHIFMN = {-SHIFT_MAX},{-SHIFT_MAX}\n')
        text = text.replace(' SHIFMX = 0.3,0.3\n', f' SHIFMX = {SHIFT_MAX},{SHIFT_MAX}\n')
        assert f'SHIFMX = {SHIFT_MAX}' in text
        Path(path).write_text(text)
    return wrapped


def peak_heights(sum_mat):
    """Model-free NAA (2.01 ppm) and Cr (3.03 ppm) peak magnitudes of the summed spectrum per shot (5 Hz LB)."""
    from dmri_dmrs_toolbox.dmrs.preproc.preprocess import _load
    st = _load(sum_mat)
    fid = np.ravel(np.asarray(st['data']['real'])) + 1j * np.ravel(np.asarray(st['data']['imag']))
    nt = float(np.ravel(st['params']['nt'])[0])
    t = np.arange(fid.size) / 5000.0
    spec = np.fft.fftshift(np.fft.fft(fid * np.exp(-t * np.pi * 5))) / nt
    ppm = 4.7 - np.fft.fftshift(np.fft.fftfreq(fid.size, 1 / 5000.0)) / 400.264
    return {name: float(np.abs(spec[np.abs(ppm - c) < 0.06]).max()) for name, c in (('naa_peak', 2.01), ('cr_peak', 3.03))}


def read_coord(path):
    text = Path(path).read_text(errors='replace')
    lines = text.splitlines()
    n = int(lines[2].split()[0]) - 1
    conc = {}
    for l in lines[4:4 + n]:
        p = l.split()
        conc[p[3]] = (float(p[0]), float(p[1].rstrip('%')), float(p[2]))
    fwhm, sn = map(float, re.search(r'FWHM\s*=\s*([\d.]+)\s*ppm\s*S/N\s*=\s*([\d.]+)', text).groups())
    shift = float(re.search(r'Data shift\s*=\s*([-\d.]+)\s*ppm', text).group(1))
    return conc, fwhm, sn, shift


def run_scan(scan, out_root, variants=None):
    from dmri_dmrs_toolbox.dmrs.preproc.bruker import create_study
    from dmri_dmrs_toolbox.dmrs.preproc import lcmodel as L
    from dmri_dmrs_toolbox.dmrs.preproc.lcmodel import quantify
    from dmri_dmrs_toolbox.dmrs.preproc import preprocess as P
    from dmri_dmrs_toolbox.dmrs.preproc.preprocess import _load, preprocess
    rows = []
    for variant, kw in VARIANTS.items():
        if variants and variant not in variants:
            continue
        kw = dict(kw)
        control = kw.pop('control', False)
        align, rmbad = P.op_align_averages_fd_jm_conj, P.op_rmbadaverages_jm
        if control == 'none':
            P.op_align_averages_fd_jm_conj, P.op_rmbadaverages_jm = _identity_align, _no_outliers
        elif control == 'align':
            P.op_align_averages_fd_jm_conj = _identity_align
        out = Path(out_root) / variant / scan.session / str(scan.scan_id)
        if out.exists():
            shutil.rmtree(out)
        create_study(scan.raw_link, out, scan.scan_id, getattr(scan, 'coil', 'rat'))
        try:
            if control == 'strategy':
                with strategies.Patch(P, variant):
                    preprocess(out, scan.scan_id, qc_plots=False, **kw)
            else:
                preprocess(out, scan.scan_id, qc_plots=False, **kw)
        finally:
            P.op_align_averages_fd_jm_conj, P.op_rmbadaverages_jm = align, rmbad
        with tempfile.TemporaryDirectory(prefix='lcm_') as lcm:
            shutil.copy2(LCM_DIR / 'lcmodel', lcm)
            wc = L.write_control
            L.write_control = _constrained_control(wc)
            try:
                quantify(out, scan.scan_id, basis_for_tm(scan.tm), lcm)
            finally:
                L.write_control = wc
            (out / 'quantified').rename(out / 'quantified_shift')
            quantify(out, scan.scan_id, basis_for_tm(scan.tm), lcm)
        st = _load(next((out / 'processed').glob('*_processed.mat')))
        fp = st['fidaprocess']
        if kw['combine_shots_first']:
            fs = [np.ravel(fp['fsc'])]
            phs = [np.deg2rad(np.ravel(fp['phsc']))]
            n_bad = np.size(fp['badAveragesc'])
            n_total = np.size(fp['fsc'])
        else:
            fs = [np.ravel(fp['fsa']), np.ravel(fp['fsb'])]
            phs = [np.deg2rad(np.ravel(fp['phsa'])), np.deg2rad(np.ravel(fp['phsb']))]
            bad = set(np.ravel(fp['badAveragesa']).astype(int)) | set(np.ravel(fp['badAveragesb']).astype(int))
            n_bad = len(bad)
            n_total = np.size(fp['fsa'])
        conc, fwhm, sn, shift = read_coord(next((out / 'quantified').glob('*.coord')))
        conc_c, fwhm_c, sn_c, shift_c = read_coord(next((out / 'quantified_shift').glob('*.coord')))
        base = dict(coil=getattr(scan, 'coil', 'rat'), cohort=getattr(scan, 'cohort', 'hc'), subject=getattr(scan, 'subject', scan.session),
                    study=getattr(scan, 'study', ''), session=scan.session, scan_id=scan.scan_id, tm=scan.tm, bvalue=scan.bvalue, nrep=scan.nrep,
                    variant=variant, n_pairs=n_total, n_rejected=n_bad, fs_std=float(np.mean([np.std(f) for f in fs])),
                    ph_circsd_deg=float(np.mean([np.rad2deg(np.sqrt(-2 * np.log(min(np.abs(np.mean(np.exp(1j * p))), 1.0))))
                                                 for p in phs])),
                    fwhm_ppm=fwhm, snr=sn, data_shift_ppm=shift, fwhm_ppm_c=fwhm_c, snr_c=sn_c,
                    data_shift_ppm_c=shift_c,
                    **peak_heights(next((out / 'processed' / 'sum').glob('SUM_*.mat'))))
        for m in ANALYSED:
            c, sd, rel = conc.get(m, (np.nan, np.nan, np.nan))
            cc, sdc, relc = conc_c.get(m, (np.nan, np.nan, np.nan))
            rows.append(dict(base, metabolite=m, conc=c, sd_pct=sd, ratio_cr=rel, conc_c=cc, sd_pct_c=sdc,
                             ratio_cr_c=relc))
    return rows


def _safe_run(scan, out_root, variants):
    """run_scan, but a failing scan is reported (failed_scans.txt) instead of aborting the whole pool."""
    try:
        return run_scan(scan, out_root, variants)
    except Exception as e:                                         # noqa: BLE001
        with open(Path(out_root) / 'failed_scans.txt', 'a') as f:
            f.write(f'{scan.name}\t{type(e).__name__}: {e}\n')
        return []


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True)
    ap.add_argument('--workers', type=int, default=8)
    ap.add_argument('--variants', nargs='+', choices=list(VARIANTS), default=None)
    ap.add_argument('--cohort', choices=cohorts.COHORTS, default='hc')
    ap.add_argument('--limit', type=int, default=None, help='first N scans only (smoke test)')
    args = ap.parse_args()
    os.environ.setdefault('OMP_NUM_THREADS', '1')
    scans = cohorts.scans(args.cohort)[:args.limit]
    with ProcessPoolExecutor(args.workers) as ex:
        rows = [r for res in ex.map(_safe_run, scans, [args.out] * len(scans), [args.variants] * len(scans))
                for r in res]
    df = pd.DataFrame(rows)
    df.to_csv(Path(args.out) / 'metrics.csv', index=False)
    print(df.groupby('variant')[['n_rejected', 'fwhm_ppm', 'snr']].mean())


if __name__ == '__main__':
    main()
