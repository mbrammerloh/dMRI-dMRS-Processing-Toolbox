"""Run the HC dSPECIAL scans through three stage-b variants and collect quality metrics.

  separate        current pipeline (= compiled MATLAB app): ON and OFF aligned and cleaned separately (1.5 SD),
                  pair dropped if ON or OFF is an outlier, then ON+OFF summed
  combined_2sd    EM3 combshot1stOn=1: ON+OFF summed first, pair sums aligned, outliers on pair sums (2 SD)
  combined_1p5sd  as combined_2sd but with the 1.5-SD threshold (separates alignment from outlier rule)
  no_alignment    control: plain sum of all ON+OFF pairs, no alignment, no outlier removal
  separate_noalign  control: current outlier removal (ON / OFF separately, 1.5 SD), but no alignment

Usage: uv run python data_analysis/dmrs_combine_shots_first/run_variants.py --out <dir> [--workers 8]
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

VARIANTS = {'separate': dict(combine_shots_first=False),
            'combined_2sd': dict(combine_shots_first=True, outlier_nsd_combined=2.0),
            'combined_1p5sd': dict(combine_shots_first=True, outlier_nsd_combined=1.5),
            'no_alignment': dict(combine_shots_first=True, outlier_nsd_combined=1.5, control='none'),
            'separate_noalign': dict(combine_shots_first=False, control='align')}


def _identity_align(inp, *a, fit_info=None, **k):
    out = inp.copy()
    out.fids = np.conj(inp.fids)                      # same output convention as op_alignAverages_fd_jm_conj
    n = inp.sz[1]
    return out, np.zeros((n, 1)), np.zeros((n, 1))


def _no_outliers(inp, nsd, domain):
    return inp, np.zeros((inp.sz[1], 1)), np.zeros((0, 1))
ANALYSED = ['NAA+NAAG', 'Glu', 'Ins', 'GPC+PCho', 'Cr+PCr', 'Tau', 'Gln']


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


def run_scan(scan, out_root):
    from dmri_dmrs_toolbox.dmrs.preproc.bruker import create_study
    from dmri_dmrs_toolbox.dmrs.preproc.lcmodel import quantify
    from dmri_dmrs_toolbox.dmrs.preproc import preprocess as P
    from dmri_dmrs_toolbox.dmrs.preproc.preprocess import _load, preprocess
    rows = []
    for variant, kw in VARIANTS.items():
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
        create_study(scan.raw_link, out, scan.scan_id, 'rat')
        try:
            preprocess(out, scan.scan_id, qc_plots=False, **kw)
        finally:
            P.op_align_averages_fd_jm_conj, P.op_rmbadaverages_jm = align, rmbad
        with tempfile.TemporaryDirectory(prefix='lcm_') as lcm:
            shutil.copy2(LCM_DIR / 'lcmodel', lcm)
            quantify(out, scan.scan_id, basis_for_tm(scan.tm), lcm)
        st = _load(next((out / 'processed').glob('*_processed.mat')))
        fp = st['fidaprocess']
        if kw['combine_shots_first']:
            fs = [np.ravel(fp['fsc'])]
            n_bad = np.size(fp['badAveragesc'])
            n_total = np.size(fp['fsc'])
        else:
            fs = [np.ravel(fp['fsa']), np.ravel(fp['fsb'])]
            bad = set(np.ravel(fp['badAveragesa']).astype(int)) | set(np.ravel(fp['badAveragesb']).astype(int))
            n_bad = len(bad)
            n_total = np.size(fp['fsa'])
        conc, fwhm, sn, shift = read_coord(next((out / 'quantified').glob('*.coord')))
        base = dict(session=scan.session, scan_id=scan.scan_id, tm=scan.tm, bvalue=scan.bvalue, nrep=scan.nrep,
                    variant=variant, n_pairs=n_total, n_rejected=n_bad, fs_std=float(np.mean([np.std(f) for f in fs])),
                    fwhm_ppm=fwhm, snr=sn, data_shift_ppm=shift)
        for m in ANALYSED:
            c, sd, rel = conc.get(m, (np.nan, np.nan, np.nan))
            rows.append(dict(base, metabolite=m, conc=c, sd_pct=sd, ratio_cr=rel))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True)
    ap.add_argument('--workers', type=int, default=8)
    args = ap.parse_args()
    os.environ.setdefault('OMP_NUM_THREADS', '1')
    scans = [s for s in hc_scans() if s.is_metab]
    with ProcessPoolExecutor(args.workers) as ex:
        rows = [r for res in ex.map(run_scan, scans, [args.out] * len(scans)) for r in res]
    df = pd.DataFrame(rows)
    df.to_csv(Path(args.out) / 'metrics.csv', index=False)
    print(df.groupby('variant')[['n_rejected', 'fwhm_ppm', 'snr']].mean())


if __name__ == '__main__':
    main()
