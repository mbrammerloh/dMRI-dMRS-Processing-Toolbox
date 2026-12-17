"""Run the Python port on every HC dSPECIAL scan and compare each stage with the compiled-MATLAB references.

Writes one JSON line per scan (all deviations) and prints a summary. Used by the pytest suite and to produce
VALIDATION.md.

Usage:  uv run python tests/dmrs_preproc/validate_against_matlab.py --out <dir> [--workers 8] [--maxiter N]
"""

import argparse
import json
import os
import re
import shutil
import sys
import tempfile
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from compare import compare_studies, load_study  # noqa: E402
from hc_data import LCM_DIR, basis_for_tm, hc_scans  # noqa: E402


def coord_core(path):
    """LCModel .coord without the run-specific parts: the title/date line and the echoed input (paths)."""
    lines = Path(path).read_text(errors='replace').splitlines()
    end = next((i for i, l in enumerate(lines) if 'table of input changes' in l), len(lines))
    return [lines[0]] + lines[2:end]


def conc_table(core):
    """{metabolite: (conc, %SD, /Cr+PCr)} from coord_core() lines."""
    out = {}
    n = int(core[1].split()[0]) - 1
    for l in core[3:3 + n]:
        p = l.split()
        out[p[3]] = (float(p[0]), float(p[1].rstrip('%')), float(p[2]))
    return out


def coord_numeric_max_rel(kr, kn):
    """Largest difference between the numbers of two coord files (same layout), relative to the largest
    absolute number in the same block (spectra, fit, baseline, ...)."""
    if len(kr) != len(kn):
        return float('inf')
    worst, scale, block = 0.0, {}, 0
    pairs = []
    for a, b in zip(kr, kn):
        try:
            va = [float(x) for x in a.split()]
            vb = [float(x) for x in b.split()]
        except ValueError:
            block += 1
            continue
        if len(va) != len(vb):
            return float('inf')
        pairs.append((block, va, vb))
        scale[block] = max(scale.get(block, 0.0), max((abs(x) for x in va), default=0.0))
    for block, va, vb in pairs:
        s = scale[block] or 1.0
        worst = max(worst, max((abs(x - y) / s for x, y in zip(va, vb)), default=0.0))
    return worst


def control_core(path, root):
    """CONTROL lines with the output root replaced, the TITLE date removed and FILBAS reduced to the basis file name
    (its directory depends on the checkout the references were made from)."""
    out = []
    for l in Path(path).read_text().splitlines():
        l = l.replace(str(root), '<OUT>')
        if l.startswith(' TITLE = '):
            l = re.sub(r' \d{2}-[A-Z][a-z]{2}-\d{4} \d{2}:\d{2}:\d{2}\'$', " <DATE>'", l)
        if l.startswith(' FILBAS = '):
            l = " FILBAS = '<BASIS_DIR>/" + l.rstrip("'").rsplit('/', 1)[-1] + "'"
        out.append(l)
    return out


def _max(rows, prefix=''):
    sel = [r for r in rows if r['field'].startswith(prefix) and 'max_abs' in r]
    if not sel:
        return dict(n=0)
    return dict(n=len(sel), n_exact=sum(r['status'] == 'exact' for r in sel),
                max_abs=max(r['max_abs'] for r in sel), max_rel=max(r['max_rel'] for r in sel),
                bad=[r['field'] for r in rows if r['field'].startswith(prefix) and r['status'] not in ('exact', 'differs')])


def validate_scan(scan, out_root, maxiter=None, run_lcm=True):
    from dmri_dmrs_toolbox.dmrs.preproc import fida
    from dmri_dmrs_toolbox.dmrs.preproc.bruker import create_study
    from dmri_dmrs_toolbox.dmrs.preproc.lcmodel import quantify
    from dmri_dmrs_toolbox.dmrs.preproc.preprocess import MatlabPlotError, preprocess
    if maxiter is not None:
        fida.NLINFIT_OPTIONS['MaxIter'] = maxiter
    out = Path(out_root) / scan.session / str(scan.scan_id)
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    ref = scan.ref_dir
    res = dict(scan=scan.name, session=scan.session, scan_id=scan.scan_id, tm=scan.tm,
               bvalue=getattr(scan, 'bvalue', None), nrep=getattr(scan, 'nrep', None))
    try:
        t0 = time.time()
        create_study(scan.raw_link, out, scan.scan_id, getattr(scan, 'coil_type', 'rat'))
        res['t_a'] = time.time() - t0
        # stage a: every raw .mat
        rows = []
        for f in sorted(p.name for p in (ref / 'raw').glob('*.mat')):
            rows += compare_studies(load_study(ref / 'raw' / f), load_study(out / 'raw' / f), f)
        res['a'] = _max(rows)
        res['a']['all_exact'] = all(r['status'] == 'exact' for r in rows)
        res['a']['not_exact'] = [r['field'] for r in rows if r['status'] != 'exact']

        info = {}
        t0 = time.time()
        try:
            preprocess(out, scan.scan_id, fit_info=info, qc_plots=False)
            res['b_error'] = None
        except MatlabPlotError as e:
            res['b_error'] = 'MatlabPlotError'
        res['t_b'] = time.time() - t0
        its = [d['iterations'] for d in info.get('a', []) + info.get('b', [])]
        causes = [d['cause'] for d in info.get('a', []) + info.get('b', [])]
        res['iters'] = dict(max=max(its), n_fits=len(its), n_maxiter=causes.count('maxiter'),
                            hist=np.bincount(its).tolist())
        pf = next((ref / 'processed').glob('*_processed.mat')).name
        r = load_study(ref / 'processed' / pf)
        n = load_study(out / 'processed' / pf)
        fp_r, fp_n = r['fidaprocess'], n['fidaprocess']
        res['b'] = {}
        for k in ('a', 'b'):
            bad_r = np.ravel(fp_r['badAverages' + k]).astype(int).tolist()
            bad_n = np.ravel(fp_n['badAverages' + k]).astype(int).tolist()
            fs_d = np.abs(np.ravel(fp_r['fs' + k]) - np.ravel(fp_n['fs' + k]))
            ph_d = np.abs(np.ravel(fp_r['phs' + k]) - np.ravel(fp_n['phs' + k]))
            m_r, m_n = np.ravel(fp_r['metric' + k]), np.ravel(fp_n['metric' + k])
            res['b'][k] = dict(bad_ref=bad_r, bad_new=bad_n, bad_equal=bad_r == bad_n,
                               fs_max=float(fs_d.max()), phs_max=float(ph_d.max()),
                               n_fs_gt_1e9=int(np.sum(fs_d > 1e-9)),
                               metric_rel=float(np.max(np.abs(m_r - m_n)) / np.max(np.abs(m_r))))
        rows = compare_studies(r, n, 'processed', skip=('processed.fidaprocess',))
        res['b']['processed'] = _max(rows)
        res['b']['processed_data'] = _max(rows, 'processed.data.')
        rs = load_study(ref / 'processed' / 'sum' / ('SUM_' + pf))
        ns = load_study(out / 'processed' / 'sum' / ('SUM_' + pf))
        rows = compare_studies(rs, ns, 'sum', skip=('sum.fidaprocess',))
        res['b']['sum'] = _max(rows)
        res['b']['sum_data'] = _max(rows, 'sum.data.')
        res['b']['sum_other_not_exact'] = [x['field'] for x in rows
                                          if x['status'] != 'exact' and not x['field'].startswith(('sum.data.', 'sum.fidaprocess'))]

        if res['b_error'] is None:
            with tempfile.TemporaryDirectory(prefix='lcm_') as lcm:
                shutil.copy2(LCM_DIR / 'lcmodel', lcm)
                quantify(out, scan.scan_id, basis_for_tm(scan.tm), lcm, run_lcmodel=run_lcm)
            raw_name = 'SUM_' + pf[:-4] + '.RAW'
            lr = (ref / 'raw' / raw_name).read_text().splitlines()
            ln = (out / 'raw' / raw_name).read_text().splitlines()
            diff_lines = [i for i, (x, y) in enumerate(zip(lr, ln)) if x != y]
            res['c'] = dict(raw_identical=lr == ln, raw_n_lines=len(lr), raw_n_diff=len(diff_lines) + abs(len(lr) - len(ln)),
                            raw_diff_examples=[(i, lr[i], ln[i]) for i in diff_lines[:5]],
                            raw_header_identical=lr[:7] == ln[:7])
            if len(lr) == len(ln):
                vr = np.array([[float(v) for v in l.split()] for l in lr[7:]])
                vn = np.array([[float(v) for v in l.split()] for l in ln[7:]])
                res['c']['raw_max_rel'] = float(np.max(np.abs(vr - vn)) / np.max(np.abs(vr)))
            cr = control_core(ref / 'quantified' / (raw_name[:-4] + '.CONTROL'), ref)
            cn = control_core(out / 'quantified' / (raw_name[:-4] + '.CONTROL'), out)
            res['c']['control_identical'] = cr == cn
            res['c']['control_diff'] = [(a, b) for a, b in zip(cr, cn) if a != b][:5]
            if run_lcm:
                kr = coord_core(ref / 'quantified' / (raw_name[:-4] + '.coord'))
                kn = coord_core(out / 'quantified' / (raw_name[:-4] + '.coord'))
                res['c']['coord_identical'] = kr == kn
                res['c']['coord_n_diff'] = sum(a != b for a, b in zip(kr, kn)) + abs(len(kr) - len(kn))
                tr, tn = conc_table(kr), conc_table(kn)
                res['c']['conc_table_identical'] = tr == tn
                res['c']['conc_diff'] = [(m, tr[m], tn.get(m)) for m in tr if tr[m] != tn.get(m)]
                rel = [abs(tn[m][0] - tr[m][0]) / abs(tr[m][0]) for m in tr if m in tn and tr[m][0] != 0]
                res['c']['conc_max_rel'] = max(rel) if rel else 0.0
                res['c']['sd_max_abs'] = max(abs(tn[m][1] - tr[m][1]) for m in tr if m in tn)
                res['c']['spectra_max_rel'] = coord_numeric_max_rel(kr, kn)
        res['ok'] = True
    except Exception:
        res['ok'] = False
        res['error'] = traceback.format_exc()
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True)
    ap.add_argument('--workers', type=int, default=8)
    ap.add_argument('--maxiter', type=int, default=None)
    ap.add_argument('--no-lcmodel', action='store_true')
    ap.add_argument('--scans', nargs='*', help='session:scan_id')
    ap.add_argument('--results', default=None, help='JSON-lines output (default <out>/results.jsonl)')
    ap.add_argument('--synthetic', action='store_true', help='adversarial cases of synthetic.py')
    args = ap.parse_args()
    os.environ.setdefault('OMP_NUM_THREADS', '1')
    if args.synthetic:
        from synthetic import CASES
        scans = CASES
    else:
        scans = hc_scans()
    if args.scans:
        keep = {tuple(s.split(':')) for s in args.scans}
        scans = [s for s in scans if (s.session, str(s.scan_id)) in keep]
    Path(args.out).mkdir(parents=True, exist_ok=True)
    res_path = Path(args.results or Path(args.out) / 'results.jsonl')
    with ProcessPoolExecutor(args.workers) as ex, open(res_path, 'w') as fo:
        futs = [ex.submit(validate_scan, s, args.out, args.maxiter, not args.no_lcmodel) for s in scans]
        for f in as_completed(futs):
            r = f.result()
            fo.write(json.dumps(r) + '\n')
            fo.flush()
            if not r['ok']:
                print(r['scan'], 'ERROR', r['error'].splitlines()[-1], flush=True)
                continue
            b = r['b']
            print(f"{r['scan']}: a_exact={r['a']['all_exact']} bad_eq={b['a']['bad_equal'] and b['b']['bad_equal']} "
                  f"fs_max={max(b['a']['fs_max'], b['b']['fs_max']):.2g} sum_rel={b['sum_data'].get('max_rel', -1):.2g} "
                  f"raw_identical={r.get('c', {}).get('raw_identical')} coord={r.get('c', {}).get('coord_identical')} "
                  f"maxit={r['iters']['max']}", flush=True)


if __name__ == '__main__':
    main()
