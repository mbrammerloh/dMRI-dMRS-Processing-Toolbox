"""Generate reference outputs of the compiled MATLAB app (processing_dmrs_matlab) for all HC dSPECIAL scans.

One output directory per scan (<HC>/<session>/derivatives/matlab_reference_6838f04/scans/<scan>/), so the
`_<scan>_` filename filter in the MATLAB code only ever sees one scan. Each worker uses its own copy of the
LCModel binary, because the app runs `lcmodel` with cwd = LCMpath and LCModel writes scratch files there.

Usage:  uv run python tests/dmrs_preproc/make_matlab_reference.py [--workers 8] [--force] [--scans 20250630:50 ...]
"""

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from hc_data import MCR_ROOT, LCM_DIR, REPO_ROOT, basis_for_tm, hc_scans  # noqa: E402

APP = REPO_ROOT / 'src' / 'dmri_dmrs_toolbox' / 'dmrs' / 'dSPECIAL_matlab_codes_Toi' / 'run_processing_dmrs_matlab.sh'


def run_one(scan, force=False, raw_link=None, coil_type='rat'):
    out = scan.ref_dir
    done = out / 'matlab_log.txt'
    if done.exists() and not force:
        return scan.name, 'cached', 0.0
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    with tempfile.TemporaryDirectory(prefix='lcm_') as lcm:
        shutil.copy2(LCM_DIR / 'lcmodel', lcm)
        cmd = [str(APP), str(MCR_ROOT), str(raw_link or scan.raw_link), str(out), f'[{scan.scan_id}]', coil_type,
               str(basis_for_tm(scan.tm)), lcm, '1']
        env = dict(os.environ, OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
        t0 = time.time()
        res = subprocess.run(cmd, capture_output=True, text=True, env=env, cwd=out)
        dt = time.time() - t0
    done.write_text(' '.join(cmd) + f'\n# returncode {res.returncode}, {dt:.1f} s\n' + res.stdout + res.stderr)
    return scan.name, f'rc={res.returncode}', dt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--workers', type=int, default=8)
    ap.add_argument('--force', action='store_true')
    ap.add_argument('--scans', nargs='*', help='session:scan_id')
    ap.add_argument('--synthetic', action='store_true', help='adversarial cases of synthetic.py instead of HC scans')
    args = ap.parse_args()
    if args.synthetic:
        from synthetic import CASES, SYN_STUDY, build_all
        build_all(force=args.force)
        with ProcessPoolExecutor(args.workers) as ex:
            futs = [ex.submit(run_one, c, args.force, SYN_STUDY, c.coil_type) for c in CASES]
            for f in as_completed(futs):
                name, status, dt = f.result()
                print(f'{name}: {status} ({dt:.0f} s)', flush=True)
        return
    scans = hc_scans()
    if args.scans:
        keep = {tuple(s.split(':')) for s in args.scans}
        scans = [s for s in scans if (s.session, str(s.scan_id)) in keep]
    print(f'{len(scans)} scans, {args.workers} workers')
    with ProcessPoolExecutor(args.workers) as ex:
        futs = [ex.submit(run_one, s, args.force) for s in scans]
        for f in as_completed(futs):
            name, status, dt = f.result()
            print(f'{name}: {status} ({dt:.0f} s)', flush=True)


if __name__ == '__main__':
    main()
