import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
from hc_data import HC_ROOT, MCR_ROOT, REF_TAG, hc_scans  # noqa: E402

N_WORKERS = int(os.environ.get('DMRS_TEST_WORKERS', '8'))


def hc_available():
    return (HC_ROOT / '20250630' / 'derivatives' / REF_TAG / 'scans').exists()


def runtime_available():
    return (MCR_ROOT / 'runtime' / 'glnxa64').exists()


requires_hc = pytest.mark.skipif(not hc_available(), reason='HC data / MATLAB references not available')
requires_runtime = pytest.mark.skipif(not runtime_available(), reason='MATLAB Runtime R2025a not installed')


def _run_validation(cases, out_dir):
    import validate_against_matlab as V
    os.environ.setdefault('OMP_NUM_THREADS', '1')
    with ProcessPoolExecutor(N_WORKERS) as ex:
        results = list(ex.map(V.validate_scan, cases, [str(out_dir)] * len(cases)))
    with open(Path(out_dir) / 'results.jsonl', 'w') as f:
        for r in results:
            f.write(json.dumps(r) + '\n')
    return {r['scan']: r for r in results}


@pytest.fixture(scope='session')
def hc_results(tmp_path_factory):
    """Python port run on all 96 HC scans and compared with the cached MATLAB references (parallel)."""
    if not hc_available():
        pytest.skip('HC data / MATLAB references not available')
    return _run_validation(hc_scans(), tmp_path_factory.mktemp('hc_validation'))


@pytest.fixture(scope='session')
def syn_results(tmp_path_factory):
    """Python port run on the adversarial synthetic cases (references made with the compiled app)."""
    from synthetic import CASES
    if not all((c.ref_dir / 'matlab_log.txt').exists() for c in CASES):
        pytest.skip('synthetic MATLAB references missing (make_matlab_reference.py --synthetic)')
    return _run_validation(CASES, tmp_path_factory.mktemp('syn_validation'))
