"""T1 / T3: the Python port against the compiled MATLAB app (cached references, toolbox commit 6838f04).

T1: all 96 HC dSPECIAL scans of 30 Jun, 4 Jul, 11 Jul 2025.  T3: adversarial synthetic scans (synthetic.py).

What is required to be identical: every stage-a array and header value (bit for bit), the rejected averages,
all other fields of the processed/summed .mat files, the LCModel CONTROL file, the .RAW writer given the same
summed FID. What can only be close: alignment parameters and everything downstream of them, because the alignment
fits (nlinfit, up to 200 Levenberg-Marquardt iterations on noisy single averages) amplify last-bit differences
between numpy/pocketfft and MATLAB's FFTW/MKL arithmetic. The tolerances below are ~10x the largest deviation
observed on the HC data (see VALIDATION.md); the LCModel tolerance is the sensitivity of LCModel itself to 1e-7
input noise on the worst scan.
"""

import filecmp
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pytest

from conftest import hc_available, requires_hc
from hc_data import LCM_DIR, basis_for_tm, hc_scans
from validate_against_matlab import coord_core

pytestmark = [pytest.mark.hc_data, requires_hc]

# raw_rel: .RAW holds 6 significant digits, so one last-digit flip of the largest value is 1e-5 of the maximum
HC_TOL = dict(fs_hz=1e-4, phs_deg=1e-4, metric_rel=1e-6, processed_rel=1e-4, sum_rel=1e-6, raw_rel=2e-5)
SYN_TOL = dict(fs_hz=1e-2, phs_deg=1e-2, metric_rel=1e-4, processed_rel=1e-3, sum_rel=1e-4, raw_rel=1e-4)
LCM_CONC_REL = 0.02                 # analysed metabolites, %SD < 999
ANALYSED = ['NAA+NAAG', 'Glu', 'Ins', 'GPC+PCho', 'Cr+PCr', 'Tau', 'Gln']
SCANS = [s.name for s in hc_scans()] if hc_available() else []
METAB = [s.name for s in hc_scans() if s.is_metab] if hc_available() else []


def _syn_names():
    from synthetic import CASES
    return [c.name for c in CASES]


def _ok(res):
    assert res['ok'], res.get('error')
    return res


# ---------------------------------------------------------------- stage a
@pytest.mark.parametrize('scan', SCANS)
def test_stage_a_bit_identical(hc_results, scan):
    r = _ok(hc_results[scan])
    assert r['a']['all_exact'], r['a']['not_exact']


# ---------------------------------------------------------------- stage b
def _check_b(r, tol):
    b = r['b']
    for k in ('a', 'b'):
        assert b[k]['bad_equal'], (k, b[k]['bad_ref'], b[k]['bad_new'])
        assert b[k]['fs_max'] <= tol['fs_hz'], (k, b[k]['fs_max'])
        assert b[k]['phs_max'] <= tol['phs_deg'], (k, b[k]['phs_max'])
        assert b[k]['metric_rel'] <= tol['metric_rel'], (k, b[k]['metric_rel'])
    assert b['processed']['bad'] == [] and b['sum']['bad'] == []        # no missing/extra/reshaped fields
    assert b['processed_data']['max_rel'] <= tol['processed_rel']
    assert b['sum_data']['max_rel'] <= tol['sum_rel']
    assert b['sum_other_not_exact'] == []                               # nt, multiplicity, process.*, ... exact


@pytest.mark.parametrize('scan', SCANS)
def test_stage_b_matches(hc_results, scan):
    _check_b(_ok(hc_results[scan]), HC_TOL)


@pytest.mark.parametrize('scan', SCANS)
def test_single_repetition_scans_stop_like_matlab(hc_results, scan):
    r = _ok(hc_results[scan])
    if r['nrep'] == 1:
        assert r['b_error'] == 'MatlabPlotError'      # MATLAB: crash in the QC plot, no LCModel
    else:
        assert r['b_error'] is None


# ---------------------------------------------------------------- stage c
def _check_c(r, tol):
    c = r['c']
    assert c['control_identical'], c['control_diff']
    assert c['raw_header_identical']
    assert c['raw_max_rel'] <= tol['raw_rel'], c['raw_max_rel']
    assert c['conc_max_rel'] >= 0


@pytest.mark.parametrize('scan', METAB)
def test_stage_c_files(hc_results, scan):
    _check_c(_ok(hc_results[scan]), HC_TOL)


@pytest.mark.parametrize('scan', METAB)
def test_lcmodel_concentrations(hc_results, scan):
    """Analysed metabolites agree within LCModel's own sensitivity to 1e-7 input noise."""
    c = _ok(hc_results[scan])['c']
    for m, ref, new in c['conc_diff']:
        if m in ANALYSED and ref[1] < 999 and ref[0] != 0:
            assert abs(new[0] - ref[0]) / abs(ref[0]) <= LCM_CONC_REL, (m, ref, new)


def test_lcmodel_tables_mostly_identical(hc_results):
    tables = [r['c']['conc_table_identical'] for r in hc_results.values() if r['ok'] and 'c' in r]
    assert len(tables) == 84
    assert sum(tables) >= 0.9 * len(tables), f'{sum(tables)}/{len(tables)} identical'


@pytest.mark.parametrize('scan', METAB)
def test_raw_writer_bit_identical_on_matlab_sum(tmp_path, scan):
    """Stage c alone: given MATLAB's summed FID, the .RAW file is byte-identical."""
    from dmri_dmrs_toolbox.dmrs.preproc.lcmodel import quantify
    s = next(x for x in hc_scans() if x.name == scan)
    sf = next((s.ref_dir / 'processed' / 'sum').glob('SUM_*.mat'))
    (tmp_path / 'processed' / 'sum').mkdir(parents=True)
    shutil.copy2(sf, tmp_path / 'processed' / 'sum' / sf.name)
    quantify(tmp_path, s.scan_id, basis_for_tm(s.tm), None, run_lcmodel=False)
    raw = sf.name[:-4] + '.RAW'
    assert filecmp.cmp(tmp_path / 'raw' / raw, s.ref_dir / 'raw' / raw, shallow=False)


def test_lcmodel_is_deterministic(tmp_path):
    """Re-running LCModel on MATLAB's own .RAW reproduces MATLAB's .coord (so differences come from the input)."""
    from dmri_dmrs_toolbox.dmrs.preproc.lcmodel import write_control
    s = next(x for x in hc_scans(['20250704']) if x.scan_id == 41)
    raw = next((s.ref_dir / 'raw').glob('SUM_*.RAW'))
    lcm = tmp_path / 'lcm'
    lcm.mkdir()
    shutil.copy2(LCM_DIR / 'lcmodel', lcm)
    write_control(tmp_path / 'x.CONTROL', raw.stem, str(basis_for_tm(s.tm)), str(tmp_path), str(raw.parent))
    subprocess.run(f'./lcmodel < "{tmp_path}/x.CONTROL"', shell=True, cwd=lcm, capture_output=True)
    ref = coord_core(next((s.ref_dir / 'quantified').glob('*.coord')))
    assert coord_core(tmp_path / (raw.stem + '.coord')) == ref


def test_determinism(tmp_path):
    """Two Python runs give byte-identical outputs (.mat compared after the 128-byte header, which holds the
    creation time)."""
    from dmri_dmrs_toolbox.dmrs.preproc.pipeline import processing_dmrs
    s = next(x for x in hc_scans(['20250630']) if x.scan_id == 52)
    outs = []
    for k in range(2):
        out = tmp_path / f'run{k}'
        with tempfile.TemporaryDirectory() as lcm:
            shutil.copy2(LCM_DIR / 'lcmodel', lcm)
            processing_dmrs(s.raw_link, out, [s.scan_id], 'rat', basis_for_tm(s.tm), lcm, qc_plots=False)
        outs.append(out)
    for sub in ('raw', 'processed', 'processed/sum'):
        for f in sorted((outs[0] / sub).glob('*.mat')):
            assert f.read_bytes()[128:] == (outs[1] / sub / f.name).read_bytes()[128:], f.name
        for f in sorted((outs[0] / sub).glob('*.RAW')):
            assert filecmp.cmp(f, outs[1] / sub / f.name, shallow=False), f.name


# ---------------------------------------------------------------- T3: adversarial synthetic scans
@pytest.mark.parametrize('case', _syn_names() if hc_available() else [])
def test_synthetic_case(syn_results, case):
    r = _ok(syn_results[case])
    assert r['a']['all_exact'], r['a']['not_exact']
    _check_b(r, SYN_TOL)
    _check_c(r, SYN_TOL)
    for m, ref, new in r['c']['conc_diff']:
        if m in ANALYSED and ref[1] < 999 and ref[0] != 0:
            assert abs(new[0] - ref[0]) / abs(ref[0]) <= LCM_CONC_REL, (m, ref, new)
