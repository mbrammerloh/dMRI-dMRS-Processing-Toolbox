"""T2: end to end through Step1_preproc (ScanList -> Bruker -> ... -> nifti_quantified/dmrs_<metab>.nii.gz).

The HC ScanLists have no toolbox-format SPECIAL rows, so a ScanList is generated for one rat (20250630, TM 41,
7 b-values + water reference). The Python backend is compared with nifti files built from the cached MATLAB
.coord files; with the MATLAB Runtime installed, also with a fresh run of the 'matlab' backend.
"""

import glob
import os
import shutil
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd
import pytest

from conftest import requires_hc, requires_runtime
from hc_data import BASIS_DIR, LCM_DIR, MCR_ROOT, hc_scans

pytestmark = [pytest.mark.hc_data, requires_hc]
SESSION, TM = '20250630', 41
ANALYSED = ['NAA+NAAG', 'Glu', 'Ins', 'GPC+PCho', 'Cr+PCr', 'Tau', 'Gln']


def _data_path(tmp_path):
    scans = [s for s in hc_scans([SESSION]) if s.tm == TM]
    study = scans[0].raw_link
    (tmp_path / 'raw_data').mkdir(parents=True)
    os.symlink(os.path.realpath(study), tmp_path / 'raw_data' / study.name)
    rows = [dict(study_name='sub-01', acqType='SPECIAL', analyse='y', raw_data_folder=study.name, sessNo=1,
                 TM=TM, coil_type='rat', dMRS_acq_type='metab',
                 scanNo=','.join(str(s.scan_id) for s in scans if s.is_metab)),
            dict(study_name='sub-01', acqType='SPECIAL', analyse='y', raw_data_folder=study.name, sessNo=1,
                 TM=TM, coil_type='rat', dMRS_acq_type='water',
                 scanNo=','.join(str(s.scan_id) for s in scans if not s.is_metab))]
    pd.DataFrame(rows).to_excel(tmp_path / 'ScanList_test.xlsx', index=False)
    lcm = tmp_path / 'lcm'
    lcm.mkdir()
    shutil.copy2(LCM_DIR / 'lcmodel', lcm)
    return scans


def _cfg(tmp_path, backend):
    return dict(subj_list=['sub-01'], data_path=str(tmp_path), prep_foldername=f'preprocessed_{backend}',
                scan_list_name='ScanList_test.xlsx', basis_set=str(BASIS_DIR), redo_processing=1,
                LC_model_path=str(tmp_path / 'lcm'), MATLAB_Runtime=str(MCR_ROOT), dmrs_preproc_backend=backend)


def _niftis(tmp_path, backend):
    files = glob.glob(str(tmp_path / 'derivatives' / f'preprocessed_{backend}' / '**' / 'nifti_quantified' /
                          '*.nii.gz'), recursive=True)
    return {Path(f).name[5:-7]: np.asarray(nib.load(f).dataobj).ravel() for f in files}


def _matlab_reference_signal(tmp_path, scans):
    """nifti content built from the cached MATLAB .coord files the same way Step1_preproc does it."""
    from dmri_dmrs_toolbox.dmrs.dmrsdata import DMRSDataset
    q = tmp_path / 'matlab_coords'
    q.mkdir()
    for s in scans:
        if s.is_metab:
            for f in (s.ref_dir / 'quantified').glob('*.coord'):
                shutil.copy2(f, q / f.name)
    ds = DMRSDataset()
    ds.load_lcm_quantified_directory(q, tmp_path / 'raw_data' / scans[0].raw_link.name)
    return {m: np.asarray(ds.signal[m], dtype=np.float32).squeeze() for m in ds.metabolites}


def _compare(a, b):
    assert set(a) == set(b)
    n_exact = 0
    for m in a:
        assert a[m].shape == b[m].shape, m
        n_exact += np.array_equal(a[m], b[m])
        if m in ANALYSED:
            np.testing.assert_allclose(a[m], b[m], rtol=0.02, err_msg=m)
    print(f'{n_exact}/{len(a)} metabolite series bit-identical; differing: '
          f'{[m for m in a if not np.array_equal(a[m], b[m])]}')
    return n_exact


@pytest.mark.slow
def test_step1_python_backend_matches_matlab_coords(tmp_path):
    from dmri_dmrs_toolbox.dmrs.Step1_preproc import Step1_preproc
    scans = _data_path(tmp_path)
    Step1_preproc(_cfg(tmp_path, 'python'))
    py = _niftis(tmp_path, 'python')
    ref = _matlab_reference_signal(tmp_path, scans)
    n_exact = _compare(py, ref)
    assert len(py) >= 20
    assert n_exact >= 0.9 * len(py), f'{n_exact}/{len(py)} metabolite series bit-identical'


@pytest.mark.slow
@pytest.mark.matlab_runtime
@requires_runtime
def test_step1_python_vs_matlab_backend(tmp_path):
    from dmri_dmrs_toolbox.dmrs.Step1_preproc import Step1_preproc
    _data_path(tmp_path)
    Step1_preproc(_cfg(tmp_path, 'python'))
    Step1_preproc(_cfg(tmp_path, 'matlab'))
    py, ml = _niftis(tmp_path, 'python'), _niftis(tmp_path, 'matlab')
    n_exact = _compare(py, ml)
    assert n_exact >= 0.9 * len(py), f'{n_exact}/{len(py)} metabolite series bit-identical'
