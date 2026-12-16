"""The 'combine ON and OFF first' variant (b_Preprocessing_FidA_9p4T_EM3, combshot1stOn=1). There is no MATLAB
reference for it: EM3 computes the combined result but saves the separately processed one (see QUIRKS.md), so
these tests check the bookkeeping, not numbers."""

import numpy as np
import pytest

from compare import load_study
from conftest import requires_hc
from hc_data import hc_scans

pytestmark = [pytest.mark.hc_data, requires_hc]


@pytest.fixture(scope='module')
def combined(tmp_path_factory):
    from dmri_dmrs_toolbox.dmrs.preproc.bruker import create_study
    from dmri_dmrs_toolbox.dmrs.preproc.preprocess import preprocess
    s = next(x for x in hc_scans(['20250630']) if x.scan_id == 52)
    out = {}
    for variant, kw in [('separate', {}), ('combined', dict(combine_shots_first=True))]:
        d = tmp_path_factory.mktemp(variant)
        create_study(s.raw_link, d, s.scan_id, 'rat')
        preprocess(d, s.scan_id, qc_plots=False, **kw)
        out[variant] = (load_study(next((d / 'processed').glob('*_processed.mat'))),
                        load_study(next((d / 'processed' / 'sum').glob('SUM_*.mat'))))
    out['ref'] = load_study(next((s.ref_dir / 'processed' / 'sum').glob('SUM_*.mat')))
    return s, out


def test_combined_bookkeeping(combined):
    s, out = combined
    proc, summ = out['combined']
    fp = proc['fidaprocess']
    n_pairs = s.nrep // 2
    assert set(fp) == {'phsc', 'fsc', 'metricc', 'badAveragesc'}
    assert np.size(fp['fsc']) == n_pairs
    K = n_pairs - np.size(fp['badAveragesc'])
    assert proc['data']['real'].shape[0] == K
    assert float(np.ravel(proc['params']['nt'])[0]) == 2 * K == float(np.ravel(summ['params']['nt'])[0])
    pairs = proc['data']['real'][:, 0, :] + 1j * proc['data']['imag'][:, 0, :]
    np.testing.assert_allclose(summ['data']['real'][0, 0] + 1j * summ['data']['imag'][0, 0], pairs.sum(0), rtol=1e-12)


def test_default_still_matches_matlab(combined):
    _, out = combined
    new = out['separate'][1]['data']
    ref = out['ref']['data']
    z = lambda d: d['real'].ravel() + 1j * d['imag'].ravel()
    assert np.max(np.abs(z(new) - z(ref))) / np.max(np.abs(z(ref))) < 1e-6


def test_combined_differs_and_has_same_scale(combined):
    """Both variants normalise by nt = 2 x kept pairs, so the summed FID per acquisition is comparable."""
    _, out = combined
    z = lambda st: (st['data']['real'].ravel() + 1j * st['data']['imag'].ravel()) / float(np.ravel(st['params']['nt'])[0])
    a, b = z(out['separate'][1]), z(out['combined'][1])
    assert not np.allclose(a, b)
    assert 0.8 < np.abs(b[:200]).sum() / np.abs(a[:200]).sum() < 1.2
