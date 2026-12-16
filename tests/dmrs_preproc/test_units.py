"""T0: unit tests of the port that need neither MATLAB nor the HC data. They target the places where a naive
numpy translation silently differs from MATLAB."""

import math
import struct
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import least_squares

from dmri_dmrs_toolbox.dmrs.preproc import fdlibm
from dmri_dmrs_toolbox.dmrs.preproc.bruker import create_study, parse_method, study_date
from dmri_dmrs_toolbox.dmrs.preproc.fida import (FidA, matlab_squeeze, op_align_averages_fd_jm_conj,
                                                 op_rmbadaverages_jm)
from dmri_dmrs_toolbox.dmrs.preproc.lcmodel import matlab_datetime_now, write_control, write_raw
from dmri_dmrs_toolbox.dmrs.preproc.matlab_compat import (colon, fmt_E, mldivide_tall, polyfit, polyval,
                                                          round_half_away, sprintf_i, str2double, strsplit)
from dmri_dmrs_toolbox.dmrs.preproc.nlinfit import nlinfit

DATA = Path(__file__).parent / 'data'


# ---------------------------------------------------------------- MATLAB built-ins
class TestColon:
    def test_matlab_construction_not_arange(self):
        v = colon(0, 0.1, 1)
        assert v.size == 11
        assert v[-1] == 1.0                       # snapped to b
        assert v[3] == 3 * 0.1                    # first half: a + k*d  (0.30000000000000004)
        assert v[7] == 1.0 - 3 * 0.1              # second half: last - k*d
        assert v[5] == 0.5                        # middle: (a+last)/2
        assert np.arange(0, 1.05, 0.1)[7] != v[7]  # numpy differs in the last bit here

    def test_dwell_time_vector(self):
        dw = 1 / 5000
        t = colon(0, dw, 4095 * dw)
        assert t.size == 4096 and t[0] == 0 and t[-1] == 4095 * dw

    def test_decreasing_and_empty(self):
        f = colon(2500, -5000 / 4095, -2500)
        assert f.size == 4096 and f[0] == 2500 and f[-1] == -2500
        assert np.all(np.diff(f) < 0)
        assert colon(1, 1, 0).size == 0 and colon(0, -1, 1).size == 0 and colon(0, 0, 1).size == 0

    def test_integer_steps(self):
        assert colon(1, 1, 5.7).tolist() == [1, 2, 3, 4, 5]
        assert colon(0, 3, 10).tolist() == [0, 3, 6, 9]


def test_round_half_away_from_zero():
    assert [round_half_away(x) for x in (0.5, 1.5, 2.5, -2.5, 76.125, -0.4)] == [1, 2, 3, -3, 76, -0.0]
    np.testing.assert_array_equal(round_half_away(np.array([0.5, 2.5, -1.5])), [1, 3, -2])


@pytest.mark.parametrize('s,expected', [
    ('76.125,', 76.125), ('\n5000', 5000.0), ('1,200.5', 1200.5), (' 3e3 ', 3000.0), ('-Inf', -math.inf),
    ('400.3245', 400.3245), ('.5', 0.5), ('5.', 5.0)])
def test_str2double(s, expected):
    assert str2double(s) == expected


@pytest.mark.parametrize('s', ['', 'abc', '1.2.3', 'Yes', '12abc'])
def test_str2double_nan(s):
    assert math.isnan(str2double(s))


def test_str2double_cell_and_strsplit():
    assert strsplit(' a  b\n') == ['', 'a', 'b', '']
    v = str2double(strsplit('0 349.18\n69.2 '))
    assert v.shape == (1, 4) and v[0, 2] == 69.2 and math.isnan(v[0, 3])


def test_mldivide_tall_matches_lstsq_and_handles_rank_deficiency():
    rng = np.random.default_rng(0)
    A = rng.normal(size=(200, 2)) * [1, 1e4]
    b = rng.normal(size=200)
    np.testing.assert_allclose(mldivide_tall(A, b), np.linalg.lstsq(A, b, rcond=None)[0], rtol=1e-12)
    A0 = np.c_[A[:, 0], np.zeros(200)]          # rank 1: MATLAB returns the basic solution (zero there)
    x = mldivide_tall(A0, b)
    assert x[1] == 0 and np.isclose(x[0], A0[:, 0] @ b / (A0[:, 0] @ A0[:, 0]))


def test_polyfit_polyval():
    x = np.arange(1, 50.)
    y = 0.01 * x ** 2 - 0.3 * x + 2
    np.testing.assert_allclose(polyfit(x, y, 2), [0.01, -0.3, 2], rtol=1e-10)
    np.testing.assert_allclose(polyval([1, 2, 3], x), x ** 2 + 2 * x + 3, rtol=1e-15)
    with np.errstate(invalid='ignore'):
        assert np.all(np.isnan(polyfit(x, np.full_like(x, np.nan), 2)))


def test_matlab_squeeze_keeps_column():
    assert matlab_squeeze(np.zeros((1, 1, 7))).shape == (7, 1)
    assert matlab_squeeze(np.zeros((5, 1, 7))).shape == (5, 7)


def test_fdlibm_matches_java_strictmath_bitwise():
    """MATLAB's scalar cos/sin is fdlibm; the fixture was generated with Java StrictMath (fdlibm 5.3)."""
    h = lambda s: struct.unpack('>d', struct.pack('>Q', int(s, 16)))[0]
    b = lambda v: struct.pack('>d', v)
    n_glibc_diff = 0
    lines = (DATA / 'strictmath_cos_sin.txt').read_text().split('\n')
    for line in filter(None, lines):
        x, c, s = map(h, line.split())
        assert b(fdlibm.cos(x)) == b(c), x
        assert b(fdlibm.sin(x)) == b(s), x
        n_glibc_diff += (math.cos(x) != c) or (math.sin(x) != s)
    assert n_glibc_diff > 0      # the fixture does exercise cases where glibc and fdlibm disagree


# ---------------------------------------------------------------- Bruker parsing (stage a)
METHOD = """##TITLE=Parameter List
##$PVM_SpecAcquisitionTime=819.2
##$PVM_SpecSWH=( 1 )
5000
##$Method=<User:specialjmDWspIRnoXtt>
##$PVM_SpecMatrix=( 1 )
{np}
##$PVM_Nucleus1Enum=1H
##$PVM_FrqRef=( 8 )
400.3245 400.3245 0 0 0 0 0 0
##$PVM_FrqWorkOffsetPpm=( 8 )
0 0 0 0 0 0 0 0
##$PVM_RepetitionTime=3000
##$PVM_RgValue=101
##$PVM_VoxArrSize=( 1, 3 )
2.5 2 3
##$PVM_EncSpectroscopy=Yes
##$PVM_NRepetitions={nrep}
##$PVM_NAverages={nav}
##$PVM_EchoTime=18
##$Bvalue=30000
##$DiffusionTime=46.146
##$PVM_ArrayPhase=( {nc} )
{phases}
##$PVM_EncChanScaling=( {nc} )
{scal}
##$PVM_EncChanPhase=( 4 )
254.084 310.0975 331.5845 314.3915
$$ @vis= PVM_ArrayPhase PVM_EncChanScaling
##END=
"""
ACQP = """##TITLE=Parameter List
##$ACQ_RxFilterInfo=( 2 )
(3.4, 0, 8, 19.7, 31) (0, 15.125, 14.25, 18.77, 31)
##$ACQ_adc_overflow=( 2 )
No No
##END=
"""


def _method(np_=8, nrep=4, nav=1, phases=(0, 349.18, 69.2, 344.2), scal=(0.53, 0.548, 0.671, 0.52)):
    return METHOD.format(np=np_, nrep=nrep, nav=nav, nc=len(phases), phases=' '.join(map(str, phases)),
                         scal=' '.join(map(str, scal)))


def test_parse_method_scanner_semantics():
    p = parse_method(_method(), 4)
    assert p['acq_time'] == 819.2 and p['spectralwidth'] == 5000 and p['np'] == 8
    assert p['sequence'] == '<User:specialjmDWspIRnoXtt>' and p['nucleus'] == '1H'
    assert p['resfreq'] == 400.3245 and p['ppm_ref'] == 0 and p['gain'] == 101
    assert p['voxs'] == ['2.5', '2', '3'] and p['acqtype'] == 'Yes'
    np.testing.assert_array_equal(p['bvalue'], [[30000]])
    np.testing.assert_array_equal(p['rxarrayphases'], [[0, 349.18, 69.2, 344.2]])


def test_parse_method_wrapped_array_and_missing_keys():
    text = _method().replace('0 349.18 69.2 344.2', '0 349.18\n69.2 344.2').replace('##$PVM_EchoTime=18\n', '')
    p = parse_method(text, 4)
    np.testing.assert_array_equal(p['rxarrayphases'], [[0, 349.18, 69.2, 344.2]])
    assert 'te' not in p                                   # MATLAB skips missing keys
    assert 'rxarrayphases' not in parse_method(_method(), 2)  # ( 2 ) key absent in a 4-coil file


def test_parse_method_comment_after_array_is_swallowed():
    """MATLAB quirk, reproduced: the array scanner reads up to the next '#', so a '$$' line right after an array
    becomes part of it (NaN entries). Real files only have '$$' lines after arrays the code does not read."""
    text = _method().replace('##$PVM_EncChanPhase=( 4 )\n254.084 310.0975 331.5845 314.3915\n', '')
    p = parse_method(text, 4)
    assert p['scalingloops'].shape == (1, 8) and np.isnan(p['scalingloops'][0, 4:]).all()


def _fake_scan(tmp_path, nc=4, nrep=4, nav=1, npts=8, phases=None, scal=None, study='20250101_120000_fake'):
    phases = phases if phases is not None else (0, 349.18, 69.2, 344.2)[:nc]
    scal = scal if scal is not None else (0.53, 0.548, 0.671, 0.52)[:nc]
    d = tmp_path / study / '7'
    (d / 'pdata' / '1').mkdir(parents=True)
    (d / 'method').write_text(_method(npts, nrep, nav, phases, scal))
    (d / 'acqp').write_text(ACQP)
    rng = np.random.default_rng(1)
    np.asarray(rng.integers(-1000, 1000, nrep * npts * 2), '<i4').tofile(d / 'fid')
    # labelled rawdata.job0: value encodes (acquisition, coil, point, re/im)
    a, c, p, ri = np.meshgrid(np.arange(nav * nrep), np.arange(nc), np.arange(npts), np.arange(2), indexing='ij')
    job = (a * 100000 + c * 10000 + p * 10 + ri + 1) * np.where(ri == 1, -1, 1)
    np.asarray(job, '<i4').tofile(d / 'rawdata.job0')
    return tmp_path / study


@pytest.mark.parametrize('nc,coil_type', [(4, 'rat'), (2, 'mouse')])
def test_job0_reorganisation_and_coil_combination(tmp_path, nc, coil_type):
    study_dir = _fake_scan(tmp_path, nc=nc)
    ser, st = create_study(study_dir, tmp_path / 'out', 7, coil_type)
    nav, nrep, npts = 1, 4, 8
    a, c, p = np.meshgrid(np.arange(nav * nrep), np.arange(nc), np.arange(npts), indexing='ij')
    re = (a * 100000 + c * 10000 + p * 10 + 1).astype(float)
    im = -(a * 100000 + c * 10000 + p * 10 + 2).astype(float)
    ph = np.ravel(st['rxarrayphases'])
    sc = np.ravel(st['scalingloops'])
    comb_re = sum((re[:, k] * fdlibm.cos(ph[k] / 180 * math.pi) - im[:, k] * fdlibm.sin(ph[k] / 180 * math.pi)) * sc[k]
                  for k in range(nc))
    comb_im = sum((re[:, k] * fdlibm.sin(ph[k] / 180 * math.pi) + im[:, k] * fdlibm.cos(ph[k] / 180 * math.pi)) * sc[k]
                  for k in range(nc))
    norm = 101 * (2.5 * 2 * 3) / nav * (nc * sc[0])
    np.testing.assert_allclose(st['datajob0']['real'][:, 0, :], comb_re / norm, rtol=1e-13)
    np.testing.assert_allclose(st['datajob0']['imag'][:, 0, :], -comb_im / norm, rtol=1e-13)
    assert st['process']['lsfid'] == 4                     # round(3.4)+1
    assert ser['filename'] == 'Bruker_2025-01-01_7_data_ser.mat'
    assert (tmp_path / 'out' / 'raw' / 'Bruker_2025-01-01_7_data_rawdatajob0.mat').exists()
    assert 'nav' not in st and 'te' in st                  # MATLAB rmfield / `stuy` typo


def test_study_date_needs_bruker_timestamp():
    assert study_date('/x/20250630_094336_Toi_dMRS/') == '2025-06-30 09:43:36'
    with pytest.raises(ValueError):
        study_date('/x/20250630_rat1/')                   # the compiled app fails here as well


def test_unknown_coil_type_fails(tmp_path):
    with pytest.raises(ValueError):
        create_study(_fake_scan(tmp_path), tmp_path / 'out', 7, 'human')


# ---------------------------------------------------------------- nlinfit and FID-A
def _fid(n=1024, dw=1 / 5000, seed=0):
    rng = np.random.default_rng(seed)
    t = np.arange(n) * dw
    x = sum(a * np.exp((2j * np.pi * f - 1 / T2) * t) for a, f, T2 in [(1, 300, 0.05), (0.6, -420, 0.03), (0.4, 80, 0.08)])
    return t, x + rng.normal(0, 0.002, n) + 1j * rng.normal(0, 0.002, n)


def _model(dw):
    def m(p, x):
        t = np.arange(x.size) * dw
        s = x * np.exp(1j * (t * p[0] * 2 * math.pi)) * np.exp(1j * (p[1] * math.pi / 180))
        return np.concatenate([s.real, s.imag])
    return m


@pytest.mark.parametrize('f0,p0', [(3.2, -40.0), (-12.0, 150.0), (25.0, 10.0), (0.0, -170.0)])
def test_nlinfit_recovers_shift_and_agrees_with_scipy(f0, p0):
    dw = 1 / 5000
    t, base = _fid(dw=dw)
    x = base * np.exp(-1j * (2 * np.pi * f0 * t + np.deg2rad(p0)))     # shifted copy
    y = np.concatenate([base.real, base.imag])
    model = _model(dw)
    info = {}
    beta = nlinfit(x, y, model, [0.0, 0.0], info=info)
    ref = least_squares(lambda b: model(b, x) - y, [0.0, 0.0], xtol=1e-14, ftol=1e-14, gtol=1e-14).x
    np.testing.assert_allclose(beta, ref, atol=1e-6)
    if abs(f0) < 20:
        np.testing.assert_allclose(beta, [f0, p0], atol=0.05)
    assert info['cause'] in ('tolx', 'tolfun')


def test_nlinfit_maxiter_and_degenerate_model():
    dw = 1 / 5000
    t, base = _fid(dw=dw)
    y = np.concatenate([base.real, base.imag])
    info = {}
    nlinfit(base * np.exp(-2j * np.pi * 9 * t), y, _model(dw), [0, 0], MaxIter=2, info=info)
    assert info['iterations'] == 2 and info['cause'] == 'maxiter'
    info = {}
    beta = nlinfit(base, y, lambda p, x: np.ones(2 * x.size), [1.5, -2.0], info=info)  # beta has no effect
    np.testing.assert_array_equal(beta, [1.5, -2.0])
    assert info['cause'] in ('tolx', 'stall', 'tolfun')


def _fida(fids, sw=5000.0, resfreq=400.32):
    n = fids.shape[0]
    dw = 1 / sw
    f = colon(sw / 2, -sw / (n - 1), -sw / 2)
    return FidA(fids=fids, specs=None, spectralwidth=sw, dwelltime=dw, t=colon(0, dw, (n - 1) * dw),
                sz=[n, fids.shape[1], 1, 1], averages=fids.shape[1], rawAverages=fids.shape[1], subspecs=1,
                rawSubspecs=1, txfrq=resfreq, Bo=resfreq / 42.576, n=n,
                dims=dict(t=1, averages=2, coils=0, subSpecs=0, extras=0), ppm=f / resfreq + 4.7,
                flags=dict(averaged=0, addedrcvrs=1))


def test_rmbadaverages_finds_injected_outliers():
    rng = np.random.default_rng(3)
    t, base = _fid(2048)
    fids = np.stack([base + 0.01 * (rng.normal(size=2048) + 1j * rng.normal(size=2048)) for _ in range(40)], 1)
    fids[:, 7] *= 3
    fids[:, 30] *= 2.5
    out, metric, bad = op_rmbadaverages_jm(_fida(fids), 1.5, 'f')
    assert bad.ravel().tolist() == [8, 31]                 # 1-based, as MATLAB find
    assert out.fids.shape[1] == 38
    np.testing.assert_array_equal(out.fids[:, 0], np.conj(fids[:, 0]))   # _jm variant conjugates


def test_rmbadaverages_identical_averages_rejects_nothing():
    _, base = _fid(1024)
    fids = np.repeat(base[:, None], 10, axis=1)
    with np.errstate(invalid='ignore', divide='ignore'):
        out, metric, bad = op_rmbadaverages_jm(_fida(fids), 1.5, 'f')
    assert bad.size == 0 and out.fids.shape[1] == 10       # std=0 -> NaN z-scores -> no rejection (as MATLAB)


def test_alignment_removes_known_drift():
    rng = np.random.default_rng(5)
    t, base = _fid(4096)
    shifts = rng.uniform(-8, 8, 16)
    phases = rng.uniform(-60, 60, 16)
    fids = np.stack([base * np.exp(-1j * (2 * np.pi * s * t + np.deg2rad(p))) for s, p in zip(shifts, phases)], 1)
    out, fs, phs = op_align_averages_fd_jm_conj(_fida(fids), -100, 100, 0.5, 'y')   # whole spectrum, t < 0.5 s
    # each average is aligned to the mean of all: fitted shift = injected shift + one common offset
    assert np.std(fs.ravel() - shifts) < 0.01
    assert np.std(phs.ravel() - phases) < 0.5
    aligned = np.conj(out.fids)                            # the _jm_conj variant returns conjugated FIDs
    spread = np.abs(aligned - aligned.mean(1, keepdims=True)).max() / np.abs(aligned).max()
    assert spread < 0.02


# ---------------------------------------------------------------- LCModel files (stage c)
def test_fmt_E_and_exponent_stripping(tmp_path):
    assert fmt_E(1) == '  1.00000E+00' and fmt_E(-0.0) == ' -0.00000E+00'
    assert fmt_E(float('nan')) == '          NaN' and len(fmt_E(-math.inf)) == 13
    write_raw(tmp_path / 'x.RAW', [1.0, -2.5e-5, 0.0, 1.234567e10], [3e-300, -1.0, -0.0, 5.0], 18.75)
    lines = (tmp_path / 'x.RAW').read_text().split('\n')
    assert lines[:7] == [' ', ' $NMID', " ID=''", " FMTDAT='(2E13.5)'", ' TRAMP=   1.00000E+0',
                         ' VOLUME=   1.87500E+1', ' $END']
    assert lines[7] == '   1.00000E+0  3.00000E-300'      # 3-digit exponent eats one pad space, as in C/MATLAB
    assert lines[8] == '  -2.50000E-5  -1.00000E+0'
    assert lines[9] == '   0.00000E+0  -0.00000E+0'
    assert lines[10] == '   1.23457E+10   5.00000E+0'


def test_control_file_layout(tmp_path):
    write_control(tmp_path / 'x.CONTROL', 'SUM_x', '/b/basis.BASIS', '/r', '/w', title_time='16-Dec-2026 16:48:28')
    text = (tmp_path / 'x.CONTROL').read_text()
    assert ' DELTAT = 2.00e-04\n' in text            # MATLAB '%.2i' with a non-integer value
    assert " TITLE = 'SUM_x 16-Dec-2026 16:48:28'\n" in text
    assert text.startswith(' $LCMODL\n ATTH2O = 1.0\n') and text.endswith(" FILRAW = '/w/SUM_x.RAW'\n $END")
    assert 'NRATIO = 0\nNSIMUL = 0\nNOMIT = 0\n' in text   # these three lines have no leading space in MATLAB
    assert sprintf_i(2, 2048) == '2048'


def test_matlab_datetime_format():
    import datetime
    assert matlab_datetime_now(datetime.datetime(2026, 3, 5, 7, 8, 9)) == '05-Mar-2026 07:08:09'
