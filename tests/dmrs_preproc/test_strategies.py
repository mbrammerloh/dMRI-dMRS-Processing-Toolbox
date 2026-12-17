"""Shot-combination strategies (data_analysis/dmrs_combine_shots_first/strategies.py) on synthetic shots with known
phases, frequencies and amplitudes. No HC data needed."""

import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'data_analysis' / 'dmrs_combine_shots_first'))
import strategies as S  # noqa: E402

from dmri_dmrs_toolbox.dmrs.preproc import fida  # noqa: E402
from dmri_dmrs_toolbox.dmrs.preproc.matlab_compat import colon  # noqa: E402

NPTS, SW, RESFREQ = 2048, 5000.0, 400.2


def series(fids):
    """FID-A structure as convert_study_job0 builds it, for shots fids [t x shots]."""
    fmax = SW / 2
    f = colon(fmax, -2 * fmax / (NPTS - 1), -fmax)
    return fida.FidA(fids=fids, specs=fida.fft_t(fids), spectralwidth=SW, dwelltime=1 / SW,
                     t=colon(0, 1 / SW, (NPTS - 1) / SW), sz=[NPTS, fids.shape[1], 1, 1], averages=fids.shape[1],
                     rawAverages=fids.shape[1], subspecs=1, rawSubspecs=1, txfrq=RESFREQ, Bo=RESFREQ / 42.576,
                     n=NPTS, dims=dict(t=1, averages=2, coils=0, subSpecs=0, extras=0), ppm=f / RESFREQ + 4.7,
                     flags=dict(writtentostruct=1, gotparams=1, filtered=0, zeropadded=0, freqcorrected=0,
                                phasecorrected=0, averaged=0, addedrcvrs=1, Subtracted=1, Writtentotext=0,
                                Downsampled=0, avgNormalized=0, isISIS=0))


def fid(lines, t2=0.06):
    """Sum of damped lines (true ppm, amplitude). fft_t uses ifft, so FID-A ppm = nu / RESFREQ + 4.7, and the axis
    is mirrored (FID-A ppm = 9.4 - true ppm): nu = (4.7 - ppm) * RESFREQ."""
    t = np.arange(NPTS) / SW
    return sum(a * np.exp((1j * 2 * math.pi * (4.7 - p) * RESFREQ - 1 / t2) * t) for p, a in lines)


INNER = fid([(2.01, 1.0), (3.03, 0.8), (3.22, 0.6), (3.6, 0.3)])
OUTER = fid([(1.3, 3.0), (2.01, 1.5), (3.03, 2.0), (3.22, 1.0)], t2=0.03)   # broader, lipid-dominated, larger


def shots(signal, phases, noise, rng, freqs=None):
    t = np.arange(NPTS) / SW
    n = len(phases)
    freqs = np.zeros(n) if freqs is None else freqs
    x = signal[:, None] * np.exp(1j * (np.asarray(phases)[None, :] + 2 * math.pi * t[:, None] * freqs[None, :]))
    return x + noise / math.sqrt(2) * (rng.normal(size=x.shape) + 1j * rng.normal(size=x.shape))


def circ_sd(r):
    return np.rad2deg(np.sqrt(-2 * np.log(min(np.abs(np.mean(np.exp(1j * r))), 1.0))))


def lb(x):
    return S._lb(x, S._lb_factor(x, S.LB_ALL))


@pytest.mark.parametrize('noise', [0.0, 0.3])
def test_phase_ml_recovers_phases_across_wrap(noise):
    rng = np.random.default_rng(1)
    phi = rng.uniform(-math.pi, math.pi, 64)            # whole circle, including the +-180 deg wrap
    x = lb(series(shots(INNER, phi, noise, rng)))
    f, ph = S.estimate(x, S.STRATEGIES['phase_ml'])
    assert np.all(f == 0)
    resid = phi + np.deg2rad(ph)                        # constant (reference phase) if every shot is aligned
    W, _, _ = S._windowed(x, S.WIN)
    oracle = S._windowed(lb(series(INNER[:, None])), S.WIN)[0][:, 0]
    best = circ_sd(phi - S._ml_phase(W, oracle))         # phase error with the true reference
    assert circ_sd(resid) < (0.01 if noise == 0 else 1.2 * best)


@pytest.mark.parametrize('noise', [0.01, 0.1])
def test_phase_ml_leaves_frequency_block_freq_recovers_it(noise):
    rng = np.random.default_rng(2)
    n = 64
    df = np.repeat([0.0, 5.0, -4.0, 2.0, 0.0, 6.0, -5.0, 1.0], 8)      # Hz, constant within blocks of 8
    phi = rng.normal(0, 0.5, n)
    x = lb(series(shots(INNER, phi, noise, rng, freqs=df)))
    f_ml, _ = S.estimate(x, S.STRATEGIES['phase_ml'])
    assert np.all(f_ml == 0)                            # documented limitation: frequency is not corrected
    f_bl, _ = S.estimate(x, S.STRATEGIES['block_freq'])
    total = (f_bl + df)[::8]                            # aligned blocks -> same residual frequency everywhere
    # oracle: each block's frequency against the true reference (the error floor at this noise level)
    W, t, _ = S._windowed(x, S.WIN)
    true = S._windowed(lb(series(INNER[:, None])), S.WIN)[0][:, 0]
    oracle = np.array([S._ml_freq((W[:, s:s + 8] * np.exp(1j * S._ml_phase(W[:, s:s + 8], true))[None, :]).sum(1),
                                  true, t) for s in range(0, n, 8)]) + df[::8]
    assert np.std(total - total.mean()) < max(1.5 * np.std(oracle), 0.05)


def test_inner_phase_tracks_localized_not_cancelling_signal():
    rng = np.random.default_rng(3)
    n = 96
    phi_in, psi_out = rng.normal(0, 1.0, n), rng.normal(0, 1.0, n)      # independent phases, 57 deg SD each
    phi_in2, psi_out2 = rng.normal(0, 1.0, n), rng.normal(0, 1.0, n)
    on = series(shots(INNER, phi_in, 0.05, rng) + shots(OUTER, psi_out, 0.0, rng))
    off = series(shots(INNER, phi_in2, 0.05, rng) - shots(OUTER, psi_out2, 0.0, rng))
    _, ph_inner = S.estimate(lb(on), S.STRATEGIES['inner_phase'], lb(off))
    _, ph_common = S.estimate(lb(on), S.STRATEGIES['phase_ml'])
    assert circ_sd(phi_in + np.deg2rad(ph_inner)) < 5            # localized phase recovered
    assert circ_sd(psi_out + np.deg2rad(ph_common)) < circ_sd(phi_in + np.deg2rad(ph_common))
    assert circ_sd(phi_in + np.deg2rad(ph_common)) > 30          # common phase follows the larger, cancelling part


def test_mad_rejects_signal_loss_not_noise():
    rng = np.random.default_rng(4)
    x = series(shots(np.zeros(NPTS), np.zeros(256), 1.0, rng))           # noise only
    _, _, bad = S.rmbad_mad(x)
    assert bad.size <= 2                                 # modified z > 3.5: ~0.1 % expected on near-Gaussian metric
    _, _, bad_sd = fida.op_rmbadaverages_jm(x, 1.5, 'f')
    assert bad_sd.size > 5 * max(bad.size, 1)            # the 1.5-SD rule rejects clean shots by construction
    amp = np.ones(64)
    amp[17] = 0.5
    y = series(shots(INNER, np.zeros(64), 0.05, rng) * amp[None, :])
    _, _, bad = S.rmbad_mad(y)
    assert bad.ravel().astype(int).tolist() == [18]      # 1-based, as op_rmbadaverages_jm


def test_apply_matches_fida_output_convention():
    rng = np.random.default_rng(5)
    x = lb(series(shots(INNER, np.zeros(16), 0.0, rng)))
    ref, fs, phs = fida.op_align_averages_fd_jm_conj(x, *S.WIN, S.TMAX, 'y')
    out, f, ph = S.apply(x, np.zeros(16), np.zeros(16))
    assert np.allclose(fs, 0, atol=1e-6) and np.allclose(phs, 0, atol=1e-6)
    assert np.allclose(out.fids, ref.fids, atol=1e-9 * np.abs(ref.fids).max())
    assert f.shape == fs.shape and ph.shape == phs.shape


def test_combine_strategies_run_and_keep_pairs_consistent():
    rng = np.random.default_rng(6)
    n = 32
    on = series(shots(INNER, rng.normal(0, 0.3, n), 0.1, rng) + shots(OUTER, rng.normal(0, 0.3, n), 0, rng))
    off = series(shots(INNER, rng.normal(0, 0.3, n), 0.1, rng) - shots(OUTER, rng.normal(0, 0.3, n), 0, rng))
    for name in list(S.STRATEGIES) + ['none']:
        s, k, _ = S.combine(on, off, name)
        assert 0 < k <= n and s.shape == (NPTS,) and np.all(np.isfinite(s))
        # localized signal recovered, outer cancelled: the projection on 2*INNER dominates the one on OUTER
        outer_perp = OUTER - np.vdot(INNER, OUTER) / np.vdot(INNER, INNER) * INNER
        assert abs(np.vdot(INNER, s)) > 3 * abs(np.vdot(outer_perp, s))


# --- the production option: preprocess(alignment='phase_ml'), lcmodel shift_max -----------------------------------

def test_fida_phase_ml_equals_analysis_strategy():
    rng = np.random.default_rng(7)
    x = lb(series(shots(INNER, rng.normal(0, 1.0, 48), 0.2, rng) + shots(OUTER, rng.normal(0, 1.0, 48), 0, rng)))
    out, fs, phs = fida.op_align_averages_phase_ml(x, *S.WIN, S.TMAX, 'y')
    ref, f_ref, ph_ref = S.apply(x, *S.estimate(x, S.STRATEGIES['phase_ml']))
    assert np.all(fs == 0) and fs.shape == (48, 1)
    assert np.allclose(phs, ph_ref, atol=1e-9)
    assert np.allclose(out.fids, ref.fids, rtol=0, atol=1e-12 * np.abs(ref.fids).max())


def test_preprocess_rejects_unknown_alignment(tmp_path):
    from dmri_dmrs_toolbox.dmrs.preproc.preprocess import preprocess
    with pytest.raises(ValueError, match='alignment'):
        preprocess(tmp_path, 1, alignment='phase')


def test_lcmodel_control_shift_range(tmp_path):
    from dmri_dmrs_toolbox.dmrs.preproc.lcmodel import write_control
    args = ('x', 'basis.BASIS', str(tmp_path), str(tmp_path))
    write_control(tmp_path / 'a', *args, title_time='t')
    write_control(tmp_path / 'b', *args, title_time='t', shift_max=0.08)
    a, b = (tmp_path / 'a').read_text().splitlines(), (tmp_path / 'b').read_text().splitlines()
    assert ' SHIFMN = -0.2,-0.1' in a and ' SHIFMX = 0.3,0.3' in a           # compiled-app default unchanged
    diff = [(x, y) for x, y in zip(a, b) if x != y]
    assert diff == [(' SHIFMN = -0.2,-0.1', ' SHIFMN = -0.08,-0.08'), (' SHIFMX = 0.3,0.3', ' SHIFMX = 0.08,0.08')]


@pytest.mark.hc_data
def test_preprocess_phase_ml_matches_analysis_patch(tmp_path):
    from conftest import requires_hc  # noqa: F401  (skip logic lives in the marker)
    from hc_data import hc_scans
    from dmri_dmrs_toolbox.dmrs.preproc import preprocess as P
    from dmri_dmrs_toolbox.dmrs.preproc.bruker import create_study
    s = next((x for x in hc_scans(['20250630']) if x.scan_id == 50), None)
    if s is None:
        pytest.skip('HC data not available')
    sums = []
    for mode in ('option', 'patch'):
        d = tmp_path / mode
        create_study(s.raw_link, d, s.scan_id, 'rat')
        if mode == 'option':
            P.preprocess(d, s.scan_id, qc_plots=False, alignment='phase_ml')
        else:
            with S.Patch(P, 'phase_ml'):
                P.preprocess(d, s.scan_id, qc_plots=False)
        st = P._load(next((d / 'processed' / 'sum').glob('SUM_*.mat')))
        sums.append(np.ravel(st['data']['real']) + 1j * np.ravel(st['data']['imag']))
        fp = P._load(next((d / 'processed').glob('*_processed.mat')))['fidaprocess']
        assert np.all(np.ravel(fp['fsa']) == 0) and np.all(np.ravel(fp['fsb']) == 0)
    assert np.allclose(sums[0], sums[1], rtol=0, atol=1e-9 * np.abs(sums[1]).max())
