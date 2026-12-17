"""FID-A functions used by the dSPECIAL preprocessing, ported from the FID-A copy bundled with the compiled app
(including the `_jm` variants that conjugate their output). Arrays follow MATLAB's layout: fids[:, n] is
average n, time along axis 0."""

import copy
import math

import numpy as np

from .matlab_compat import colon, polyfit, polyval, round_half_away, std
from .nlinfit import nlinfit

# Options passed to nlinfit by op_alignAverages (FID-A passes none -> MATLAB statset defaults)
NLINFIT_OPTIONS = {}


class FidA:
    """Minimal FID-A data structure (attribute names as in FID-A)."""

    def __init__(self, **kw):
        self.__dict__.update(kw)

    def copy(self):
        return copy.deepcopy(self)


def fft_t(x):
    return np.fft.fftshift(np.fft.ifft(x, axis=0), axes=0)


def matlab_squeeze(a):
    """MATLAB squeeze keeps at least 2 dims: 1x1xP -> P x 1, NxP stays NxP."""
    s = [d for d in a.shape if d != 1]
    if len(s) == 0:
        return a.reshape(1, 1)
    if len(s) == 1:
        return a.reshape(s[0], 1)
    return a.reshape(s)


def sum_rows_sequential(m):
    """sum(m) over dim 1, accumulated row after row (column-wise loop as in MATLAB)."""
    acc = m[0].copy()
    for k in range(1, m.shape[0]):
        acc = acc + m[k]
    return acc


def sum_cols_sequential(m):
    """sum(m, 2), accumulated column after column."""
    acc = m[:, 0].copy()
    for k in range(1, m.shape[1]):
        acc = acc + m[:, k]
    return acc


def convert_study_job0(study, isis_on, use_job0=True):
    """convertNicoStudyFidAformat_isison/isisoff[_job0]: odd (on) or even (off) acquisitions, group-delay
    shift, FID-A fields."""
    src = study['datajob0'] if use_job0 else study['data']
    fids = matlab_squeeze(np.asarray(src['real'])) + 1j * matlab_squeeze(np.asarray(src['imag']))
    fids = fids[0::2, :] if isis_on else fids[1::2, :]
    grpdly = int(round_half_away(float(np.ravel(study['params']['grpdly'])[0]))) + 1
    npts = int(float(np.ravel(study['np'])[0]) / 2)
    fids = np.concatenate([fids[:, grpdly - 1:], np.zeros((fids.shape[0], grpdly - 1))], axis=1)
    specs = np.fft.fftshift(np.fft.fft(fids, axis=1), axes=1)
    fids = fids.T.copy()
    specs = specs.T.copy()
    sw = round_half_away(float(np.ravel(study['spectralwidth'])[0]))
    dwelltime = 1 / sw
    resfreq = float(np.ravel(study['resfreq'])[0])
    ppm_ref = float(np.ravel(study['ppm_ref'])[0])
    fmax = sw / 2
    f = colon(fmax, -2 * fmax / (npts - 1), -fmax)
    ppm = f / resfreq + 4.7 - ppm_ref
    return FidA(
        fids=fids, specs=specs, spectralwidth=sw, dwelltime=dwelltime,
        t=colon(0, dwelltime, (npts - 1) * dwelltime),
        sz=[fids.shape[0], fids.shape[1], 1, 1], averages=fids.shape[1], rawAverages=fids.shape[1],
        subspecs=1, rawSubspecs=1, txfrq=resfreq, Bo=resfreq / 42.576, n=npts,
        dims=dict(t=1, averages=2, coils=0, subSpecs=0, extras=0), ppm=ppm,
        flags=dict(writtentostruct=1, gotparams=1, filtered=0, zeropadded=0, freqcorrected=0,
                   phasecorrected=0, averaged=0, addedrcvrs=1, Subtracted=1, Writtentotext=0,
                   Downsampled=0, avgNormalized=0, isISIS=0))


def op_freqrange(inp, ppmmin, ppmmax):
    fullspecs = fft_t(inp.fids)
    mask = (inp.ppm > ppmmin) & (inp.ppm < ppmmax)
    specs = fullspecs[mask]
    if specs.shape[0] % 2 == 0:
        fids = np.fft.fft(np.fft.fftshift(specs, axes=0), axis=0)
    else:
        fids = np.fft.fft(np.roll(np.fft.fftshift(specs, axes=0), 1, axis=0), axis=0)
    ppm = inp.ppm[mask]
    dppm = abs(ppm[1] - ppm[0])
    ppmrange = abs(ppm[-1] - ppm[0]) + dppm
    sw = ppmrange * inp.Bo * 42.577
    dw = 1 / sw
    out = inp.copy()
    out.fids, out.specs, out.sz, out.ppm = fids, specs, list(fids.shape), ppm
    out.t = colon(0, dw, (fids.shape[0] - 1) * dw)
    out.spectralwidth, out.dwelltime = sw, dw
    out.flags = dict(inp.flags, writtentostruct=1, freqranged=1)
    return out


def op_averaging(inp):
    if inp.flags['averaged'] or inp.averages < 2:
        return inp
    fids = sum_cols_sequential(inp.fids) / inp.sz[1]
    out = inp.copy()
    out.fids, out.specs, out.sz = fids, fft_t(fids), [fids.shape[0], 1]
    out.dims = dict(t=1, coils=0, averages=0, subSpecs=0, extras=0)
    out.averages = 1
    out.flags = dict(inp.flags, writtentostruct=1, averaged=1)
    return out


def op_median(inp):
    if inp.flags['averaged'] or inp.dims['averages'] == 0 or inp.averages < 2:
        raise ValueError('ERROR:  Averaging has already been performed!  Aborting!')
    fids = np.median(inp.fids.real, axis=1) + 1j * np.median(inp.fids.imag, axis=1)
    out = inp.copy()
    out.fids, out.specs, out.sz = fids, fft_t(fids), [fids.shape[0], 1]
    out.dims = dict(t=1, coils=0, averages=0, subSpecs=0, extras=0)
    out.averages = 1
    out.flags = dict(inp.flags, writtentostruct=1, averaged=1)
    return out


def op_filter(inp, lb):
    if lb == 0:
        return inp
    t2 = 1 / (math.pi * lb)
    lor = np.exp(-inp.t / t2)
    fids = inp.fids * lor[:, None]
    out = inp.copy()
    out.fids, out.specs = fids, fft_t(fids)
    out.flags = dict(inp.flags, writtentostruct=1, filtered=1)
    return out


def addphase(specs, added_phase):
    return specs * np.exp(1j * (added_phase * math.pi / 180))


def _freq_phase_shift(pars, x, dwelltime):
    f, p = pars[0], pars[1]
    t = colon(0, dwelltime, (x.size - 1) * dwelltime)
    return addphase(x * np.exp(1j * (t * f * 2 * math.pi)), p)


def op_align_averages_fd_jm_conj(inp, minppm, maxppm, tmax, med, fit_info=None):
    """op_alignAverages_fd_jm_conj with med='y' (align to the mean of the averages), the only mode used.
    Each fit starts from the previous average's result, as in FID-A."""
    if med not in ('y', 'Y'):
        raise NotImplementedError("only med='y' is used by the dSPECIAL pipeline")
    if not inp.flags['addedrcvrs']:
        raise ValueError('combine receivers first')
    pars_fit = np.zeros(2)
    n_av = inp.sz[1]
    fs = np.zeros((n_av, 1))
    phs = np.zeros((n_av, 1))
    fids = np.zeros((inp.sz[0], n_av), dtype=complex)
    base = op_freqrange(op_averaging(inp), minppm, maxppm)
    tmask = (base.t >= 0) & (base.t < tmax)
    bf = base.fids[tmask]
    base_y = np.concatenate([bf.real, bf.imag])
    datarange = op_freqrange(inp, minppm, maxppm)   # identical on every loop pass in FID-A, computed once
    dmask = (datarange.t >= 0) & (datarange.t < tmax)
    dwr = datarange.dwelltime

    def model(pars, x):
        s = _freq_phase_shift(pars, x, dwr)
        return np.concatenate([s.real, s.imag])

    for n in range(n_av):
        start = datarange.fids[dmask, n]
        info = {} if fit_info is not None else None
        pars_fit = nlinfit(start, base_y, model, pars_fit, info=info, **NLINFIT_OPTIONS)
        if fit_info is not None:
            fit_info.append(info)
        fids[:, n] = _freq_phase_shift(pars_fit, inp.fids[:, n], inp.dwelltime)
        fs[n, 0] = pars_fit[0]
        phs[n, 0] = pars_fit[1]
    fids = np.conj(fids)
    out = inp.copy()
    out.fids, out.specs = fids, fft_t(fids)
    out.flags = dict(inp.flags, writtentostruct=1, freqcorrected=1)
    return out, fs, phs


def op_align_averages_phase_ml(inp, minppm, maxppm, tmax, med='y', fit_info=None):
    """Phase-only alternative to op_align_averages_fd_jm_conj (not part of FID-A): frequency fixed at 0,
    maximum-likelihood zero-order phase per average, phi_n = angle(sum conj(shot_n) * ref) over the same
    frequency window and t < tmax. The reference (mean of the averages) is re-estimated once from the
    phase-aligned averages because phase scatter attenuates the plain mean; its global phase stays that of the
    plain mean, as with FID-A. Same output convention (conjugated fids, fs and phs in Hz and degrees; fs = 0).
    `med` is accepted for call compatibility and ignored. Rationale and validation:
    data_analysis/dmrs_combine_shots_first/COMBINATION_STRATEGIES.md."""
    if not inp.flags['addedrcvrs']:
        raise ValueError('combine receivers first')
    dr = op_freqrange(inp, minppm, maxppm)
    W = dr.fids[(dr.t >= 0) & (dr.t < tmax)]
    ref = W.mean(1)
    phi = np.angle(W.conj().T @ ref)
    ref = (W * np.exp(1j * phi)[None, :]).mean(1)
    phi = np.angle(W.conj().T @ ref)
    if fit_info is not None:
        fit_info.extend({'method': 'phase_ml'} for _ in range(phi.size))
    fids = np.conj(inp.fids * np.exp(1j * phi)[None, :])
    out = inp.copy()
    out.fids, out.specs = fids, fft_t(fids)
    out.flags = dict(inp.flags, writtentostruct=1, freqcorrected=1)
    n = phi.size
    return out, np.zeros((n, 1)), np.rad2deg(phi).reshape(n, 1)


def op_rmbadaverages_jm(inp, nsd=3, domain='t'):
    if inp.flags['averaged']:
        raise ValueError('ERROR:  Averaging has already been performed!  Aborting!')
    if not inp.flags['addedrcvrs']:
        raise ValueError('ERROR:  Receivers should be combined first!  Aborting!')
    n_av = inp.sz[1]
    if domain in ('t', 'T'):
        infilt = inp
        trange = (infilt.t >= 0) & (infilt.t <= 0.4)
    elif domain in ('f', 'F'):
        infilt = op_filter(inp, 10)
    inavg = op_median(infilt)
    metric = np.zeros((n_av, 1))
    for n in range(n_av):
        if domain in ('t', 'T'):
            metric[n, 0] = np.sum((infilt.fids[trange, n].real - inavg.fids[trange].real) ** 2)
        else:
            metric[n, 0] = np.sum((infilt.specs[:, n].real - inavg.specs.real) ** 2)
    avg = np.mean(metric, axis=0)
    stdev = std(metric)
    zmetric = (metric - avg) / stdev
    x = np.arange(1, n_av + 1, dtype=float)
    with np.errstate(invalid='ignore'):
        P = polyfit(x, zmetric[:, 0], 2)
        mask = zmetric[:, 0] > (polyval(P, x) + nsd)
    bad = np.flatnonzero(mask) + 1           # 1-based, as MATLAB find
    good = np.flatnonzero(~mask)
    fids = np.conj(inp.fids[:, good])
    out = inp.copy()
    out.fids, out.specs, out.sz = fids, fft_t(fids), list(fids.shape)
    out.averages = len(good) * inp.rawSubspecs
    out.flags = dict(inp.flags, writtentostruct=1)
    return out, metric, bad.reshape(-1, 1).astype(float)
