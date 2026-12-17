"""Shot-combination strategies for the separate ON/OFF dSPECIAL pipeline (exploration; see README.md,
section "Combination strategies").

Every strategy keeps the structure of the compiled app (ON and OFF aligned separately, outliers per series, pair
dropped if ON or OFF is bad, kept pairs summed) and changes only the per-shot alignment and/or the outlier rule:

  separate       current FID-A alignment (nlinfit f + phase, 0.5-4.3 ppm, mean reference, 10 Hz LB), 1.5 SD
  mrs4brain_pub  published MRS4Brain / Mosso 2023 setting: nlinfit f + phase on the NAA peak (2.01 +- 0.1 ppm),
                 median reference, 12 Hz LB
  phase_ml       f = 0; closed-form ML phase per shot, phi_k = angle(<shot_k, ref>) over the current window,
                 reference re-estimated once from the phase-aligned shots
  block_freq     f on sums of 8 consecutive shots (Near 2021: groups of 4-8; phase-invariant ML, grid +-20 Hz),
                 3 passes with the reference rebuilt from the corrected shots, then phase_ml per shot
  inner_phase    per-shot linear fit s_k = alpha_k I + beta_k O on the localized (I = (ON+OFF)/2) and cancelling
                 (O = (ON-OFF)/2) mean spectra; the phase of alpha_k (localized signal) is applied
  phase_ml_mad   phase_ml + robust outlier rule (modified z of the FID-A metric > 3.5) instead of 1.5 SD

Single ISIS shots are dominated by signal that cancels in ON+OFF (12x the localized energy at b = 0.05, 2.4x at
b = 30 in 0.5-4.3 ppm), so a common per-shot phase mostly tracks that signal; inner_phase tests the alternative.
"""

import math

import numpy as np

from dmri_dmrs_toolbox.dmrs.preproc import fida
from dmri_dmrs_toolbox.dmrs.preproc.matlab_compat import colon
from dmri_dmrs_toolbox.dmrs.preproc.nlinfit import nlinfit
from dmri_dmrs_toolbox.dmrs.preproc.preprocess import LB_ALL, OUTLIER_NSD, _lb

WIN = (4.7 + 0.5, 4.7 + 4.3)          # current window; FID-A's ppm axis is mirrored: true ppm = 9.4 - axis
NAA_WIN = (9.4 - 2.11, 9.4 - 1.91)    # NAA 2.01 +- 0.1 ppm
TMAX = 0.5                            # s, as in the app
MAD_Z = 3.5                           # Iglewicz-Hoaglin modified-z outlier threshold

STRATEGIES = {
    'separate': None,
    'mrs4brain_pub': dict(align='nlinfit', window=NAA_WIN, ref='median', lb_extra=2.0, outliers='sd'),
    'phase_ml': dict(align='phase', window=WIN, outliers='sd'),
    'block_freq': dict(align='phase', window=WIN, block=8, outliers='sd'),
    'inner_phase': dict(align='inner', window=WIN, outliers='sd'),
    'phase_ml_mad': dict(align='phase', window=WIN, outliers='mad'),
}


def _lb_factor(x, hz):
    tt = colon(0, x.dwelltime, x.dwelltime * (x.n - 1))
    return np.exp(-tt * math.pi * hz)


def _windowed(x, window, lb_extra=0.0):
    """Shots restricted to `window` (FID-A op_freqrange) and t < TMAX; returns (fids [t x shots], t, x used)."""
    y = _lb(x, _lb_factor(x, lb_extra)) if lb_extra else x
    dr = fida.op_freqrange(y, *window)
    m = (dr.t >= 0) & (dr.t < TMAX)
    return dr.fids[m], dr.t[m], y


def _ml_phase(W, ref):
    """ML phase (rad) per column of W that rotates it onto ref: angle(sum conj(shot) * ref)."""
    return np.angle(W.conj().T @ ref)


def _nlinfit_fp(shot, ref, t, start):
    """FID-A model: shot * exp(i 2 pi f t) * exp(i ph[deg]) fitted to ref (real and imaginary stacked)."""
    y = np.concatenate([ref.real, ref.imag])

    def model(p, z):
        s = z * np.exp(1j * 2 * math.pi * p[0] * t) * np.exp(1j * math.radians(p[1]))
        return np.concatenate([s.real, s.imag])
    return nlinfit(shot, y, model, start, **fida.NLINFIT_OPTIONS)


def estimate(x, cfg, partner=None):
    """Per-shot corrections (f in Hz, phase in degrees) for series x (10 Hz LB applied, as in preprocess)."""
    W, t, y = _windowed(x, cfg['window'], cfg.get('lb_extra', 0.0))
    n = W.shape[1]
    f, ph = np.zeros(n), np.zeros(n)
    if cfg['align'] == 'nlinfit':
        base = fida.op_median(y) if cfg.get('ref') == 'median' else fida.op_averaging(y)
        rd = fida.op_freqrange(base, *cfg['window'])
        ref = rd.fids[(rd.t >= 0) & (rd.t < TMAX)]
        p = np.zeros(2)
        for k in range(n):                                 # warm start from the previous shot, as FID-A
            p = _nlinfit_fp(W[:, k], ref, t, p)
            f[k], ph[k] = p
        return f, ph
    if cfg['align'] == 'inner':
        # templates from phase-aligned means: I and O are identifiable only if the cancelling part has the same
        # amplitude in the ON and OFF means (ISIS); unaligned means are attenuated by different random factors
        Wp, _, _ = _windowed(partner, cfg['window'])
        m_this = (W * np.exp(1j * _phase_pass(W))[None, :]).mean(1)
        m_part = (Wp * np.exp(1j * _phase_pass(Wp))[None, :]).mean(1)
        X = np.c_[(m_this + m_part) / 2, (m_this - m_part) / 2]
        coef = np.linalg.lstsq(X, W, rcond=None)[0]
        return f, np.rad2deg(-np.angle(coef[0]))
    if cfg.get('block'):
        # the mean of shots at different frequencies is a broadened reference that pulls every fit towards 0, so
        # iterate: phase-align, fit f on block sums, rebuild the reference from the corrected shots
        B = cfg['block']
        for _ in range(3):
            Wf = W * np.exp(1j * 2 * math.pi * t[:, None] * f[None, :])
            Wp = Wf * np.exp(1j * _phase_pass(Wf))[None, :]
            ref = Wp.mean(1)
            for s in range(0, n, B):
                f[s:s + B] += _ml_freq(Wp[:, s:s + B].sum(1), ref, t)
        W = W * np.exp(1j * 2 * math.pi * t[:, None] * f[None, :])
    return f, np.rad2deg(_phase_pass(W))


FGRID = np.arange(-20, 20.001, 0.05)   # Hz


def _ml_freq(s, ref, t):
    """Phase-invariant ML frequency: argmax_f |<ref, s exp(i 2 pi f t)>| on FGRID, parabolic refinement."""
    c = np.abs(np.exp(1j * 2 * math.pi * np.outer(FGRID, t)) @ (s * np.conj(ref)))
    i = int(np.clip(np.argmax(c), 1, FGRID.size - 2))
    den = c[i - 1] - 2 * c[i] + c[i + 1]
    return FGRID[i] + (0.5 * (c[i - 1] - c[i + 1]) / den * (FGRID[1] - FGRID[0]) if den < 0 else 0.0)


def _phase_pass(W):
    """ML phases with a reference re-estimated once from the phase-aligned shots (the plain mean is attenuated by
    phase scatter); the global phase stays that of the plain mean, as with FID-A."""
    ref = W.mean(1)
    phi = _ml_phase(W, ref)
    ref = (W * np.exp(1j * phi)[None, :]).mean(1)
    return _ml_phase(W, ref)


def apply(x, f, ph):
    """Corrected shots in the output convention of op_align_averages_fd_jm_conj (conjugated)."""
    t = colon(0, x.dwelltime, (x.fids.shape[0] - 1) * x.dwelltime)
    fids = x.fids * np.exp(1j * 2 * math.pi * t[:, None] * f[None, :]) * np.exp(1j * np.deg2rad(ph))[None, :]
    out = x.copy()
    out.fids = np.conj(fids)
    out.specs = fida.fft_t(out.fids)
    out.flags = dict(x.flags, writtentostruct=1, freqcorrected=1)
    return out, f.reshape(-1, 1), ph.reshape(-1, 1)


def rmbad_mad(inp, nsd=None, domain='f'):
    """op_rmbadaverages_jm (frequency domain, same metric) with a robust threshold: modified z > MAD_Z."""
    infilt = fida.op_filter(inp, 10)
    inavg = fida.op_median(infilt)
    metric = np.sum((infilt.specs.real - inavg.specs.real[:, None]) ** 2, axis=0)
    med = np.median(metric)
    mad = np.median(np.abs(metric - med))
    mask = 0.6745 * (metric - med) / mad > MAD_Z if mad > 0 else np.zeros(metric.size, bool)
    good = np.flatnonzero(~mask)
    fids = np.conj(inp.fids[:, good])
    out = inp.copy()
    out.fids, out.specs, out.sz = fids, fida.fft_t(fids), list(fids.shape)
    out.averages = len(good) * inp.rawSubspecs
    out.flags = dict(inp.flags, writtentostruct=1)
    return out, metric.reshape(-1, 1), (np.flatnonzero(mask) + 1).reshape(-1, 1).astype(float)


def combine(a, b, name):
    """Stage b of preprocess (separate branch) with strategy `name` on raw ON/OFF series a, b.
    Returns (summed kept pairs in the raw orientation, as preprocess saves them; number of kept pairs; diagnostics)."""
    lb_on, lb_off = _lb_factor(a, LB_ALL), _lb_factor(a, -LB_ALL)
    if name == 'none':
        return (a.fids + b.fids).sum(1), a.fids.shape[1], {}
    alb, blb = _lb(a, lb_on), _lb(b, lb_on)
    cfg = STRATEGIES[name]
    if cfg is None:
        a1, fsa, pha = fida.op_align_averages_fd_jm_conj(alb, *WIN, TMAX, 'y')
        b1, fsb, phb = fida.op_align_averages_fd_jm_conj(blb, *WIN, TMAX, 'y')
    else:
        a1, fsa, pha = apply(alb, *estimate(alb, cfg, blb))
        b1, fsb, phb = apply(blb, *estimate(blb, cfg, alb))
    a1, b1 = _lb(a1, lb_off), _lb(b1, lb_off)
    rmbad = rmbad_mad if cfg is not None and cfg['outliers'] == 'mad' else fida.op_rmbadaverages_jm
    bad = set()
    for x in (a1, b1):
        bad |= set(rmbad(x, OUTLIER_NSD, 'f')[2].ravel().astype(int))
    keep = [k for k in range(a1.fids.shape[1]) if (k + 1) not in bad]
    return (np.conj(a1.fids[:, keep] + b1.fids[:, keep]).sum(1), len(keep),
            dict(fsa=fsa.ravel(), fsb=fsb.ravel(), pha=pha.ravel(), phb=phb.ravel()))


class Patch:
    """Monkeypatches preprocess.py for strategy `name` (separate branch). preprocess converts ON then OFF, then
    aligns ON then OFF; the converted raw series are cached so that inner_phase sees the partner series."""

    def __init__(self, P, name):
        self.P, self.cfg = P, STRATEGIES[name]
        self.saved = (P.convert_study_job0, P.op_align_averages_fd_jm_conj, P.op_rmbadaverages_jm)
        self.raw = []

    def _convert(self, study, isis_on, use_job0=True):
        x = self.saved[0](study, isis_on, use_job0)
        if isis_on:
            self.raw = []
        self.raw.append(x)
        return x

    def _align(self, inp, minppm, maxppm, tmax, med, fit_info=None):
        k = self._calls % 2
        self._calls += 1
        partner = _lb(self.raw[1 - k], _lb_factor(self.raw[1 - k], LB_ALL))
        return apply(inp, *estimate(inp, self.cfg, partner))

    def __enter__(self):
        self._calls = 0
        if self.cfg is not None:
            self.P.convert_study_job0, self.P.op_align_averages_fd_jm_conj = self._convert, self._align
            if self.cfg['outliers'] == 'mad':
                self.P.op_rmbadaverages_jm = rmbad_mad
        return self

    def __exit__(self, *exc):
        self.P.convert_study_job0, self.P.op_align_averages_fd_jm_conj, self.P.op_rmbadaverages_jm = self.saved
