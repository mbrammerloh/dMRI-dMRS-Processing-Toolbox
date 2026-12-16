"""MATLAB `nlinfit` (Statistics Toolbox) for the case used by FID-A: real response, no weights, no robust
fitting, default statset('nlinfit') options. Re-implemented from the documented algorithm (LMfit +
statjacobian); the MATLAB source is not available in the Runtime."""

import numpy as np

from .matlab_compat import EPS, mldivide_tall

# MaxIter=200: determined against the compiled R2025a app. On 20250630 E50 (b=30000) one alignment fit needs
# 229 LM iterations to converge; MATLAB's result matches this port to 4e-7 Hz with MaxIter=200 and is off by
# 3e-3 Hz with 199 or 201 (and by 6e-2 Hz without a cap). The documented default of older releases is 100.
DEFAULTS = dict(TolX=1e-8, TolFun=1e-8, MaxIter=200, DerivStep=EPS ** (1 / 3))


def _jacobian(model, beta, X, y0, step):
    p = beta.size
    J = np.empty((y0.size, p))
    delta = np.zeros(p)
    for i in range(p):
        if beta[i] == 0:
            nb = np.linalg.norm(beta)
            delta[i] = step * (nb + (nb == 0))
        else:
            delta[i] = step * beta[i]
        yplus = model(beta + delta, X)
        J[:, i] = (yplus - y0) / delta[i]
        delta[i] = 0
    return J


def nlinfit(X, y, model, beta0, TolX=DEFAULTS['TolX'], TolFun=DEFAULTS['TolFun'],
            MaxIter=DEFAULTS['MaxIter'], DerivStep=DEFAULTS['DerivStep'], info=None):
    """Levenberg-Marquardt as in MATLAB's nlinfit/LMfit. Returns beta. If `info` is a dict, the number of
    iterations and the stop cause are written to it."""
    y = np.asarray(y, dtype=float).ravel()
    beta = np.array(beta0, dtype=float).ravel()
    lam = 0.01
    sqrteps = np.sqrt(EPS)
    p = beta.size
    yfit = model(beta, X)
    r = y - yfit
    nans = np.isnan(r)
    if nans.any():
        raise NotImplementedError('NaN residuals are not handled (FID-A never produces them)')
    sse = r @ r
    zerosp = np.zeros(p)
    it = 0
    cause = ''
    break_out = False
    while it < MaxIter:
        it += 1
        beta_old = beta.copy()
        sse_old = sse
        J = _jacobian(model, beta, X, yfit, DerivStep)
        diag_jtj = np.sum(np.abs(J) ** 2, axis=0)
        if not np.all(np.isfinite(diag_jtj)):
            raise FloatingPointError('nlinfit: model returned non-finite values')
        rplus = np.concatenate([r, zerosp])
        step = mldivide_tall(np.vstack([J, np.diag(np.sqrt(lam * diag_jtj))]), rplus)
        beta = beta + step
        yfit = model(beta, X)
        r = y - yfit
        sse = r @ r
        if sse < sse_old:
            lam = max(0.1 * lam, EPS)
        else:
            while sse > sse_old:
                lam = 10 * lam
                if lam > 1e16:
                    break_out = True
                    break
                step = mldivide_tall(np.vstack([J, np.diag(np.sqrt(lam * np.sum(J ** 2, axis=0)))]), rplus)
                beta = beta_old + step
                yfit = model(beta, X)
                r = y - yfit
                sse = r @ r
        if np.linalg.norm(step) < TolX * (sqrteps + np.linalg.norm(beta)):
            cause = 'tolx'
            break
        elif abs(sse - sse_old) <= TolFun * sse:
            cause = 'tolfun'
            break
        elif break_out:
            cause = 'stall'
            break
    if it >= MaxIter:
        cause = 'maxiter'
    if info is not None:
        info.update(iterations=it, cause=cause, sse=sse, lam=lam)
    return beta
