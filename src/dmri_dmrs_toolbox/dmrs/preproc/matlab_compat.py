"""Small re-implementations of MATLAB built-ins whose exact semantics matter for reproducing the compiled
MRS4Brain/FID-A app bit for bit (or as close as two different FFT/LAPACK libraries allow)."""

import math
import re

import numpy as np
from scipy.linalg import lapack

EPS = np.finfo(float).eps


def colon(a, d, b):
    """MATLAB a:d:b for doubles. Not np.arange: MATLAB builds the vector symmetrically from both ends and snaps
    the last element to b when it lies within 2*eps*max(|a|,|b|). This matters for t vectors and ppm masks."""
    a, d, b = float(a), float(d), float(b)
    if d == 0 or (d > 0 and a > b) or (d < 0 and a < b) or any(map(math.isnan, (a, d, b))):
        return np.zeros(0)
    tol = 2.0 * EPS * max(abs(a), abs(b))
    sig = 1.0 if d > 0 else -1.0
    if a == math.floor(a) and d == 1:
        n = math.floor(b) - a
    elif a == math.floor(a) and d == math.floor(d):
        n = math.floor((b - a) / d)
    else:
        n = round_half_away((b - a) / d)
        if sig * (a + n * d - b) > tol:
            n -= 1
    n = int(n)
    last = a + n * d
    if sig * (last - b) > -tol:
        last = b
    v = np.empty(n + 1)
    k = np.arange(0, n // 2 + 1)
    v[k] = a + k * d
    v[n - k] = last - k * d
    if n % 2 == 0:
        v[n // 2] = (a + last) / 2
    return v


def round_half_away(x):
    """MATLAB round: halves away from zero (numpy rounds halves to even)."""
    if np.ndim(x) == 0:
        return math.copysign(math.floor(abs(x) + 0.5), x)
    x = np.asarray(x, dtype=float)
    return np.sign(x) * np.floor(np.abs(x) + 0.5)


_NUM_RE = re.compile(r'^[+-]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][+-]?\d+)?$')


def str2double(s):
    """MATLAB str2double for real scalars: surrounding whitespace ignored, commas are digit-grouping separators
    and are dropped, anything else unparseable -> NaN. Lists (cell arrays) map elementwise to a 1 x n row."""
    if isinstance(s, (list, tuple)):
        return np.array([[str2double(x) for x in s]], dtype=float)
    t = s.strip().replace(',', '')
    low = t.lower().lstrip('+-')
    if low in ('inf', 'nan'):
        v = float(low)
        return -v if t.startswith('-') else v
    if not _NUM_RE.match(t):
        return float('nan')
    return float(t.replace('d', 'e').replace('D', 'e'))


def strsplit(s):
    """MATLAB strsplit(s) with the default whitespace delimiters and CollapseDelimiters=true
    (leading/trailing whitespace give empty first/last elements, as in MATLAB)."""
    return re.split(r'[ \f\n\r\t\v]+', s)


def mldivide_tall(A, b):
    """A\\b for a full-rank tall real matrix: LAPACK QR with column pivoting (dgeqp3), Q'*b (dormqr) and a
    triangular solve, which is what MATLAB's mldivide does for rectangular systems."""
    A = np.asfortranarray(A, dtype=float)
    m, n = A.shape
    qr, jpvt, tau, work, info = lapack.dgeqp3(A)   # jpvt is 1-based (raw LAPACK)
    if info != 0:
        raise np.linalg.LinAlgError(f'dgeqp3 info={info}')
    lwork = max(1, n) * 64
    cq, work, info = lapack.dormqr('L', 'T', qr, tau, np.asfortranarray(b.reshape(m, 1), dtype=float), lwork)
    if info != 0:
        raise np.linalg.LinAlgError(f'dormqr info={info}')
    R = np.triu(qr[:n, :n])
    tol = max(m, n) * EPS * abs(R[0, 0])
    rank = int(np.sum(np.abs(np.diag(R)) > tol))
    z = np.zeros(n)
    if rank > 0:
        sol, info = lapack.dtrtrs(np.asfortranarray(R[:rank, :rank]), cq[:rank, :])
        z[:rank] = sol[:, 0]
    x = np.zeros(n)
    x[jpvt - 1] = z
    return x


def polyfit(x, y, n):
    """MATLAB polyfit: Vandermonde matrix, economy QR, p = R\\(Q'*y)."""
    x = np.asarray(x, dtype=float).ravel()
    y = np.asarray(y, dtype=float).ravel()
    V = np.ones((x.size, n + 1))
    for j in range(n - 1, -1, -1):
        V[:, j] = x * V[:, j + 1]
    Q, R = np.linalg.qr(V)
    sol, info = lapack.dtrtrs(np.asfortranarray(R), (Q.T @ y).reshape(-1, 1))
    return sol[:, 0]


def polyval(p, x):
    """MATLAB polyval (Horner)."""
    x = np.asarray(x, dtype=float)
    y = np.full(x.shape, p[0], dtype=float)
    for c in p[1:]:
        y = x * y + c
    return y


def std(x):
    """MATLAB std (normalised by n-1) along the first axis."""
    return np.std(x, axis=0, ddof=1)


def sprintf_i(prec, value):
    """MATLAB '%.<prec>i' with a non-integer value: MATLAB silently switches to '%.<prec>e'."""
    if float(value) == int(value):
        return f'%.{prec}d' % int(value)
    return f'%.{prec}e' % value


def fmt_E(value, width=13, prec=5):
    """MATLAB sprintf('% <width>.<prec>E', v), including MATLAB's spelling of non-finite values."""
    v = float(value)
    if math.isnan(v):
        s = 'NaN'
    elif math.isinf(v):
        s = 'Inf' if v > 0 else '-Inf'
    else:
        return f'% {width}.{prec}E' % v
    if not s.startswith('-'):
        s = ' ' + s
    return s.rjust(width)
