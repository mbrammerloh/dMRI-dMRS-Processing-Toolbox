"""Load MATLAB `study` .mat files as nested dicts and compare two of them field by field."""

import numpy as np
from scipy.io import loadmat
from scipy.io.matlab import mat_struct


def _conv(x):
    if isinstance(x, mat_struct):
        return {k: _conv(getattr(x, k)) for k in x._fieldnames}
    if isinstance(x, np.ndarray) and x.dtype == object:
        if x.size == 1:
            return _conv(x.item())
        return [_conv(v) for v in x.ravel(order='F')]
    if isinstance(x, np.ndarray) and x.dtype.kind == 'U':
        return ''.join(x.ravel()) if x.size else ''
    if isinstance(x, str):
        return x
    return np.asarray(x)


def load_study(path, var='study'):
    m = loadmat(path, squeeze_me=False, struct_as_record=False, chars_as_strings=True)
    return _conv(m[var])


def _squeeze_num(a):
    a = np.asarray(a)
    if a.dtype.kind in 'biuf' or a.dtype.kind == 'c':
        return np.asarray(a, dtype=complex if a.dtype.kind == 'c' else float)
    return a


def compare_studies(ref, new, path='study', skip=()):
    """List of dicts {field, status, max_abs, max_rel, ref_shape, new_shape}; status in
    'exact', 'close', 'differs', 'missing', 'extra', 'shape'. max_rel is relative to max |ref|."""
    out = []
    if isinstance(ref, dict) or isinstance(new, dict):
        if not (isinstance(ref, dict) and isinstance(new, dict)):
            return [dict(field=path, status='type')]
        for k in ref:
            if f'{path}.{k}' in skip:
                continue
            if k not in new:
                out.append(dict(field=f'{path}.{k}', status='missing'))
            else:
                out += compare_studies(ref[k], new[k], f'{path}.{k}', skip)
        for k in new:
            if k not in ref and f'{path}.{k}' not in skip:
                out.append(dict(field=f'{path}.{k}', status='extra'))
        return out
    if isinstance(ref, (str, list)) or isinstance(new, (str, list)):
        return [dict(field=path, status='exact' if ref == new else 'differs', ref=ref, new=new)]
    a, b = _squeeze_num(ref), _squeeze_num(new)
    if a.size == 0 and b.size == 0:
        return [dict(field=path, status='exact')]
    if a.shape != b.shape:
        if a.size == b.size:
            b = b.reshape(a.shape)
            shape_note = f'shape {a.shape} vs {np.asarray(new).shape}'
        else:
            return [dict(field=path, status='shape', ref_shape=a.shape, new_shape=b.shape)]
    else:
        shape_note = ''
    if a.dtype.kind in 'fc':
        both_nan = np.isnan(a) & np.isnan(b)
        diff = np.where(both_nan, 0, np.abs(a - b))
        max_abs = float(np.max(diff)) if diff.size else 0.0
        scale = float(np.nanmax(np.abs(a))) if a.size else 0.0
        max_rel = max_abs / scale if scale > 0 else max_abs
        exact = bool(np.all((a == b) | both_nan))
    else:
        exact = bool(np.array_equal(a, b))
        max_abs = max_rel = 0.0 if exact else float('inf')
    status = 'exact' if exact else 'differs'
    return [dict(field=path, status=status, max_abs=max_abs, max_rel=max_rel, note=shape_note)]


def summarize(rows, only_bad=False):
    lines = []
    for r in rows:
        if only_bad and r['status'] == 'exact':
            continue
        extra = ''
        if 'max_abs' in r:
            extra = f" max_abs={r['max_abs']:.3g} max_rel={r['max_rel']:.3g} {r.get('note', '')}"
        elif r['status'] == 'differs':
            extra = f" ref={r.get('ref')!r} new={r.get('new')!r}"
        lines.append(f"{r['field']}: {r['status']}{extra}")
    return '\n'.join(lines)
