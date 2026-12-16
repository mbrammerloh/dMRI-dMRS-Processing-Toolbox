"""Adversarial Bruker scans derived from real HC scans, for testing the port against the compiled app where it is
fragile: large frequency drifts and phase jumps (nlinfit far from its start value, warm-start chain), outliers near
the rejection threshold, very few repetitions (quadratic polyfit on 2-4 points) and a 2-coil 'mouse' layout.

The raw HC data are only read. Synthetic studies are written to
<HC>/20250630/derivatives/matlab_reference_6838f04/synthetic/raw/20250630_094336_synthetic/<scan>/.
"""

import re
import shutil
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from hc_data import HC_ROOT, REF_TAG, hc_scans

SYN_ROOT = HC_ROOT / '20250630' / 'derivatives' / REF_TAG / 'synthetic'
SYN_STUDY = SYN_ROOT / 'raw' / '20250630_094336_synthetic'


@dataclass(frozen=True)
class Case:
    scan_id: int
    source: int        # 20250630 scan it is derived from
    kind: str
    coil_type: str = 'rat'
    tm: int = 41

    session = 'synthetic'

    @property
    def ref_dir(self):
        return SYN_ROOT / 'scans' / str(self.scan_id)

    @property
    def raw_link(self):
        return SYN_STUDY

    @property
    def name(self):
        return f'syn{self.scan_id}_{self.kind}_from_E{self.source}'


CASES = [
    Case(101, 52, 'drift'),          # b=50, high SNR
    Case(102, 50, 'drift'),          # b=30000, low SNR
    Case(103, 52, 'outliers'),
    Case(104, 52, 'nr8'),
    Case(105, 52, 'nr4'),
    Case(106, 52, 'mouse2coil', coil_type='mouse'),
]


def _source_dir(scan_id):
    s = next(x for x in hc_scans(['20250630']) if x.scan_id == scan_id)
    return Path(s.raw_link) / str(scan_id)


def _method_value(text, key):
    return re.search(r'##\$' + re.escape(key) + r'=(\S+)', text).group(1)


def _array_block(text, key):
    m = re.search(r'(##\$' + re.escape(key) + r'=\( (\d+) \)\n)([^#]*)', text)
    return m


def build(case, force=False):
    out = SYN_STUDY / str(case.scan_id)
    if out.exists() and not force:
        return out
    if out.exists():
        shutil.rmtree(out)
    src = _source_dir(case.source)
    out.mkdir(parents=True)
    (out / 'pdata' / '1').mkdir(parents=True)
    for f in ('acqp', 'method'):
        shutil.copy2(src / f, out / f)
    shutil.copy2(src / 'pdata' / '1' / 'fid_refscan.64', out / 'pdata' / '1' / 'fid_refscan.64')
    method = (out / 'method').read_text(encoding='latin-1')
    nrep = int(_method_value(method, 'PVM_NRepetitions'))
    nav = int(_method_value(method, 'PVM_NAverages'))
    ncoil = int(_array_block(method, 'PVM_EncChanScaling').group(2))
    job = np.fromfile(src / 'rawdata.job0', dtype='<i4')
    fid = np.fromfile(src / 'fid', dtype='<i4')
    nb = job.size // (2 * nav * nrep * ncoil)
    J = job.reshape(nav * nrep, ncoil, nb, 2).astype(float)
    F = fid.reshape(nrep, nb, 2).astype(float)
    rng = np.random.default_rng(case.scan_id)
    sw = float(re.search(r'##\$PVM_SpecSWH=\( 1 \)\n(\S+)', method).group(1))
    t = np.arange(nb) / sw

    if case.kind == 'drift':
        n = J.shape[0]
        f_hz = np.linspace(-20, 20, n)
        ph = np.deg2rad(np.repeat(rng.uniform(-90, 90, n // 10 + 1), 10)[:n])
        z = J[..., 0] + 1j * J[..., 1]
        z = z * np.exp(1j * (2 * np.pi * f_hz[:, None, None] * t[None, None, :] + ph[:, None, None]))
        J[..., 0], J[..., 1] = z.real, z.imag
    elif case.kind == 'outliers':
        n = J.shape[0]
        J[10] *= 3.0                     # on (even 0-based -> odd 1-based acquisition)
        J[24] *= 3.0
        J[31] += rng.normal(0, np.std(J[31]) * 2.0, J[31].shape)       # off
        J[45] *= 1.35                    # moderate, near the 1.5-SD threshold
        J[n - 2] *= 2.0                  # last pair
    elif case.kind in ('nr8', 'nr4'):
        keep = int(case.kind[2:])
        J = J[:keep * nav]
        F = F[:keep]
        method = re.sub(r'##\$PVM_NRepetitions=\d+', f'##$PVM_NRepetitions={keep}', method)
    elif case.kind == 'mouse2coil':
        J = J[:, :2]
        for key in ('PVM_ArrayPhase', 'PVM_EncChanScaling'):
            m = _array_block(method, key)
            vals = m.group(3).split()[:2]
            method = method.replace(m.group(0), f'##${key}=( 2 )\n' + ' '.join(vals) + '\n')
    else:
        raise ValueError(case.kind)
    if np.abs(J).max() >= 2 ** 31:
        raise OverflowError('synthetic job0 exceeds int32')
    np.rint(J).astype('<i4').tofile(out / 'rawdata.job0')
    np.rint(F).astype('<i4').tofile(out / 'fid')
    (out / 'method').write_text(method, encoding='latin-1')
    return out


def build_all(force=False):
    return [build(c, force) for c in CASES]
