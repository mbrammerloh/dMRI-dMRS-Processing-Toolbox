"""Enumerate the HC dSPECIAL scans (June/July 2025) used to validate the Python port against the compiled
MATLAB app. The scan table is built from the Bruker method files because the HC ScanLists have no
toolbox-format SPECIAL rows."""

import os
import re
from dataclasses import dataclass
from pathlib import Path

HC_ROOT = Path(os.environ.get('DMRS_HC_ROOT', '/media/localadmin/DATA/data/HC'))
SESSIONS = ['20250630', '20250704', '20250711']
REF_TAG = 'matlab_reference_6838f04'   # toolbox commit holding the compiled app used for the references
REPO_ROOT = Path(__file__).resolve().parents[2]
BASIS_DIR = REPO_ROOT / 'common' / 'mrs_basis_sets' / 'Basis_Set_dSPECIAL_differentTM'
LCM_DIR = Path(os.environ.get('DMRS_LCMODEL_DIR', os.path.expanduser('~/Software/LCModel/binaries/linux')))
MCR_ROOT = Path(os.environ.get('DMRS_MCR_ROOT', os.path.expanduser('~/Software/Matlab_runtime/R2025a')))


@dataclass(frozen=True)
class Scan:
    session: str
    scan_id: int
    tm: int
    bvalue: float
    nrep: int

    @property
    def raw_link(self):
        """Bruker study folder, via a symlink that carries the original yyyyMMdd_HHmmss study name
        (stage a takes the date from the folder name)."""
        return next((HC_ROOT / self.session / 'derivatives' / REF_TAG / 'raw_link').iterdir())

    @property
    def ref_dir(self):
        return HC_ROOT / self.session / 'derivatives' / REF_TAG / 'scans' / str(self.scan_id)

    @property
    def is_metab(self):
        return self.nrep > 1

    @property
    def name(self):
        return f'{self.session}_E{self.scan_id}_TM{self.tm}_b{self.bvalue:g}'


def _method_value(text, key):
    m = re.search(r'##\$' + re.escape(key) + r'=(\S+)', text)
    return m.group(1) if m else None


def hc_scans(sessions=SESSIONS):
    scans = []
    for session in sessions:
        link_dir = HC_ROOT / session / 'derivatives' / REF_TAG / 'raw_link'
        if not link_dir.exists():
            continue
        study = next(link_dir.iterdir())
        for d in sorted((p for p in study.iterdir() if p.name.isdigit()), key=lambda p: int(p.name)):
            method = d / 'method'
            if not method.exists() or not (d / 'rawdata.job0').exists():
                continue
            text = method.read_text(errors='replace')
            if not re.search(r'##\$Method=<User:special', text, re.IGNORECASE):
                continue
            scans.append(Scan(session, int(d.name), int(float(_method_value(text, 'MixingTime'))),
                              float(_method_value(text, 'Bvalue')), int(_method_value(text, 'PVM_NRepetitions'))))
    return scans


def basis_for_tm(tm):
    """Basis set whose TM is closest to the acquired TM (same rule as Step1_preproc)."""
    cands = []
    for f in BASIS_DIR.glob('*.BASIS'):
        m = re.search(r'TM(\d+)', f.name)
        if m:
            cands.append((int(m.group(1)), f))
    return min(cands, key=lambda x: abs(x[0] - tm))[1]
