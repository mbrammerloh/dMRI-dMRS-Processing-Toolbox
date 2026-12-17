"""dSPECIAL metabolite scans of all rat cohorts on DATA, for the shot-combination analysis.

  hc        HC June/July 2025 (3 rats), via the MATLAB-reference raw links (tests/dmrs_preproc/hc_data.py)
  hc_april  HC 24 Apr 2025 (1 female rat; TM 41/250/350/500, b up to 22 ms/um^2)
  ctd       CTD project (P10 and P30 sessions, CTD and control rats; minimum b 0.4 ms/um^2, TM 41/120/245)
  bdl       BDL rats, week 6 (TM 41/150/250)

A metabolite scan is a Bruker scan with Method `special*`, water suppression on (PVM_WsOnOff, which separates the
water references that also have several repetitions), rawdata.job0, and at least MIN_NREP repetitions
(MIN_NREP / 2 ON/OFF pairs; a few 4-pair test scans exist). Study folders keep their yyyyMMdd_HHmmss name, which
stage a needs. The coil type (number of receive channels) is read per scan, as the ScanLists' coil_type.
"""

import re
import sys
from dataclasses import dataclass
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tests' / 'dmrs_preproc'))
from hc_data import hc_scans  # noqa: E402

DATA = Path('/media/localadmin/DATA/data')
RAW_ROOTS = {'hc_april': DATA / 'HC' / '20250424' / 'raw_data', 'ctd': DATA / 'CTD' / 'raw_data',
             'bdl': DATA / 'BDL' / 'raw_data'}
COHORTS = ['hc', 'hc_april', 'ctd', 'bdl']
MIN_NREP = 32


@dataclass(frozen=True)
class Scan:
    cohort: str
    study: str            # Bruker study folder name
    scan_id: int
    tm: int
    bvalue: float
    nrep: int
    subject: str
    raw_link: Path        # Bruker study folder (named yyyyMMdd_HHmmss_...)
    coil: str = 'rat'     # create_study coil type: 4 receive channels = 'rat', 2 = 'mouse' (CTD Nov 2025 sessions)

    @property
    def session(self):
        return self.study[:15]                         # yyyyMMdd_HHmmss, unique per study

    @property
    def is_metab(self):
        return True                                    # filtered on construction

    @property
    def name(self):
        return f'{self.cohort}_{self.session}_E{self.scan_id}_TM{self.tm}_b{self.bvalue:g}'


def _val(text, key):
    m = re.search(r'##\$' + re.escape(key) + r'=(\S+)', text)
    return m.group(1) if m else None


def _subject(cohort, study):
    for pat in (r'Rat_(?:CTD_)?(?:[MF]_)?(?:P\d+_)?(\d{4})', r'BDL(\d+)', r'(RatFem)'):
        m = re.search(pat, study)
        if m:
            return m.group(1)
    return study[:15]


def _study_scans(cohort, study_dir):
    out = []
    for d in sorted((p for p in study_dir.iterdir() if p.name.isdigit()), key=lambda p: int(p.name)):
        method = d / 'method'
        if not method.exists() or not (d / 'rawdata.job0').exists():
            continue
        text = method.read_text(errors='replace')
        if not re.search(r'##\$Method=<User:special', text, re.IGNORECASE) or _val(text, 'PVM_WsOnOff') != 'On':
            continue
        nrep = int(_val(text, 'PVM_NRepetitions'))
        if nrep < MIN_NREP:
            continue
        coil = {'4': 'rat', '2': 'mouse'}[_val(text, 'PVM_EncNReceivers')]
        out.append(Scan(cohort, study_dir.name, int(d.name), int(float(_val(text, 'MixingTime'))),
                        float(_val(text, 'Bvalue')), nrep, _subject(cohort, study_dir.name), study_dir, coil))
    return out


def scans(cohort):
    if cohort == 'hc':
        return [Scan('hc', s.raw_link.name, s.scan_id, s.tm, s.bvalue, s.nrep, s.session, s.raw_link)
                for s in hc_scans() if s.is_metab]
    root = RAW_ROOTS[cohort]
    studies = sorted(p for p in root.iterdir() if p.is_dir() and re.match(r'\d{8}_\d{6}_', p.name))
    return [s for st in studies for s in _study_scans(cohort, st)]


def decay_scans(scan_list):
    """One scan per (session, TM, b) for diffusion decays: most repetitions, then the later scan."""
    best = {}
    for s in scan_list:
        k = (s.session, s.tm, s.bvalue)
        if k not in best or (s.nrep, s.scan_id) > (best[k].nrep, best[k].scan_id):
            best[k] = s
    return set(best.values())


if __name__ == '__main__':
    for c in COHORTS:
        sc = scans(c)
        print(f'{c}: {len(sc)} scans, {len({s.session for s in sc})} sessions, {len({s.subject for s in sc})} '
              f'subjects, TM {sorted({s.tm for s in sc})}, b {sorted({s.bvalue for s in sc})}, '
              f'pairs {min(s.nrep for s in sc) // 2}-{max(s.nrep for s in sc) // 2}, '
              f'{len(sc) - len(decay_scans(sc))} repeated (session, TM, b)')
