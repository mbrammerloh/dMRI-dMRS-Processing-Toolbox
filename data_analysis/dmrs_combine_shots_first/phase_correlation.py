"""Are the shot phases of the ON and OFF acquisition of one SPECIAL pair correlated?

Uses the per-shot phases fitted by the current alignment (fidaprocess.phsa / phsb of the 'separate' variant of
run_variants.py). Per scan: Pearson r between the ON and OFF phase deviations (from the circular mean) of the
same pair, and of unrelated shots (OFF shifted by half the series) as control.

Usage: uv run python data_analysis/dmrs_combine_shots_first/phase_correlation.py <variants dir>
"""

import re
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'tests' / 'dmrs_preproc'))
from compare import load_study  # noqa: E402
from hc_data import HC_ROOT, REF_TAG, SESSIONS  # noqa: E402


def deviation(phase_deg):
    z = np.exp(1j * np.deg2rad(np.ravel(phase_deg)))
    return np.angle(z / z.mean())


def main():
    root = Path(sys.argv[1]) / 'separate'
    res = {}
    for sess in SESSIONS:
        link = next((HC_ROOT / sess / 'derivatives' / REF_TAG / 'raw_link').iterdir())
        for d in (root / sess).iterdir():
            b = float(re.search(r'##\$Bvalue=(\S+)', (link / d.name / 'method').read_text(errors='replace')).group(1))
            fp = load_study(next((d / 'processed').glob('*.mat')))['fidaprocess']
            da, db = deviation(fp['phsa']), deviation(fp['phsb'])
            res.setdefault(b, []).append((np.corrcoef(da, db)[0, 1],
                                          np.corrcoef(da, np.roll(db, len(db) // 2))[0, 1]))
    print('| b (ms/µm²) | median r, same pair [range] | median r, unrelated shots |\n|---|---|---|')
    for b in sorted(res):
        a = np.array(res[b])
        print(f'| {b / 1000:g} | {np.median(a[:, 0]):+.2f} [{a[:, 0].min():+.2f}, {a[:, 0].max():+.2f}] | '
              f'{np.median(a[:, 1]):+.2f} |')


if __name__ == '__main__':
    main()
