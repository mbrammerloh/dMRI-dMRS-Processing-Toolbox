"""Ground truth for the shot-combination strategies (strategies.py), built from real data.

Truth: localized I = (ON + OFF)/2 and cancelling O = (ON - OFF)/2 spectra from the phase-aligned means of a real
scan (20250630 E52, b = 0.05, and E50, b = 30). Single ISIS shots carry I and +-O: ON_k = a_k e^{i phi_k} I +
e^{i psi_k} O + noise, OFF_k = a'_k e^{i phi'_k} I - e^{i psi'_k} O + noise, psi = phi + Delta, with the single-shot
noise of the same scan. A fraction of shots can be "corrupted" (amplitude 0.5, extra random phase). Each strategy's
sum is projected on the true pair signal 2I: amplitude ratio 1 = unbiased. Leakage = projection on the part of O
orthogonal to I (cancelling signal left in the sum).

Usage: uv run python data_analysis/dmrs_combine_shots_first/simulate_strategies.py [--seeds 5] [--workers 8]
Writes simulate_strategies.csv and simulate_strategies.md next to this script.
"""

import argparse
import math
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / 'tests' / 'dmrs_preproc'))
import strategies as S  # noqa: E402

SCENARIOS = {'b0.05': (52, 8.0), 'b30': (50, 60.0)}        # scan id, realistic per-shot phase SD (deg)
NAMES = ['separate', 'phase_ml', 'phase_ml_mad', 'block_freq', 'inner_phase', 'mrs4brain_pub', 'none']


@lru_cache(maxsize=None)
def truth(scan_id):
    """(I, O, sigma_noise, raw ON series as structure template, n_pairs) from a real scan."""
    from dmri_dmrs_toolbox.dmrs.preproc import fida
    from dmri_dmrs_toolbox.dmrs.preproc.bruker import create_study
    from dmri_dmrs_toolbox.dmrs.preproc.preprocess import _load
    from hc_data import hc_scans
    s = next(x for x in hc_scans(['20250630']) if x.scan_id == scan_id)
    with tempfile.TemporaryDirectory() as d:
        create_study(s.raw_link, Path(d), scan_id, 'rat')
        st = _load(next((Path(d) / 'raw').glob('*rawdatajob0.mat')))
    a, b = fida.convert_study_job0(st, True), fida.convert_study_job0(st, False)
    means = []
    for x in (a, b):
        xl = S._lb(x, S._lb_factor(x, S.LB_ALL))
        _, ph = S.estimate(xl, S.STRATEGIES['phase_ml'])
        means.append((x.fids * np.exp(1j * np.deg2rad(ph))[None, :]).mean(1))
    sigma = np.std(np.concatenate([a.fids[-500:], b.fids[-500:]]))   # single-shot noise (FID tail)
    return (means[0] + means[1]) / 2, (means[0] - means[1]) / 2, sigma, a, a.fids.shape[1]


def one(args):
    scen, sigma_delta, corrupt, seed = args
    scan_id, sigma_phi = SCENARIOS[scen]
    I, O, sigma, tmpl, n = truth(scan_id)
    rng = np.random.default_rng(seed)
    series = []
    for sign in (1, -1):
        phi = np.deg2rad(rng.normal(0, sigma_phi, n))
        psi = phi + np.deg2rad(rng.normal(0, sigma_delta, n))
        amp = np.ones(n)
        bad = rng.random(n) < corrupt
        amp[bad] = 0.5
        phi[bad] += rng.uniform(-math.pi, math.pi, bad.sum())
        x = tmpl.copy()
        x.fids = (amp * np.exp(1j * phi))[None, :] * I[:, None] + sign * np.exp(1j * psi)[None, :] * O[:, None] + \
            sigma / math.sqrt(2) * (rng.normal(size=(I.size, n)) + 1j * rng.normal(size=(I.size, n)))
        series.append(x)
    T = 2 * I
    m = slice(0, 1500)
    O_perp = O - np.vdot(I[m], O[m]) / np.vdot(I[m], I[m]) * I
    rows = []
    for name in NAMES:
        s, K, info = S.combine(series[0], series[1], name)
        rows.append(dict(scenario=scen, sigma_phi=sigma_phi, sigma_delta=sigma_delta, corrupt=corrupt, seed=seed,
                         strategy=name, kept=K,
                         amplitude_ratio=abs(np.vdot(T[m], s[m])) / np.vdot(T[m], T[m]).real / K,
                         leakage=abs(np.vdot(O_perp[m], s[m])) / np.vdot(T[m], T[m]).real / K,
                         fs_sd_on=float(np.std(info.get('fsa', [0]))), fs_sd_off=float(np.std(info.get('fsb', [0])))))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seeds', type=int, default=5)
    ap.add_argument('--workers', type=int, default=8)
    ap.add_argument('--summarise', action='store_true', help='only rebuild the markdown from the existing csv')
    args = ap.parse_args()
    if args.summarise:
        df = pd.read_csv(HERE / 'simulate_strategies.csv')
    else:
        jobs = [(sc, sd, c, s) for sc in SCENARIOS for sd in (0, 20, 45) for c in (0.0, 0.1)
                for s in range(args.seeds)]
        with ProcessPoolExecutor(args.workers) as ex:
            df = pd.DataFrame([r for rows in ex.map(one, jobs) for r in rows])
        df.to_csv(HERE / 'simulate_strategies.csv', index=False)
    out = []
    for q in ('amplitude_ratio', 'leakage', 'kept'):
        t = df.groupby(['scenario', 'sigma_delta', 'corrupt', 'strategy'])[q].agg(['mean', 'std']).round(3)
        t = t['mean'].astype(str) + ' ± ' + t['std'].astype(str)
        out.append(f'### {q} (mean ± SD over {args.seeds} seeds)\n\n' +
                   t.unstack('strategy')[NAMES].to_markdown() + '\n')
    fs = df[df.strategy.isin(['separate', 'mrs4brain_pub'])].groupby(['scenario', 'sigma_delta', 'strategy'])[
        ['fs_sd_on', 'fs_sd_off']].mean().round(2)
    out.append('### SD of fitted frequency (Hz), FID-A-type fits (real E50: ON 4.7, OFF 10.5; E52: 0.10, 0.05)\n\n'
               + fs.to_markdown() + '\n')
    (HERE / 'simulate_strategies.md').write_text('\n'.join(out))
    print('\n'.join(out))


if __name__ == '__main__':
    main()
