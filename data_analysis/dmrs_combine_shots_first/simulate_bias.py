"""Does alignment recover signal lost to shot-to-shot phase scatter, or does it also add amplitude by fitting
noise? Ground-truth simulation built from real data.

Truth: mean ON and mean OFF FIDs of a high-SNR scan (20250630 E52, b = 0.05 ms/µm²), scaled by k (signal
fraction at high b). Shots: k*ON*exp(i*phi_on) + noise, k*OFF*exp(i*phi_off) + noise, with independent random
phases (SD sigma_phi) and the single-shot noise level of a b = 30 ms/µm² scan (E50). Each strategy's summed
FID is projected on the true pair signal: amplitude ratio 1 = unbiased.

Usage: uv run python data_analysis/dmrs_combine_shots_first/simulate_bias.py <variants dir> [--seeds 5]
"""

import argparse
import math
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from dmri_dmrs_toolbox.dmrs.preproc import fida
from dmri_dmrs_toolbox.dmrs.preproc.matlab_compat import colon
from dmri_dmrs_toolbox.dmrs.preproc.preprocess import LB_ALL, _lb, _load

WIN = (4.7 + 0.5, 4.7 + 4.3)
STRATEGIES = ['current', 'current_no_outlier_removal', 'combine_first_EM3', 'none']


def _shots(path, on):
    st = _load(next(Path(path).glob('*rawdatajob0.mat')))
    return fida.convert_study_job0(st, on)


def run_strategy(name, a, b):
    """Summed kept pairs (original FID domain) and number of kept pairs, following preprocess.py."""
    tt = colon(0, a.dwelltime, a.dwelltime * (a.n - 1))
    lb_on, lb_off = np.exp(-tt * math.pi * LB_ALL), np.exp(tt * math.pi * LB_ALL)
    if name == 'none':
        s = a.fids + b.fids
        return s.sum(1), s.shape[1]
    if name == 'combine_first_EM3':
        c = b.copy()
        c.fids = a.fids + b.fids
        c1, _, _ = fida.op_align_averages_fd_jm_conj(_lb(c, lb_on), *WIN, 0.5, 'y')
        c1 = _lb(c1, lb_off)
        _, _, bad = fida.op_rmbadaverages_jm(c1, 2.0, 'f')
        keep = [k for k in range(c1.fids.shape[1]) if (k + 1) not in set(bad.ravel().astype(int))]
        return np.conj(c1.fids[:, keep]).sum(1), len(keep)
    a1, _, _ = fida.op_align_averages_fd_jm_conj(_lb(a, lb_on), *WIN, 0.5, 'y')
    b1, _, _ = fida.op_align_averages_fd_jm_conj(_lb(b, lb_on), *WIN, 0.5, 'y')
    a1, b1 = _lb(a1, lb_off), _lb(b1, lb_off)
    bad = set()
    if name == 'current':
        for x in (a1, b1):
            bad |= set(fida.op_rmbadaverages_jm(x, 1.5, 'f')[2].ravel().astype(int))
    keep = [k for k in range(a1.fids.shape[1]) if (k + 1) not in bad]
    return np.conj(a1.fids[:, keep] + b1.fids[:, keep]).sum(1), len(keep)


def one(args):
    root, k, sigma_phi, seed = args
    a0 = _shots(Path(root) / 'separate/20250630/52/raw', True)
    b0 = _shots(Path(root) / 'separate/20250630/52/raw', False)
    noise_a = _shots(Path(root) / 'separate/20250630/50/raw', True)
    sigma_n = np.std(noise_a.fids[-1500:, :])          # single-shot noise at b = 30 (FID tail)
    A, B = a0.fids.mean(1), b0.fids.mean(1)            # truth shapes (ON, OFF)
    n_pairs = 98
    rng = np.random.default_rng(seed)
    a, b = a0.copy(), b0.copy()
    shp = (a0.n, n_pairs)
    for x, S in ((a, A), (b, B)):
        phi = np.deg2rad(rng.normal(0, sigma_phi, n_pairs))
        x.fids = k * S[:, None] * np.exp(1j * phi)[None, :] + sigma_n / math.sqrt(2) * (
            rng.normal(size=shp) + 1j * rng.normal(size=shp))
        x.sz = [a0.n, n_pairs, 1, 1]
        x.averages = n_pairs
    T = k * (A + B)                                    # true pair signal (no phase loss)
    m = slice(0, 1500)                                 # signal-bearing part of the FID
    rows = []
    for name in STRATEGIES:
        s, K = run_strategy(name, a, b)
        amp = np.abs(np.vdot(T[m], s[m])) / np.vdot(T[m], T[m]).real / K
        rows.append(dict(k=k, sigma_phi=sigma_phi, seed=seed, strategy=name, amplitude_ratio=amp, kept_pairs=K))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('variants_dir')
    ap.add_argument('--seeds', type=int, default=5)
    ap.add_argument('--workers', type=int, default=8)
    args = ap.parse_args()
    jobs = [(args.variants_dir, k, sp, s) for k in (1.0, 0.25) for sp in (0, 10, 30, 60, 90)
            for s in range(args.seeds)]
    with ProcessPoolExecutor(args.workers) as ex:
        df = pd.DataFrame([r for rows in ex.map(one, jobs) for r in rows])
    out = Path(__file__).parent
    df.to_csv(out / 'simulate_bias.csv', index=False)
    t = df.groupby(['k', 'sigma_phi', 'strategy']).amplitude_ratio.agg(['mean', 'std']).unstack('strategy')
    print(t.round(3).to_string())


if __name__ == '__main__':
    main()
