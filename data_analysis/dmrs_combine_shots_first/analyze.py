"""Summarise metrics.csv from run_variants.py: spectral quality, rejected pairs, concentrations and diffusion
decays per variant. Writes summary tables (markdown) and fig_alignment_variants.pdf/png next to metrics.csv.

Usage: uv run python data_analysis/dmrs_combine_shots_first/analyze.py <dir with metrics.csv> [--fig-dir DIR]
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ORDER = ['separate', 'combined_2sd', 'combined_1p5sd', 'separate_noalign', 'no_alignment']
LABEL = {'separate': 'current (ON/OFF separately)', 'combined_2sd': 'ON+OFF first, 2 SD (EM3)',
         'combined_1p5sd': 'ON+OFF first, 1.5 SD', 'separate_noalign': 'no alignment, current outlier removal',
         'no_alignment': 'no alignment, no outlier removal'}
COLOR = dict(zip(ORDER, ['#0072B2', '#D55E00', '#E69F00', '#009E73', '#CC79A7']))
MARKER = dict(zip(ORDER, ['o', 's', 'D', '^', 'v']))
DASH = dict(zip(ORDER, ['-', '--', (0, (5, 1, 1, 1)), ':', (0, (3, 1, 1, 1, 1, 1))]))
ANALYSED = ['NAA+NAAG', 'Glu', 'Ins', 'GPC+PCho', 'Cr+PCr', 'Tau', 'Gln']
B_ADC_MAX = 8000          # s/mm^2: ADC from b <= 8 ms/um^2


def adc_table(df):
    rows = []
    for (v, sess, tm, m), g in df.groupby(['variant', 'session', 'tm', 'metabolite']):
        g = g.sort_values('bvalue')
        s0 = g.loc[g.bvalue == g.bvalue.min(), 'conc'].iloc[0]
        lo = g[g.bvalue <= B_ADC_MAX]
        b = lo.bvalue.to_numpy() / 1000.0
        y = np.log(lo.conc.to_numpy() / s0)
        adc = -np.polyfit(b, y, 1)[0] if np.all(np.isfinite(y)) and len(b) > 1 else np.nan
        s_hi = g.loc[g.bvalue == g.bvalue.max(), 'conc'].iloc[0] / s0
        rows.append(dict(variant=v, session=sess, tm=tm, metabolite=m, adc=adc, s_bmax=s_hi))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('dir')
    ap.add_argument('--fig-dir', default=None)
    args = ap.parse_args()
    d = Path(args.dir)
    df = pd.read_csv(d / 'metrics.csv')
    df = df[df.metabolite.isin(ANALYSED)]
    scans = df.drop_duplicates(['session', 'scan_id', 'variant'])
    out = []

    # 1. spectral quality per b
    for q, name in [('fwhm_ppm', 'LCModel FWHM (ppm), median over 12 scans'), ('snr', 'LCModel S/N, median'),
                    ('n_rejected', 'rejected pairs, mean'), ('fs_std', 'SD of fitted frequency shifts (Hz), median')]:
        agg = 'mean' if q == 'n_rejected' else 'median'
        t = scans.pivot_table(index='bvalue', columns='variant', values=q, aggfunc=agg)[ORDER]
        t.loc['all'] = scans.pivot_table(index='variant', values=q, aggfunc=agg)[q][ORDER]
        out.append(f'### {name}\n\n' + t.round(4).to_markdown() + '\n')

    # 2. paired tests vs current
    w = scans.pivot_table(index=['session', 'scan_id'], columns='variant', values=['fwhm_ppm', 'snr'])
    lines = ['| variant | FWHM better / equal / worse | Wilcoxon p (FWHM) | S/N higher / equal / lower |', '|---|---|---|---|']
    for v in ORDER[1:]:
        dfw = w['fwhm_ppm'][v] - w['fwhm_ppm']['separate']
        dsn = w['snr'][v] - w['snr']['separate']
        p = wilcoxon(dfw[dfw != 0]).pvalue if (dfw != 0).sum() > 5 else np.nan
        lines.append(f'| {LABEL[v]} | {(dfw < 0).sum()} / {(dfw == 0).sum()} / {(dfw > 0).sum()} | {p:.1e} | '
                     f'{(dsn > 0).sum()} / {(dsn == 0).sum()} / {(dsn < 0).sum()} |')
    out.append('### Paired comparison with the current pipeline (84 scans)\n\n' + '\n'.join(lines) + '\n')

    # 3. concentrations: %SD and relative change vs current
    c = df.pivot_table(index=['session', 'scan_id', 'bvalue', 'metabolite'], columns='variant', values=['conc', 'sd_pct'])
    lines = ['| variant | median %SD (analysed metabolites) | median |Δconc| vs current | 90th pct |Δconc| |', '|---|---|---|---|']
    for v in ORDER:
        rel = (c['conc'][v] / c['conc']['separate'] - 1).abs()
        lines.append(f'| {LABEL[v]} | {c["sd_pct"][v].median():.0f} % | {100 * rel.median():.1f} % | '
                     f'{100 * rel.quantile(0.9):.1f} % |')
    out.append('### Concentrations (7 analysed metabolites × 84 scans)\n\n' + '\n'.join(lines) + '\n')

    # 4. diffusion: ADC (b <= 8 ms/um^2) and S(b=30)/S(b=0.05) per rat x TM x metabolite
    a = adc_table(df)
    pa = a.pivot_table(index=['session', 'tm', 'metabolite'], columns='variant', values=['adc', 's_bmax'])
    between = a[a.variant == 'separate'].groupby(['tm', 'metabolite']).adc.std().median()
    lines = ['| variant | median ADC (µm²/ms) | median |ΔADC| vs current | 90th pct |ΔADC| | median S(30)/S(0.05) | median |ΔS(30)/S(0.05)| |',
             '|---|---|---|---|---|---|']
    for v in ORDER:
        dadc = (pa['adc'][v] - pa['adc']['separate']).abs()
        ds = (pa['s_bmax'][v] - pa['s_bmax']['separate']).abs()
        lines.append(f'| {LABEL[v]} | {pa["adc"][v].median():.3f} | {dadc.median():.4f} | {dadc.quantile(0.9):.4f} | '
                     f'{pa["s_bmax"][v].median():.3f} | {ds.median():.3f} |')
    out.append(f'### Diffusion (3 rats × 4 TM × 7 metabolites = 84 decays)\n\nBetween-rat SD of the ADC '
               f'(current pipeline, median over TM × metabolite): {between:.4f} µm²/ms\n\n' + '\n'.join(lines) + '\n')
    (d / 'summary.md').write_text('\n'.join(out))
    print('\n'.join(out))
    plot(scans, a, Path(args.fig_dir or d))


def plot(scans, a, fig_dir):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family': 'Nimbus Sans', 'font.size': 10, 'axes.titlesize': 10, 'axes.labelsize': 10,
                         'xtick.labelsize': 10, 'ytick.labelsize': 10, 'legend.fontsize': 10,
                         'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})
    fig, axs = plt.subplots(1, 3, figsize=(6.3, 2.8), constrained_layout=True, width_ratios=[1, 1, 1.3])
    b = np.sort(scans.bvalue.unique()) / 1000
    for v in ORDER:
        g = scans[scans.variant == v]
        kw = dict(color=COLOR[v], marker=MARKER[v], ls=DASH[v], lw=1.5, ms=4, label=LABEL[v])
        axs[0].plot(b, g.groupby('bvalue').fwhm_ppm.median().to_numpy(), **kw)
        axs[1].plot(b, g.groupby('bvalue').n_rejected.mean().to_numpy(), **kw)
    axs[0].set(xlabel='b (ms/µm²)', ylabel='linewidth (ppm)')
    axs[1].set(xlabel='b (ms/µm²)', ylabel='rejected pairs')
    pa = a.pivot_table(index=['session', 'tm', 'metabolite'], columns='variant', values='adc')
    for i, v in enumerate(ORDER[1:]):
        dv = (pa[v] - pa['separate']).dropna().to_numpy()
        x = i + np.random.default_rng(0).uniform(-0.2, 0.2, dv.size)
        axs[2].scatter(x, dv, s=8, color=COLOR[v], marker=MARKER[v], linewidths=0)
        axs[2].hlines(np.median(dv), i - 0.3, i + 0.3, color='k', lw=1.5)
    axs[2].axhline(0, color='0.6', lw=0.8)
    axs[2].set_xticks(range(4), ['EM3\n2 SD', 'EM3\n1.5 SD', 'none\n+ outl.', 'none'])
    axs[2].set(ylabel='ΔADC vs current (µm²/ms)')
    for ax, letter in zip(axs, 'abc'):
        ax.set_title(f'({letter})', loc='left', fontweight='bold')
    fig.legend(*axs[0].get_legend_handles_labels(), loc='outside lower center', ncol=2, frameon=False)
    fig_dir.mkdir(parents=True, exist_ok=True)
    for ext in ('pdf', 'png'):
        fig.savefig(fig_dir / f'fig_alignment_variants.{ext}', dpi=200)


if __name__ == '__main__':
    main()
