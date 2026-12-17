"""Summarise metrics.csv of the shot-combination strategies (run_variants.py --variants ...). Primary numbers use
the constrained LCModel pass (*_c columns, shift +-0.08 ppm); the default pass is only used to count LCModel
referencing failures. Writes summary_strategies.md and fig_strategies.pdf/png.

Usage: uv run python data_analysis/dmrs_combine_shots_first/analyze_strategies.py <dir with metrics.csv>
       [--fig-dir DIR]
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ORDER = ['separate', 'phase_ml', 'phase_ml_mad', 'block_freq', 'inner_phase', 'mrs4brain_pub', 'no_alignment']
LABEL = {'separate': 'current (FID-A f + φ)', 'phase_ml': 'φ only (ML)', 'phase_ml_mad': 'φ only + robust outliers',
         'block_freq': 'f per 8 shots + φ', 'inner_phase': 'φ of localized part',
         'mrs4brain_pub': 'MRS4Brain published (NAA)', 'no_alignment': 'no alignment'}
SHORT = {'separate': 'current', 'phase_ml': 'φ\nML', 'phase_ml_mad': 'φ ML\n+MAD', 'block_freq': 'block\nf',
         'inner_phase': 'inner\nφ', 'mrs4brain_pub': 'NAA\nwin', 'no_alignment': 'none'}
COLOR = dict(zip(ORDER, ['#0072B2', '#D55E00', '#E69F00', '#009E73', '#56B4E9', '#000000', '#CC79A7']))
MARKER = dict(zip(ORDER, ['o', 's', 'D', '^', 'v', 'P', 'X']))
DASH = dict(zip(ORDER, ['-', '--', (0, (5, 1, 1, 1)), ':', (0, (3, 1, 1, 1, 1, 1)), (0, (1, 1)), (0, (6, 2))]))
ANALYSED = ['NAA+NAAG', 'Glu', 'Ins', 'GPC+PCho', 'Cr+PCr', 'Tau', 'Gln']
B_ADC_MAX = 8000          # s/mm^2: ADC from b <= 8 ms/um^2
SHIFT_FAIL = 0.08         # ppm: default LCModel pass locked on a wrong singlet


def adc_table(df, col='conc_c'):
    rows = []
    for (v, sess, tm, m), g in df.groupby(['variant', 'session', 'tm', 'metabolite']):
        g = g.sort_values('bvalue')
        s0 = g.loc[g.bvalue == g.bvalue.min(), col].iloc[0]
        lo = g[g.bvalue <= B_ADC_MAX]
        b = lo.bvalue.to_numpy() / 1000.0
        y = np.log(lo[col].to_numpy() / s0)
        adc = -np.polyfit(b, y, 1)[0] if np.all(np.isfinite(y)) and len(b) > 1 else np.nan
        s_hi = g.loc[g.bvalue == g.bvalue.max(), col].iloc[0] / s0
        rows.append(dict(variant=v, session=sess, tm=tm, metabolite=m, adc=adc, s_bmax=s_hi))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('dir')
    ap.add_argument('--fig-dir', default=None)
    args = ap.parse_args()
    d = Path(args.dir)
    df = pd.read_csv(d / 'metrics.csv')
    df = df[df.metabolite.isin(ANALYSED) & df.variant.isin(ORDER)]
    order = [v for v in ORDER if v in set(df.variant)]
    scans = df.drop_duplicates(['session', 'scan_id', 'variant']).copy()
    scans['rej_frac'] = scans.n_rejected / scans.n_pairs
    scans['lcm_fail'] = scans.data_shift_ppm.abs() > SHIFT_FAIL
    s0 = scans[scans.bvalue == scans.bvalue.min()].set_index(['session', 'tm', 'variant']).naa_peak
    scans['naa_peak_rel'] = scans.naa_peak / s0.reindex(
        pd.MultiIndex.from_frame(scans[['session', 'tm', 'variant']])).to_numpy()
    out = [f'# Shot-combination strategies: {scans.session.nunique()} rats, {len(scans) // len(order)} scans\n',
           'Constrained LCModel pass (shift ±0.08 ppm) unless stated. Medians over the 12 scans per b '
           '(3 rats × 4 TM).\n']

    # 1. spectral quality per b
    for q, name, agg in [('fwhm_ppm_c', 'LCModel FWHM (ppm), median', 'median'),
                         ('snr_c', 'LCModel S/N, median', 'median'),
                         ('naa_peak', 'NAA peak per shot (model-free, 5 Hz LB), median', 'median'),
                         ('rej_frac', 'rejected pairs (fraction), mean', 'mean'),
                         ('ph_circsd_deg', 'applied phase corrections, circular SD (deg), median', 'median'),
                         ('fs_std', 'SD of applied frequency corrections (Hz), median', 'median'),
                         ('lcm_fail', 'default LCModel pass locked on a wrong peak (count of 12)', 'sum')]:
        t = scans.pivot_table(index='bvalue', columns='variant', values=q, aggfunc=agg)[order]
        t.loc['all'] = scans.pivot_table(index='variant', values=q, aggfunc=agg)[q][order]
        out.append(f'### {name}\n\n' + t.round(4).to_markdown() + '\n')
    n30 = scans[scans.rej_frac > 0.3].groupby('variant').size().reindex(order, fill_value=0)
    out.append('Scans with > 30 % rejected pairs (consensus: discard): ' +
               ', '.join(f'{v} {n30[v]}' for v in order) + '\n')

    # 2. paired comparison with the current pipeline
    w = scans.pivot_table(index=['session', 'scan_id'], columns='variant', values=['fwhm_ppm_c', 'snr_c', 'naa_peak'])
    lines = ['| variant | FWHM better / equal / worse | Wilcoxon p (FWHM) | S/N higher / equal / lower | '
             'median NAA peak ratio to current |', '|---|---|---|---|---|']
    for v in order[1:]:
        dfw = w['fwhm_ppm_c'][v] - w['fwhm_ppm_c']['separate']
        dsn = w['snr_c'][v] - w['snr_c']['separate']
        p = wilcoxon(dfw[dfw != 0]).pvalue if (dfw != 0).sum() > 5 else np.nan
        pk = (w['naa_peak'][v] / w['naa_peak']['separate']).median()
        lines.append(f'| {LABEL[v]} | {(dfw < 0).sum()} / {(dfw == 0).sum()} / {(dfw > 0).sum()} | {p:.1e} | '
                     f'{(dsn > 0).sum()} / {(dsn == 0).sum()} / {(dsn < 0).sum()} | {pk:.3f} |')
    out.append('### Paired comparison with the current pipeline (per scan)\n\n' + '\n'.join(lines) + '\n')

    # 3. concentrations: %SD and change vs current, b <= 1.5 vs b >= 15
    c = df.pivot_table(index=['session', 'scan_id', 'bvalue', 'metabolite'], columns='variant',
                       values=['conc_c', 'sd_pct_c'])
    lines = ['| variant | median %SD | median conc / current, b ≤ 1.5 | median conc / current, b ≥ 15 |',
             '|---|---|---|---|']
    bv = c.index.get_level_values('bvalue')
    for v in order:
        r = c['conc_c'][v] / c['conc_c']['separate']
        lines.append(f'| {LABEL[v]} | {c["sd_pct_c"][v].median():.0f} % | {r[bv <= 1500].median():.3f} | '
                     f'{r[bv >= 15000].median():.3f} |')
    out.append('### Concentrations (7 metabolites)\n\n' + '\n'.join(lines) + '\n')

    # 4. diffusion
    a = adc_table(df)
    pa = a.pivot_table(index=['session', 'tm', 'metabolite'], columns='variant', values=['adc', 's_bmax'])
    between = a[a.variant == 'separate'].groupby(['tm', 'metabolite']).adc.std().median()
    lines = ['| variant | median ADC (µm²/ms) | median ΔADC vs current | 90th pct |ΔADC| | median S(30)/S(0.05) | '
             'median ΔS(30)/S(0.05) | ΔS(30)/S(0.05) per rat |', '|---|---|---|---|---|---|---|']
    for v in order:
        dadc = pa['adc'][v] - pa['adc']['separate']
        ds = pa['s_bmax'][v] - pa['s_bmax']['separate']
        per_rat = ds.groupby(level='session').median()
        lines.append(f'| {LABEL[v]} | {pa["adc"][v].median():.4f} | {dadc.median():+.4f} | '
                     f'{dadc.abs().quantile(0.9):.4f} | {pa["s_bmax"][v].median():.3f} | {ds.median():+.3f} | '
                     + ' / '.join(f'{x:+.3f}' for x in per_rat) + ' |')
    out.append(f'### Diffusion (3 rats × 4 TM × 7 metabolites = 84 decays)\n\nBetween-rat SD of the ADC (current, '
               f'median over TM × metabolite): {between:.4f} µm²/ms\n\n' + '\n'.join(lines) + '\n')
    (d / 'summary_strategies.md').write_text('\n'.join(out))
    print('\n'.join(out))
    plot(scans, a, order, Path(args.fig_dir or d))


def plot(scans, a, order, fig_dir):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family': 'Nimbus Sans', 'font.size': 10, 'axes.titlesize': 10, 'axes.labelsize': 10,
                         'xtick.labelsize': 10, 'ytick.labelsize': 10, 'legend.fontsize': 10,
                         'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})
    fig, axs = plt.subplots(2, 2, figsize=(6.3, 5.4), constrained_layout=True)
    axs = axs.ravel()
    b = np.sort(scans.bvalue.unique()) / 1000
    for v in order:
        g = scans[scans.variant == v]
        kw = dict(color=COLOR[v], marker=MARKER[v], ls=DASH[v], lw=1.5, ms=4, label=LABEL[v])
        axs[0].plot(b, g.groupby('bvalue').fwhm_ppm_c.median().to_numpy(), **kw)
        axs[1].plot(b, 100 * g.groupby('bvalue').rej_frac.mean().to_numpy(), **kw)
        axs[2].plot(b, g.groupby('bvalue').naa_peak_rel.median().to_numpy(), **kw)
    axs[0].set(xlabel='b (ms/µm²)', ylabel='linewidth (ppm)')
    axs[1].set(xlabel='b (ms/µm²)', ylabel='rejected pairs (%)')
    axs[2].set(xlabel='b (ms/µm²)', ylabel='NAA peak / NAA peak at b = 0.05', yscale='log')
    axs[2].set_yticks([0.3, 0.5, 1.0], ['0.3', '0.5', '1'], minor=False)
    axs[2].set_yticks([], minor=True)
    pa = a.pivot_table(index=['session', 'tm', 'metabolite'], columns='variant', values='adc')
    others = order[1:]
    for i, v in enumerate(others):
        dv = (pa[v] - pa['separate']).dropna().to_numpy()
        x = i + np.random.default_rng(0).uniform(-0.2, 0.2, dv.size)
        axs[3].scatter(x, dv, s=8, color=COLOR[v], marker=MARKER[v], linewidths=0)
        axs[3].hlines(np.median(dv), i - 0.3, i + 0.3, color='k', lw=1.5)
    axs[3].axhline(0, color='0.6', lw=0.8)
    axs[3].set_xticks(range(len(others)), [SHORT[v] for v in others])
    axs[3].set(ylabel='ΔADC vs current (µm²/ms)')
    for ax, letter in zip(axs, 'abcd'):
        ax.set_title(f'({letter})', loc='left', fontweight='bold')
    fig.legend(*axs[0].get_legend_handles_labels(), loc='outside lower center', ncol=3, frameon=False)
    fig_dir.mkdir(parents=True, exist_ok=True)
    for ext in ('pdf', 'png'):
        fig.savefig(fig_dir / f'fig_strategies.{ext}', dpi=200)


if __name__ == '__main__':
    main()
