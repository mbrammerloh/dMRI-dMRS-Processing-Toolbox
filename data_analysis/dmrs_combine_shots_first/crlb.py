"""CRLB (LCModel %SD) of the main metabolites under the alignment strategies of run_variants.py.

Relative CRLB = LCModel %SD. Absolute CRLB = %SD/100 x concentration, compared as a ratio to the current
pipeline's absolute CRLB of the same scan and metabolite (the relative %SD also drops when a concentration
estimate rises, so the absolute value isolates the precision).

Usage: uv run python data_analysis/dmrs_combine_shots_first/crlb.py [<dir with metrics.csv>]
Writes crlb_summary.md and fig_crlb.pdf/png into that directory.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

from analyze import COLOR, DASH, LABEL, MARKER, ORDER

METABS = [('NAA+NAAG', 'tNAA'), ('Cr+PCr', 'tCr'), ('GPC+PCho', 'tCho'), ('Glu', 'Glu'), ('Ins', 'Ins'),
          ('Gln', 'Gln'), ('Tau', 'Tau')]
SHORT = {'separate': 'current', 'combined_2sd': 'EM3 2 SD', 'combined_1p5sd': 'EM3 1.5 SD',
         'separate_noalign': 'none + outl.', 'no_alignment': 'none'}
RELIABLE = 20          # %SD cut-off commonly used for reliable quantification


def load(d):
    df = pd.read_csv(d / 'metrics.csv')
    df = df[df.metabolite.isin([m for m, _ in METABS])].copy()
    df['name'] = df.metabolite.map(dict(METABS))
    df['abs_sd'] = np.where(df.conc > 0, df.sd_pct / 100 * df.conc, np.nan)
    return df


def tables(df):
    out = []
    names = [n for _, n in METABS]
    t = df.pivot_table(index='name', columns='variant', values='sd_pct', aggfunc='median').loc[names, ORDER]
    t.columns = [SHORT[c] for c in t.columns]
    out.append('### Median %SD (84 scans per cell)\n\n' + t.to_markdown() + '\n')

    w = df.pivot_table(index=['session', 'scan_id', 'name'], columns='variant', values=['sd_pct', 'abs_sd'])
    lines = ['| metabolite | variant | %SD lower / equal / higher than current | Wilcoxon p | median abs. CRLB ratio to current [IQR] |',
             '|---|---|---|---|---|']
    for n in names:
        sub = w.xs(n, level='name')
        for v in ORDER[1:]:
            d = sub['sd_pct'][v] - sub['sd_pct']['separate']
            nz = d[d != 0].dropna()
            p = wilcoxon(nz).pvalue if len(nz) > 5 else np.nan
            r = (sub['abs_sd'][v] / sub['abs_sd']['separate']).replace([np.inf, -np.inf], np.nan).dropna()
            lines.append(f'| {n} | {SHORT[v]} | {(d < 0).sum()} / {(d == 0).sum()} / {(d > 0).sum()} | {p:.1e} | '
                         f'{r.median():.2f} [{r.quantile(0.25):.2f}, {r.quantile(0.75):.2f}] |')
    out.append('### Paired comparison with the current pipeline (84 scans per metabolite)\n\n' + '\n'.join(lines) + '\n')

    f = df.assign(unrel=df.sd_pct >= RELIABLE).pivot_table(index='name', columns='variant', values='unrel',
                                                         aggfunc='sum').loc[names, ORDER].astype(int)
    f.columns = [SHORT[c] for c in f.columns]
    out.append(f'### Fits with %SD ≥ {RELIABLE} % (of 84)\n\n' + f.to_markdown() + '\n')

    for n in names:
        t = df[df.name == n].pivot_table(index='bvalue', columns='variant', values='sd_pct', aggfunc='median')[ORDER]
        t.index = (t.index / 1000).map(lambda b: f'{b:g}')
        t.index.name = 'b (ms/µm²)'
        t.columns = [SHORT[c] for c in t.columns]
        out.append(f'### {n}: median %SD per b (12 scans per cell)\n\n' + t.to_markdown() + '\n')
    return '\n'.join(out)


def plot(df, d):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family': 'Nimbus Sans', 'font.size': 10, 'axes.titlesize': 10, 'axes.labelsize': 10,
                         'xtick.labelsize': 10, 'ytick.labelsize': 10, 'legend.fontsize': 10,
                         'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})
    fig, axs = plt.subplots(2, 4, figsize=(6.3, 4.6), constrained_layout=True, sharex=True)
    for ax, (_, n), letter in zip(axs.flat, METABS, 'abcdefg'):
        for v in ORDER:
            g = df[(df.name == n) & (df.variant == v)].groupby('bvalue').sd_pct.median()
            ax.plot(g.index / 1000, g.to_numpy(), color=COLOR[v], marker=MARKER[v], ls=DASH[v], lw=1.5, ms=3.5,
                    label=LABEL[v])
        ax.set_title(f'({letter}) {n}', loc='left')
        ax.set_ylim(bottom=0)
    for ax in axs[:, 0]:
        ax.set_ylabel('CRLB (%SD)')
    for ax in axs[1, :]:
        ax.set_xlabel('b (ms/µm²)')
    axs[0, 3].tick_params(labelbottom=True)
    axs[0, 3].set_xlabel('b (ms/µm²)')
    axs[1, 3].remove()
    fig.legend(*axs[0, 0].get_legend_handles_labels(), loc='outside lower center', ncol=2, frameon=False,
               handlelength=2.5)
    for ext in ('pdf', 'png'):
        fig.savefig(d / f'fig_crlb.{ext}', dpi=200)


def main():
    d = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent
    df = load(d)
    text = tables(df)
    (d / 'crlb_summary.md').write_text(text)
    print(text)
    plot(df, d)


if __name__ == '__main__':
    main()
