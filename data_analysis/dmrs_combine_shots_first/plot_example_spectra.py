"""Example spectra with and without alignment: LCModel phased data and fit (.coord) of two scans of one rat/TM,
processed by run_variants.py ('separate' = current alignment, 'no_alignment' = plain sum of all pairs).

Usage: uv run python data_analysis/dmrs_combine_shots_first/plot_example_spectra.py <variants dir> [--copy-to DIR]
"""

import argparse
import re
import shutil
from pathlib import Path

import numpy as np

EXAMPLES = [('20250630', 52, 'b = 0.05 ms/µm²'), ('20250630', 55, 'b = 15 ms/µm²')]   # both TM 41 ms
VARIANTS = [('separate', 'with alignment (current)', '#0072B2', '-'),
            ('no_alignment', 'without alignment', '#CC79A7', (0, (4, 2)))]


def read_coord_series(path):
    """ppm axis, phased data and fit from an LCModel .coord file."""
    text = Path(path).read_text(errors='replace').splitlines()
    series, key, vals = {}, None, []
    for line in text:
        if re.match(r'.*points on ppm-axis = NY', line):
            key = 'ppm'
        elif re.match(r'.*NY phased data points follow', line):
            key = 'data'
        elif re.match(r'.*NY points of the fit to the data follow', line):
            key = 'fit'
        elif re.match(r'.*NY background values follow', line) or 'lines in following' in line or 'Conc. =' in line:
            key = None
        else:
            if key:
                try:
                    series.setdefault(key, []).extend(float(v) for v in line.split())
                except ValueError:
                    key = None
            continue
        series.setdefault(key, []) if key else None
    return {k: np.array(v) for k, v in series.items()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('variants_dir')
    ap.add_argument('--copy-to', default=None, help='copy the .coord/.RAW/.ps of the examples here')
    ap.add_argument('--out', default=str(Path(__file__).parent))
    args = ap.parse_args()
    root = Path(args.variants_dir)

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family': 'Nimbus Sans', 'font.size': 10, 'axes.titlesize': 10, 'axes.labelsize': 10,
                         'xtick.labelsize': 10, 'ytick.labelsize': 10, 'legend.fontsize': 10,
                         'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})
    fig, axs = plt.subplots(1, 2, figsize=(6.3, 2.8), constrained_layout=True)
    for ax, (sess, sid, title), letter in zip(axs, EXAMPLES, 'ab'):
        widths = []
        for variant, label, color, ls in VARIANTS:
            d = root / variant / sess / str(sid)
            coord = next((d / 'quantified').glob('*.coord'))
            s = read_coord_series(coord)
            fwhm = re.search(r'FWHM\s*=\s*([\d.]+)', coord.read_text()).group(1)
            ax.plot(s['ppm'], s['data'], color=color, ls=ls, lw=1, label=label)
            widths.append(fwhm)
            if args.copy_to:
                dst = Path(args.copy_to) / f'{sess}_E{sid}' / variant
                dst.mkdir(parents=True, exist_ok=True)
                for f in list((d / 'quantified').glob('*')) + list((d / 'raw').glob('*.RAW')) + \
                        list((d / 'processed' / 'sum').glob('*.mat')):
                    shutil.copy2(f, dst / f.name)
        ax.set_xlim(4.2, 0.5)
        ax.set(xlabel='chemical shift (ppm)', yticks=[])
        ax.set_title(f'({letter}) E{sid}, {title}', loc='left')
        ax.text(0.98, 0.98, 'FWHM (ppm)\n' + ' / '.join(widths), transform=ax.transAxes, ha='right', va='top')
        ax.spines['left'].set_visible(False)
    fig.legend(*axs[0].get_legend_handles_labels(), loc='outside lower center', ncol=2, frameon=False)
    for ext in ('pdf', 'png'):
        fig.savefig(Path(args.out) / f'fig_example_spectra.{ext}', dpi=200)


if __name__ == '__main__':
    main()
