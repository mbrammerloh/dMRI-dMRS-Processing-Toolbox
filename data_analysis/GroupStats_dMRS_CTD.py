#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
CTD cohort, dMRS: genotype effects per sex and age.

Comparisons (2026-12-14): P10 and P30 separately; males KI vs WT males, females HTZ vs WT females.
Models: DKI (D, K per diffusion time) and sphere + sticks (f_s, r, D_intra, joint over diffusion times).
Figures follow the templates 00_design_cohorte.png, 01_heatmap_genotype_par_sexe_P30.png and 08_top_effets.png.
@author: Malte
"""

import os
import re
import itertools
import math
import matplotlib
matplotlib.use('Agg')  # figures are only saved, never shown
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import mannwhitneyu
from dmri_dmrs_toolbox.misc.bids_structure import create_bids_structure

cfg                         = {}
cfg['subj_list']            = [f'sub-{i:02d}' for i in [1] + list(np.arange(3, 31))]  # sub-02 (rat 1784): DTI test only
cfg['data_path']            = "/media/localadmin/DATA/data/CTD/"
cfg['analysis_foldername']  = 'analysis'
cfg['scan_list_name']       = 'ScanList_CTD_analysis.xlsx'   # written by main_dMRS_ctd.py (includes the scan-list fixes)
cfg['metabolites']          = ['NAA+NAAG', 'Glu', 'Ins', 'GPC+PCho', 'Cr+PCr', 'Tau', 'Gln']
# (model, parameter) rows of the heatmap; DKI per diffusion time, sphere + sticks joint over diffusion times
cfg['model_params']         = [('dki', 'D'), ('dki', 'K'), ('sphere_stick', 'D_intra'), ('sphere_stick', 'f_s'),
                               ('sphere_stick', 'r')]
cfg['diffusion_times']      = [46, 125, 250]

# Rat classification. 2025 rats: Recap_infos_rats.xlsx, sheet SORTED, exact columns "Resultat genotypage CTD/sexe".
# 2026 rats: Recap_infos_rats_MAI2026.xlsx, sheet SORTED, "Spectrum-based genotyping" and "M/F" (not genotyped yet).
recap_folder = Path(cfg['data_path']) / 'other_folders' / 'Data_Pauline'
recaps = [('Recap_infos_rats.xlsx',         'Resultat genotypage CTD',   'Resultat genotypage sexe', '2025'),
          ('Recap_infos_rats_MAI2026.xlsx', 'Spectrum-based genotyping', 'M/F',                      '2026')]
age_bins = {'P10': range(8, 12), 'P30': range(28, 33)}   # P8-P11 -> P10, P28-P32 -> P30

# Sensitivity variant: without the subjects flagged in the scan list (sub-08: sequence not saved well, sub-10/11: "WEIRD")
variants = {'all': [], 'excl_08_10_11': ['sub-08', 'sub-10', 'sub-11']}
results_folder = Path(cfg['data_path']) / 'results' / 'sex_matched_2026-12-14'

# comparison groups: (label, sex, genotype) and the two tests (test group, reference group)
COHORTS = ['WT♂', 'KI', 'WT♀', 'HTZ']
COLORS = {'WT♂': '#1b4f93', 'KI': '#e8683a', 'WT♀': '#5b9be6', 'HTZ': '#1db07f'}
PAIRS = [('KI', 'WT♂', '♂ KI vs WT'), ('HTZ', 'WT♀', '♀ HTZ vs WT')]

plt.rcParams.update({'font.family': 'Nimbus Sans', 'font.size': 8, 'axes.titlesize': 8, 'axes.labelsize': 8,
                     'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 8, 'figure.titlesize': 8})


######## CLASSIFICATION ########
def read_recap(file_name, genotype_col, sex_col, batch):
    recap = pd.read_excel(recap_folder / file_name, sheet_name='SORTED', header=2)
    recap = recap[recap['ID animal'].notna() & (recap['ID animal'].astype(str) != 'ID animal')]
    records = []
    for _, row in recap.iterrows():
        for rat_id in re.findall(r'\d{4}', str(row['ID animal'])):   # '1849/1848' -> both IDs
            records.append({'rat_id': rat_id, 'genotype': str(row[genotype_col]).strip().upper(),
                            'sex': str(row[sex_col]).strip().upper()[:1], 'age_mri': row['Age MRI'],
                            'batch': batch})
    return pd.DataFrame(records).drop_duplicates('rat_id')


def age_group(age_mri):
    match = re.fullmatch(r'P(\d+)', str(age_mri).strip())
    if match is None:
        return None
    for group, days in age_bins.items():
        if int(match.group(1)) in days:
            return group
    raise ValueError(f'age {age_mri} is outside the P10/P30 bins')


scan_list = pd.read_excel(os.path.join(cfg['data_path'], cfg['scan_list_name']))
recap = pd.concat([read_recap(*r) for r in recaps], ignore_index=True)

classification = []
for subj in cfg['subj_list']:
    rows = scan_list[scan_list['study_name'] == subj]
    folder = rows['raw_data_folder'].iloc[0]
    rat_id = re.findall(r'Rat_(?:CTD_)?(?:P\d+_)?(?:[MF]_)?(\d{4})', folder)[-1]   # last 'Rat_..._<ID>' in the name
    info = recap[recap['rat_id'] == rat_id]
    assert len(info) == 1, f'{subj}: rat {rat_id} not found in the recaps'
    info = info.iloc[0]
    special = rows[rows['acqType'] == 'SPECIAL']
    coil = special['coil_type'].dropna().iloc[0] if special['coil_type'].notna().any() else np.nan
    sl_genotype, sl_sex = str(rows['group'].iloc[0]).upper(), str(rows['sex'].iloc[0]).upper()
    if (sl_genotype, sl_sex) != (info['genotype'], info['sex']):
        print(f'NOTE {subj} (rat {rat_id}): scan list {sl_genotype}/{sl_sex}, recap {info["genotype"]}/{info["sex"]} '
              f'-> recap used')
    cohort = {('WT', 'M'): 'WT♂', ('WT', 'F'): 'WT♀', ('KI', 'M'): 'KI', ('HTZ', 'F'): 'HTZ'}[(info['genotype'],
                                                                                              info['sex'])]
    classification.append({'Subject': subj, 'Rat': rat_id, 'Genotype': info['genotype'], 'Sex': info['sex'],
                           'Cohort': cohort, 'Age MRI': info['age_mri'], 'Age': age_group(info['age_mri']),
                           'Coil': coil, 'Batch': info['batch'], 'Session': rows['sessNo'].dropna().iloc[0]})
classification = pd.DataFrame(classification).set_index('Subject')


######## FIT RESULTS ########
def fit_csv(subj, sess, model, metab, dt):
    bids = create_bids_structure(subj=subj, sess=sess, datatype='dmrs', root=cfg['data_path'],
                                 folderlevel='derivatives', workingdir=cfg['analysis_foldername'], description=model)
    suffix = f'_diffusion_time_{dt}' if dt is not None else ''
    return Path(bids.get_path()) / 'csvs' / f'fit_parameters_{metab}_{model}{suffix}.csv'


values = []
for subj, info in classification.iterrows():
    for model, param in cfg['model_params']:
        for dt in (cfg['diffusion_times'] if model == 'dki' else [None]):
            for metab in cfg['metabolites']:
                path = fit_csv(subj, info['Session'], model, metab, dt)
                if path.is_file():   # row 0 = estimates, row 1 = uncertainties
                    values.append({'Subject': subj, 'Model': model, 'Parameter': param,
                                   'Diffusion Time': dt if dt is not None else 'all', 'Metabolite': metab,
                                   'Value': float(pd.read_csv(path)[param].iloc[0])})
values = pd.DataFrame(values).join(classification, on='Subject')
fitted = classification.loc[sorted(values['Subject'].unique())]


def row_label(model, param, dt):
    return f'{model} · {param}' + (f' · {dt} ms' if dt != 'all' else '')


ROWS = [(m, p, dt) for m, p in cfg['model_params'] for dt in (cfg['diffusion_times'] if m == 'dki' else ['all'])]


######## STATISTICS ########
def cohen_d(x, y):
    nx = len(x)
    ny = len(y)
    dof = nx + ny - 2
    pooled_var = ((nx - 1)*np.var(x, ddof=1) + (ny - 1)*np.var(y, ddof=1)) / dof
    if not np.isfinite(pooled_var) or pooled_var <= 0:
        return np.nan
    return (np.mean(x) - np.mean(y)) / np.sqrt(pooled_var)


def hedges_g(x, y):
    """Cohen's d with the small-sample correction J = 1 - 3 / (4 (nx + ny) - 9)."""
    return cohen_d(x, y) * (1 - 3 / (4 * (len(x) + len(y)) - 9))


def bh_fdr(pvals):
    """Benjamini-Hochberg FDR-adjusted p-values. NaNs are passed through and
    excluded from the correction family."""
    p = np.asarray(pvals, dtype=float)
    out = np.full(p.shape, np.nan)
    finite = np.isfinite(p)
    pv = p[finite]
    n = pv.size
    if n == 0:
        return out
    order = np.argsort(pv)
    ranked = pv[order]
    adj = ranked * n / (np.arange(n) + 1)
    # enforce monotonicity from the largest p-value downwards, then clip to [0, 1]
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    res = np.empty(n)
    res[order] = adj
    out[finite] = res
    return out


def group_stats(data):
    records = []
    for model, param, dt in ROWS:
        for test, ref, comparison in PAIRS:
            for metab in cfg['metabolites']:
                sel = data[(data['Model'] == model) & (data['Parameter'] == param) &
                           (data['Diffusion Time'] == dt) & (data['Metabolite'] == metab)]
                a = sel[sel['Cohort'] == test]['Value'].dropna().values
                b = sel[sel['Cohort'] == ref]['Value'].dropna().values
                p, g = np.nan, np.nan
                if len(a) >= 2 and len(b) >= 2:
                    try:
                        p = mannwhitneyu(a, b, alternative='two-sided').pvalue
                    except ValueError:  # e.g. all values identical
                        p = np.nan
                    g = hedges_g(a, b)
                records.append({'Model': model, 'Parameter': param, 'Diffusion Time': dt, 'Metabolite': metab,
                                'Comparison': comparison, 'Test': test, 'Reference': ref,
                                'n_test': len(a), 'n_ref': len(b), 'median_test': np.median(a) if len(a) else np.nan,
                                'median_ref': np.median(b) if len(b) else np.nan, 'hedges_g': g, 'p': p})
    stats = pd.DataFrame(records)
    # q: BH over the 7 metabolites of one heatmap row and sex (as in the template); q_global: over all tests
    stats['q'] = stats.groupby(['Model', 'Parameter', 'Diffusion Time', 'Comparison'])['p'].transform(
        lambda p: bh_fdr(p.values))
    stats['q_global'] = bh_fdr(stats['p'].values)
    return stats


def mwu_p(a, b):
    """Mann-Whitney p as in group_stats (NaN if a group has < 2 values or all values are identical)."""
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    if len(a) < 2 or len(b) < 2:
        return np.nan
    try:
        return mannwhitneyu(a, b, alternative='two-sided').pvalue
    except ValueError:
        return np.nan


def permutation_fwer(data, stats):
    """Family-wise error rate by exact permutation (Westfall-Young min-P).

    Within each sex, all relabellings of the rats into test/reference groups of the observed sizes are enumerated.
    For each relabelling the smallest Mann-Whitney p over the sex's tests is recorded. p_fwer_sex of a test is the
    fraction of relabellings whose smallest p is <= the observed p. The two sexes are permuted independently, so
    for the family of all tests P(min p > t) is the product of the two per-sex fractions (p_fwer_all).
    p_fwer_model_sex / p_fwer_model: the same with the family restricted to one model (DKI or sphere + sticks).
    This keeps the correlation between tests (same spectra feed several models and parameters)."""
    keys = ['Model', 'Parameter', 'Diffusion Time', 'Metabolite']
    survival = {}   # comparison -> sorted array of the per-relabelling min p
    survival_model = {}   # (comparison, model) -> sorted per-relabelling min p over that model's tests only
    for test, ref, comparison in PAIRS:
        sel = data[data['Cohort'].isin([test, ref])]
        X = sel.pivot_table(index='Subject', columns=keys, values='Value', aggfunc='first')
        is_test = (sel.drop_duplicates('Subject').set_index('Subject').loc[X.index, 'Cohort'] == test).values
        models = np.array([c[0] for c in X.columns])
        X = X.values
        P = []
        for chosen in itertools.combinations(range(len(is_test)), is_test.sum()):
            mask = np.zeros(len(is_test), bool)
            mask[list(chosen)] = True
            P.append([mwu_p(X[mask, k], X[~mask, k]) for k in range(X.shape[1])])
        P = np.array(P)   # relabellings x tests
        survival[comparison] = np.sort(np.nanmin(P, axis=1))
        for model in np.unique(models):
            survival_model[(comparison, model)] = np.sort(np.nanmin(P[:, models == model], axis=1))
        print(f'  permutations {comparison}: {len(P)} relabellings of {len(is_test)} rats')

    def frac_le(min_p, t):   # fraction of relabellings with min p <= t (small tolerance for identical p values)
        return np.searchsorted(min_p, t * (1 + 1e-9), side='right') / len(min_p)

    stats['p_fwer_sex'] = [frac_le(survival[c], p) if np.isfinite(p) else np.nan
                           for c, p in zip(stats['Comparison'], stats['p'])]
    stats['p_fwer_all'] = [1 - np.prod([1 - frac_le(m, p) for m in survival.values()]) if np.isfinite(p) else np.nan
                           for p in stats['p']]
    # family restricted to one model (DKI or sphere + sticks): per sex, and over both sexes of that model
    stats['p_fwer_model_sex'] = [frac_le(survival_model[(c, m)], p) if np.isfinite(p) else np.nan
                                 for c, m, p in zip(stats['Comparison'], stats['Model'], stats['p'])]
    stats['p_fwer_model'] = [1 - np.prod([1 - frac_le(survival_model[(c, m)], p) for _, _, c in PAIRS])
                             if np.isfinite(p) else np.nan for m, p in zip(stats['Model'], stats['p'])]
    return stats


######## FIGURES ########
def figure_design(subjects, path):
    """Tile chart of the analysed rats, as in 00_design_cohorte.png."""
    blocks = [('P30', 'M', 'P30 ♂'), ('P30', 'F', 'P30 ♀'), ('P10', 'M', 'P10 ♂'), ('P10', 'F', 'P10 ♀')]
    row_colors = {'Âge': {'P10': '#e87aa4', 'P30': '#6551d8'},
                  'Cryoprobe': {'mouse': '#eea200', 'rat': '#8a8984'},
                  'Lot': {'2025': '#c4c3b6', '2026': '#504f4c'}}
    order = {c: i for i, c in enumerate(COHORTS)}
    columns, labels, gaps = [], [], []
    for age, sex, title in blocks:
        block = subjects[(subjects['Age'] == age) & (subjects['Sex'] == sex)].copy()
        if block.empty:
            continue
        block = block.assign(o=block['Cohort'].map(order)).sort_values(['o', 'Rat'])
        gaps.append((len(columns), len(block), title))
        for subj, info in block.iterrows():
            columns.append(info)
            labels.append(subj[4:])
        columns.append(None)
        labels.append('')
    columns, labels = columns[:-1], labels[:-1]
    fig, ax = plt.subplots(figsize=(7.0, 2.4))
    rows = ['Groupe', 'Âge', 'Cryoprobe', 'Lot']
    for x, info in enumerate(columns):
        if info is None:
            continue
        colors = [COLORS[info['Cohort']], row_colors['Âge'][info['Age']], row_colors['Cryoprobe'][info['Coil']],
                  row_colors['Lot'][info['Batch']]]
        for y, color in enumerate(colors):
            ax.add_patch(plt.Rectangle((x, -y - 1), 1, 1, facecolor=color, edgecolor='white', linewidth=1.5))
    for start, n, title in gaps:
        ax.text(start + n / 2, 0.25, title, ha='center', va='bottom')
    ax.set_xlim(-0.2, len(columns))
    ax.set_ylim(-len(rows) - 0.2, 0.8)
    ax.set_xticks(np.arange(len(columns)) + 0.475, labels)
    ax.set_yticks(-np.arange(len(rows)) - 0.525, rows)
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    n = {c: {a: ((subjects['Cohort'] == c) & (subjects['Age'] == a)).sum() for a in ['P30', 'P10']} for c in COHORTS}
    handles = [Patch(color=COLORS[c], label=f'{c} (P30 n={n[c]["P30"]}, P10 n={n[c]["P10"]})') for c in COHORTS]
    handles += [Patch(color=v, label=(f'cryoprobe {k}' if r == 'Cryoprobe' else f'lot {k}' if r == 'Lot' else k))
                for r, d in row_colors.items() for k, v in d.items()]
    fig.legend(handles=handles, loc='lower center', ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.02))
    fig.suptitle('Plan expérimental dMRS (rats) — P30 et P10 analysés séparément ; ♂ WT vs KI, ♀ WT vs HTZ')
    fig.subplots_adjust(left=0.1, right=0.99, top=0.84, bottom=0.36)
    fig.savefig(path, dpi=300)
    plt.close(fig)


def figure_heatmap(stats, title, path):
    """Hedges g (test - WT) per model/parameter/Δ and metabolite, as in 01_heatmap_genotype_par_sexe_P30.png."""
    labels = [row_label(*r) for r in ROWS]
    vmax = max(2.5, np.ceil(np.nanmax(np.abs(stats['hedges_g'])) * 2) / 2)
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 4.6), sharey=True)
    for ax, (test, ref, comparison) in zip(axes, PAIRS):
        s = stats[stats['Comparison'] == comparison]
        g = np.full((len(ROWS), len(cfg['metabolites'])), np.nan)
        for i, (model, param, dt) in enumerate(ROWS):
            for j, metab in enumerate(cfg['metabolites']):
                r = s[(s['Model'] == model) & (s['Parameter'] == param) & (s['Diffusion Time'] == dt) &
                      (s['Metabolite'] == metab)].iloc[0]
                g[i, j] = r['hedges_g']
                mark = '**' if r['q'] < 0.05 else '*' if r['p'] < 0.05 else ''
                ax.text(j + 0.5, i + 0.5, mark, ha='center', va='center')
        cmap = plt.get_cmap('RdBu_r').copy()
        cmap.set_bad('#d9d9d9')   # g undefined (e.g. all values identical at a fit bound)
        im = ax.pcolormesh(np.ma.masked_invalid(g), cmap=cmap, vmin=-vmax, vmax=vmax, edgecolors='white',
                           linewidth=1.5)
        ax.set_xlim(0, len(cfg['metabolites']))
        ax.set_ylim(len(ROWS), 0)
        n_test, n_ref = s['n_test'].max(), s['n_ref'].max()
        ax.set_title(f'{comparison} (n={n_test} vs {n_ref})')
        ax.set_xticks(np.arange(len(cfg['metabolites'])) + 0.5, cfg['metabolites'], rotation=60, ha='right')
        ax.set_yticks(np.arange(len(ROWS)) + 0.5, labels)
        ax.tick_params(length=0)
        for spine in ax.spines.values():
            spine.set_visible(False)
    cbar = fig.colorbar(im, ax=axes, fraction=0.03, pad=0.02)
    cbar.set_label('Hedges g (groupe test − WT)')
    cbar.outline.set_visible(False)
    fig.suptitle(f'{title}\n* p<0.05 (Mann-Whitney, non corrigé)   ** q<0.05 (FDR-BH sur 7 métabolites)')
    fig.subplots_adjust(left=0.2, right=0.86, top=0.86, bottom=0.17, wspace=0.08)
    fig.savefig(path, dpi=300)
    plt.close(fig)


def figure_top_effects(stats, data, title, path, n_top=8):
    """Boxplots of the n_top tests with the smallest p (either sex), as in 08_top_effets.png."""
    best = stats.groupby(['Model', 'Parameter', 'Diffusion Time', 'Metabolite'])['p'].min().dropna()
    best = best.sort_values().head(n_top)
    fig, axes = plt.subplots(2, 4, figsize=(7.0, 4.2))
    positions = {'WT♂': 0, 'KI': 1, 'WT♀': 2.4, 'HTZ': 3.4}
    for ax, ((model, param, dt, metab), _) in zip(axes.flat, best.items()):
        sel = data[(data['Model'] == model) & (data['Parameter'] == param) & (data['Diffusion Time'] == dt) &
                   (data['Metabolite'] == metab)]
        for cohort, x in positions.items():
            v = sel[sel['Cohort'] == cohort]['Value'].dropna().values
            if len(v) == 0:
                continue
            ax.boxplot(v, positions=[x], widths=0.6, patch_artist=True, showfliers=False,
                       boxprops=dict(facecolor=COLORS[cohort] + '33', edgecolor=COLORS[cohort]),
                       whiskerprops=dict(color=COLORS[cohort]), capprops=dict(color=COLORS[cohort]),
                       medianprops=dict(color='black'))
            ax.scatter(np.full(len(v), x), v, s=10, color=COLORS[cohort], edgecolor='white', linewidth=0.5,
                       zorder=3)
        ax.axvline(1.7, color='lightgrey', linewidth=0.8)
        ax.set_xticks(list(positions.values()), list(positions.keys()))
        p = {c: stats[(stats['Model'] == model) & (stats['Parameter'] == param) &
                      (stats['Diffusion Time'] == dt) & (stats['Metabolite'] == metab) &
                      (stats['Comparison'] == c)]['p'].iloc[0] for _, _, c in PAIRS}
        ax.set_title(f'{metab} — {row_label(model, param, dt)}\n♂ p={p[PAIRS[0][2]]:.3f}   ♀ p={p[PAIRS[1][2]]:.3f}')
        ax.spines[['top', 'right']].set_visible(False)
    for ax in axes.flat[len(best):]:
        ax.set_visible(False)
    fig.suptitle(title)
    fig.subplots_adjust(left=0.07, right=0.99, top=0.84, bottom=0.07, hspace=0.6, wspace=0.4)
    fig.savefig(path, dpi=300)
    plt.close(fig)


######## RUNS ########
results_folder.mkdir(parents=True, exist_ok=True)
fitted.to_csv(results_folder / 'subjects.csv')
values.to_csv(results_folder / 'fit_values_long.csv', index=False)
figure_design(fitted, results_folder / '00_design_cohorte.png')

for age in ['P10', 'P30']:
    for variant, excluded in variants.items():
        if excluded and not any(fitted.loc[s, 'Age'] == age for s in excluded if s in fitted.index):
            continue  # nothing excluded at this age, identical to 'all'
        data = values[(values['Age'] == age) & ~values['Subject'].isin(excluded)]
        out = results_folder / f'{age}_{variant}'
        out.mkdir(exist_ok=True)
        stats = group_stats(data)
        if stats['p'].notna().any():
            stats = permutation_fwer(data, stats)
        stats.insert(0, 'Variant', variant)
        stats.insert(0, 'Age', age)
        stats.to_csv(out / 'group_stats.csv', index=False)
        n = data.drop_duplicates('Subject')['Cohort'].value_counts().reindex(COHORTS, fill_value=0)
        print(f'===== {age}, {variant}: ' + ', '.join(f'{c} {n[c]}' for c in COHORTS) +
              f'; finite p {stats["p"].notna().sum()}, p<0.05 {(stats["p"] < 0.05).sum()}, '
              f'q<0.05 {(stats["q"] < 0.05).sum()}, q_global<0.05 {(stats["q_global"] < 0.05).sum()}, '
              f'p_fwer_all<0.05 {(stats.get("p_fwer_all", pd.Series(dtype=float)) < 0.05).sum()} =====')
        if stats['p'].notna().any():
            suffix = '' if variant == 'all' else f', sans sub-08/10/11'
            figure_heatmap(stats, f'dMRS — génotype par sexe, rats {age}{suffix} : mâles KI vs WT♂ | '
                                  f'femelles HTZ vs WT♀', out / f'01_heatmap_genotype_par_sexe_{age}.png')
            figure_top_effects(stats, data, f'Les 8 effets génotype les plus forts, rats {age}{suffix} '
                                            f'(Mann-Whitney par sexe)', out / '08_top_effets.png')
