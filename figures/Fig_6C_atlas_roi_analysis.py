#!/usr/bin/env python3
"""
Figure 6B/C right panels: participant-level mean COPE per layer (left C6 atlas masks),
shown as horizontal boxplots with single-participant dots on top (box = IQR, line = median,
whiskers = 1.5 IQR). Refactored version of Fig_6C_atlas_roi_analysis.py.

Layers on the y-axis, bottom to top: superficial, middle, deep, ventral.
Asterisk: one-sample t-test against 0 per layer, Bonferroni-corrected for the 4 layers
(settings 'alternative' and 'correction' below).
Also prints the superficial vs deep paired test (two-tailed) and writes the values to CSV.

Run from Spyder (F5); all settings are below. Needs numpy, pandas, nibabel, scipy, matplotlib.
"""
import os
import numpy as np
import pandas as pd
import nibabel as nib
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from scipy import stats

# -----------------------------------------------------------------------------
# Settings
# -----------------------------------------------------------------------------
main_path = '/data/pt_02661_raw/Heatpain/derivatives'
result_path = '/data/pt_02661_raw/Heatpain/manuscript/results/'
dataset = 'both'
inp = '2mm_susan_vasa2'                  # folder name after "<design>_design_" (main analysis)
designs = {'block': 'Sustained response', 'onset': 'Phasic response'}
alpha = 0.05
alternative = 'greater'                   # 'greater' (one-tailed, > 0) or 'two-sided'
correction = 'bonferroni'                 # 'bonferroni' (x number of layers) or None
xlabel = 'Individual mean beta value'
file_format = 'svg'                       # svg or png

plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['font.family'] = 'Arial'

# bottom to top
layers = ['L1L2', 'L3L4', 'L5L6', 'L7ToL9']
layer_names = ['superficial\n(I-II)', 'middle\n(III-IV)', 'deep\n(V-VI)', 'ventral\n(VII-IX)']
layer_colors = [[252/255, 141/255, 89/255], [227/255, 74/255, 51/255],
                [179/255, 0/255, 0/255], [5/255, 113/255, 176/255]]


# -----------------------------------------------------------------------------
def layer_means(design):
    gdir = os.path.join(main_path, 'group_analysis', dataset)
    cope = nib.load(os.path.join(gdir, '{}_design_{}'.format(design, inp),
                                 'cope1_merged_cut.nii.gz')).get_fdata()
    out = {}
    for layer in layers:
        mask = nib.load(os.path.join(gdir, 'masks', 'atlas_C6_{}_left_PAM50_cut.nii.gz'
                                     .format(layer))).get_fdata() > 0.5
        out[layer] = cope[mask].mean(axis=0)          # one value per participant
    return pd.DataFrame(out)


if __name__ == '__main__':
    plt.rcParams.update({'font.size': 13})
    rng = np.random.default_rng(0)                    # fixed jitter
    
    for design, title in designs.items():
        df = layer_means(design)
        n = len(df)
        rows = []
        for layer in layers:
            v = df[layer].values
            t1 = stats.ttest_1samp(v, 0, alternative=alternative)
            ci = stats.t.ppf(0.975, n - 1) * v.std(ddof=1) / np.sqrt(n)
            rows.append(dict(layer=layer, n=n, mean=v.mean(), ci95=ci, t=t1.statistic,
                             p=t1.pvalue, d=v.mean() / v.std(ddof=1)))
        tests = pd.DataFrame(rows)
        k = len(layers) if correction == 'bonferroni' else 1
        tests['p_corr'] = np.minimum(tests['p'] * k, 1)
        sd = stats.ttest_rel(df['L1L2'], df['L5L6'])
        diff = df['L1L2'] - df['L5L6']
        print('\n{} ({}, {}; {}, correction: {}):'.format(title, dataset, inp, alternative, correction))
        print(tests.round(4).to_string(index=False))
        print('superficial vs deep (two-tailed): t({}) = {:.2f}, p = {:.4f}, d = {:.2f}'
              .format(n - 1, sd.statistic, sd.pvalue, diff.mean() / diff.std(ddof=1)))
        df.to_csv(os.path.join(result_path, 'atlas_roi_single_sub_data_{}_{}_{}.csv'
                               .format(design, dataset, inp)), index=False)
        tests.to_csv(os.path.join(result_path, 'atlas_roi_tests_{}_{}_{}.csv'
                                  .format(design, dataset, inp)), index=False)

        fig, ax = plt.subplots(1, 1, figsize=(5.5, 5))
        ax.axvline(0, color='0.5', lw=1, ls='--')
        bp = ax.boxplot([df[layer].values for layer in layers], positions=np.arange(len(layers)),
                        vert=False, widths=0.5, patch_artist=True, showfliers=False,
                        medianprops=dict(color='black', lw=2),
                        whiskerprops=dict(color='black'), capprops=dict(color='black'))
        for box, col in zip(bp['boxes'], layer_colors):
            box.set_facecolor(col)
            box.set_edgecolor('black')
        for i, (layer, col) in enumerate(zip(layers, layer_colors)):
            v = df[layer].values
            ax.scatter(v, i + rng.uniform(-0.15, 0.15, len(v)), s=20, color='.3',
                       linewidths=0, zorder=3)
        if design == 'block':
            ax.xaxis.set_major_locator(MultipleLocator(1))
        else:
            ax.xaxis.set_major_locator(MultipleLocator(2))
        x_star = ax.get_xlim()[1]
        for i, p in enumerate(tests['p_corr']):
            if p < alpha:
                ax.text(x_star, i, '*', ha='left', va='center', fontsize=20, clip_on=False)
        ax.set_yticks(np.arange(len(layers)))
        ax.set_yticklabels(layer_names, fontsize=12)
        ax.set_ylim(-0.5, len(layers) - 0.5)
        ax.set_xlabel(xlabel)
        ax.set_title(title, fontsize=13)
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        plt.tight_layout()
        out = os.path.join(result_path, 'atlas_left_cope_boxplot_{}_{}_{}.{}'.format(design, dataset, inp,
                                                                                    file_format))
        fig.savefig(out, transparent=True, format=file_format,
                    dpi=300 if file_format == 'png' else None)
        print('saved', out)
        plt.show()
