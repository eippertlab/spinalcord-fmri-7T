#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Dice coefficient (EPI vs. ME-GRE cord segmentation) as the participant
selection criterion (Figure 2D, upper panel).

Reworked version of Fig_2D_dice_coeff.py. One value per participant.
  1. Selection check (independent groups, same session/protocol):
     screening participants later SELECTED for Dataset 2 (n = 16) vs. those
     NOT selected (n = 43), all from their Dataset 1 screening scan.
     (The original compared all 59 screening participants with the Dataset 2
     session, but the 16 selected people are in both groups, so the samples
     were not independent.)
  2. Stability check (paired, same 16 people):
     screening-session Dice vs. Dataset 2-session Dice.
The figure is unchanged in layout (screening vs. Dataset 2 session, with
lines connecting the same person); connections are now built from the ID
mapping instead of hard-coded row indices.

Original by Ulrike Horn, reworked 11/2026.
"""

import os
import numpy as np
import pandas as pd
import nibabel as nib
import seaborn as sns
import matplotlib.pyplot as plt
from scipy import stats

# Paths
main_path = '/data/pt_02661_raw/Heatpain/derivatives'
screening_path = '/data/pt_02616/data/derivatives'

color_lilac = [117/255, 112/255, 179/255]
color_lilac_bright = [188/255, 189/255, 220/255]

# screening participants with usable functional data
# (29 and 60: no functional images, 56: severe artifacts)
screening_ids = [s for s in range(1, 63) if s not in (29, 56, 60)]

# Dataset 2 participant -> screening ID
sspr_to_screening = {1: 1, 2: 15, 3: 3, 4: 32, 5: 9, 6: 17, 7: 22, 8: 19,
                     9: 12, 10: 48, 11: 43, 12: 41, 13: 46, 14: 57, 15: 59, 16: 58}
assert len(set(sspr_to_screening.values())) == 16
assert all(s in screening_ids for s in sspr_to_screening.values())
selected_ids = set(sspr_to_screening.values())


def dice_coefficient(image1, image2):
    intersection = np.sum(image1 * image2)
    return (2. * intersection) / (np.sum(image1) + np.sum(image2))


def dice_from_files(bold_file, megre_file):
    bold_bin = (nib.load(bold_file).get_fdata() > 0).astype(int)
    megre_bin = (nib.load(megre_file).get_fdata() > 0).astype(int)
    return dice_coefficient(bold_bin, megre_bin)


def hedges_g(x, y):
    n1, n2 = len(x), len(y)
    sp = np.sqrt(((n1 - 1) * np.var(x, ddof=1) + (n2 - 1) * np.var(y, ddof=1)) / (n1 + n2 - 2))
    return (np.mean(x) - np.mean(y)) / sp * (1 - 3 / (4 * (n1 + n2) - 9))


# -----------------------------------------------------------------------------
# Collect one Dice value per participant and session
# -----------------------------------------------------------------------------
rows = []
for s in screening_ids:
    sub_id = 'sub-{:03d}'.format(s)
    dc = dice_from_files(
        os.path.join(screening_path, sub_id, 'func', 'sosGREp3', 'MOCO_MEAN_deepseg_manual.nii.gz'),
        os.path.join(screening_path, sub_id, 'anat_t2s', 'MEGRE_RMS_MOCO_MEAN_seg_EPIspace_translation.nii.gz'))
    rows.append({'screening_id': s, 'session': 'screening', 'selected': s in selected_ids, 'dice': dc})

for sspr, s in sspr_to_screening.items():
    sub_id = 'sub-sspr{:02d}'.format(sspr)
    dc = dice_from_files(
        os.path.join(main_path, sub_id, 'func', 'second_level', 'MOCO_MEAN_deepseg_manual.nii.gz'),
        os.path.join(main_path, sub_id, 'anat_t2s', 'MEGRE_RMS_MOCO_MEAN_seg_EPIspace_translation.nii.gz'))
    rows.append({'screening_id': s, 'session': 'dataset2', 'selected': True, 'dice': dc})

df = pd.DataFrame(rows)
os.makedirs(os.path.join(main_path, 'results'), exist_ok=True)
df.to_csv(os.path.join(main_path, 'results', 'dice_selection_participant_level.csv'), index=False)

scr = df[df['session'] == 'screening']
sel = np.asarray(scr.loc[scr['selected'], 'dice'], dtype=float)
not_sel = np.asarray(scr.loc[~scr['selected'], 'dice'], dtype=float)
paired = df[df['selected']].pivot(index='screening_id', columns='session', values='dice').dropna()
x_scr = paired['screening'].values
x_ds2 = paired['dataset2'].values

# -----------------------------------------------------------------------------
# 1. Selection check: selected vs. not selected (screening session)
# -----------------------------------------------------------------------------
print('=== 1. Selected vs. not selected (screening session) ===')
print('All screening (n = {}): mean Dice {:.3f} (SD {:.3f})'.format(
    len(scr), scr['dice'].mean(), scr['dice'].std(ddof=1)))
print('Selected      (n = {}): mean Dice {:.3f} (SD {:.3f})'.format(len(sel), sel.mean(), sel.std(ddof=1)))
print('Not selected  (n = {}): mean Dice {:.3f} (SD {:.3f})'.format(len(not_sel), not_sel.mean(), not_sel.std(ddof=1)))
welch = stats.ttest_ind(sel, not_sel, equal_var=False)
ci = welch.confidence_interval(0.95)
print('Difference: {:.3f} [95% CI {:.3f}, {:.3f}]'.format(sel.mean() - not_sel.mean(), ci.low, ci.high))
print('Welch t({:.1f}) = {:.2f}, p = {:.3g}, Hedges g = {:.2f}'.format(
    welch.df, welch.statistic, welch.pvalue, hedges_g(sel, not_sel)))
mw = stats.mannwhitneyu(sel, not_sel, alternative='two-sided')
print('(Robustness) Mann-Whitney U = {:.0f}, p = {:.3g}'.format(mw.statistic, mw.pvalue))
print('Rank of selected participants within screening sample (1 = highest Dice):')
ranks = scr['dice'].rank(ascending=False).values[scr['selected'].values]
print(np.sort(ranks).astype(int))

# -----------------------------------------------------------------------------
# 2. Stability check: same 16 participants, screening vs. Dataset 2 session
# -----------------------------------------------------------------------------
print('\n=== 2. Screening vs. Dataset 2 session (same 16 participants) ===')
print('Screening session: mean Dice {:.3f} (SD {:.3f})'.format(x_scr.mean(), x_scr.std(ddof=1)))
print('Dataset 2 session: mean Dice {:.3f} (SD {:.3f})'.format(x_ds2.mean(), x_ds2.std(ddof=1)))
rel = stats.ttest_rel(x_ds2, x_scr)
d_z = np.mean(x_ds2 - x_scr) / np.std(x_ds2 - x_scr, ddof=1)
print('Paired t({}) = {:.2f}, p = {:.3g}, d_z = {:.2f}'.format(int(rel.df), rel.statistic, rel.pvalue, d_z))
r, p_r = stats.pearsonr(x_scr, x_ds2)
print('Across-session correlation: r = {:.2f}, p = {:.3g}'.format(r, p_r))

# -----------------------------------------------------------------------------
# Figure 
# -----------------------------------------------------------------------------
sns.set_context("poster")
sns.set_style("ticks")
jitter = 0.1
positions = [0.5, 0.75, 1.25, 2.25, 2.75, 3]  # violin, box, dots, dots, box, violin
width_violin = 0.8
width_box = 0.2

screening = scr.reset_index(drop=True).copy()
selected = df[df['session'] == 'dataset2'].reset_index(drop=True).copy()
screening['jitter'] = np.random.normal(loc=positions[2], scale=jitter, size=len(screening))
selected['jitter'] = np.random.normal(loc=positions[3], scale=jitter, size=len(selected))

fig, ax = plt.subplots(1, 1, figsize=(6, 10))
for values, pos, side, col in [(screening['dice'], positions[0], 'low', color_lilac_bright),
                               (selected['dice'], positions[5], 'high', color_lilac)]:
    v = ax.violinplot(values, positions=[pos], showmeans=False, showextrema=False,
                      showmedians=False, side=side, widths=width_violin)  # matplotlib >= 3.9
    for pc in v['bodies']:
        pc.set_facecolor(col)
        pc.set_edgecolor('black')
        pc.set_linewidth(1.2)
        pc.set_alpha(0.7)
for values, pos, col in [(screening['dice'], positions[1], color_lilac_bright),
                         (selected['dice'], positions[4], color_lilac)]:
    bp = sns.boxplot(ax=ax, x=np.repeat(pos, len(values)), y=values, color=col,
                     width=width_box, native_scale=True, showfliers=False)
for patch in ax.patches:
    r_, g_, b_, _ = patch.get_facecolor()
    patch.set_facecolor((r_, g_, b_, 0.7))

sns.scatterplot(ax=ax, data=screening, x='jitter', y='dice', color=color_lilac_bright,
                zorder=100, edgecolor='black', alpha=0.6, linewidth=1.2)
sns.scatterplot(ax=ax, data=selected, x='jitter', y='dice', color=color_lilac,
                zorder=100, edgecolor='black', alpha=0.6, linewidth=1.2)

# connect the same person across sessions (by ID, not by row position)
scr_by_id = screening.set_index('screening_id')
for _, row in selected.iterrows():
    s = row['screening_id']
    ax.plot([scr_by_id.loc[s, 'jitter'], row['jitter']], [scr_by_id.loc[s, 'dice'], row['dice']],
            color='gray', linewidth=1.0, linestyle='-', zorder=-1)

ax.set_xticks([0.5, 3.5])
ax.set_xticklabels(['screening', 'selection'])
ax.tick_params(axis='x', which='major', labelsize=25)
ax.set_ylim(0.6, 1)
sns.despine()
ax.set_xlabel('Dataset', fontsize=25)
ax.set_ylabel('Dice coefficient', fontsize=25)
plt.subplots_adjust(bottom=0.15, left=0.2)
fig.savefig(os.path.join(main_path, 'results', 'dice_coeff_dataset2_with_connections.svg'),
            transparent=True, bbox_inches='tight', format='svg')
plt.show()
