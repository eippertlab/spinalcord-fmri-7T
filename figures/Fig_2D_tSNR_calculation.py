#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
tSNR as a validation of participant selection (Figure 2D)
Corrected version: all stats are now computed on one value per participant
(mean raw tSNR within the PAM50 cord mask), not on voxels of a group-average map

Two analyses:
    1. Selection check (independent groups, same session):
        screening participants later selected vs those not selected
    2. Stability check (paired, same 16 people):
        screening session tSNR vs Dataset 2 tSNR (first 100 volumes of run 1, 
                                                  matching the screening scan)
    
@author: uhorn
"""

import os
import numpy as np
import pandas as pd
import nibabel as nib
from scipy import stats

# -----------------------------------------------------------------------------
# Paths
# -----------------------------------------------------------------------------
screening_path = '/data/pt_02616/data/derivatives'
heatpain_path = '/data/pt_02661_raw/Heatpain/derivatives'
sct_path = '/data/u_uhorn_software/sct_6.1'
out_file = os.path.join(heatpain_path, 'results', 'tsnr_selection_participant_level.csv')

# -----------------------------------------------------------------------------
# Participants
# -----------------------------------------------------------------------------
screening_ids = [s for s in range(1, 63) if s not in (29, 56, 60)]
# mapping heatpain to screening
sspr_to_screening = {1: 1, 2: 15, 3: 3, 4: 32, 5: 9, 6: 17, 7: 22, 8: 19,
                     9: 12, 10: 48, 11: 43, 12: 41, 13: 46, 14: 57, 15: 59, 16: 58}

assert len(set(sspr_to_screening.values())) == 16
assert all(s in screening_ids for s in sspr_to_screening.values())

selected_screening_ids = set(sspr_to_screening.values())

# -----------------------------------------------------------------------------
# Mask: PAM50 cord, restricted to z-range covered by all screening data
# -----------------------------------------------------------------------------
mask_img = nib.load(os.path.join(sct_path, 'data', 'PAM50', 
                                 'template', 'PAM50_cord.nii.gz')).get_fdata()
mask = mask_img > 0.5
mask[:, :, 855:] = 0
mask[:, :, :785] = 0


def mean_tsnr(fname):
    """Mean tSNR within the cord mask for one participant's template-space map"""
    img = nib.load(fname).get_fdata()
    vals = img[mask]
    vals = vals[np.isfinite(vals)] # tsnr=mean/sd --> can be inf/nan
    return np.mean(vals)


def hedges_g(x, y):
    n1, n2 = len(x), len(y)
    sp = np.sqrt(((n1 - 1) * np.var(x, ddof=1) + (n2 - 1) * np.var(y, ddof=1)) / (n1 + n2 - 2))
    return (np.mean(x) - np.mean(y)) / sp * (1 - 3 / (4 * (n1 + n2) - 9))


# -----------------------------------------------------------------------------
# Collect one value per participant
# -----------------------------------------------------------------------------
rows = []
for s in screening_ids:
    f = os.path.join(screening_path, 'sub-{:03d}'.format(s), 'func', 'sosGREp3',
                     'bold_tsnr_templatespace.nii.gz')
    rows.append({'screening_id': s, 'session': 'screening',
                'selected': s in selected_screening_ids, 'tsnr': mean_tsnr(f)})

for sspr, s in sspr_to_screening.items():
    f = os.path.join(heatpain_path, 'sub-sspr{:02d}'.format(sspr), 'func', 'run-1',
                     'bold_100_tsnr_templatespace.nii.gz')
    rows.append({'screening_id': s, 'session': 'dataset2',
                'selected': True, 'tsnr': mean_tsnr(f)})
    
df = pd.DataFrame(rows)
os.makedirs(os.path.dirname(out_file), exist_ok=True)
df.to_csv(out_file, index=False)

screen = df[df['session'] == 'screening']
selec = screen[screen['selected']]['tsnr'].values
not_selec = screen[~screen['selected']]['tsnr'].values

# -----------------------------------------------------------------------------
# 1. Selected vs not selected (within screening session)
# -----------------------------------------------------------------------------
print('=== 1. Selected vs not selected (screening session) ===')
print('All screening (n = {}): mean tSNR {:.2f} (SD {:.2f})'.format(
    len(screen), screen['tsnr'].mean(), screen['tsnr'].std(ddof=1)))
print('Selected (n = {}): mean tSNR {:.2f} (SD {:.2f})'.format(
    len(selec), selec.mean(), selec.std(ddof=1)))
print('Not selected (n = {}): mean tSNR {:.2f} (SD {:.2f})'.format(
    len(not_selec), not_selec.mean(), not_selec.std(ddof=1)))


diff = selec.mean() - not_selec.mean()
perc = diff / not_selec.mean() * 100
welch = stats.ttest_ind(selec, not_selec, equal_var=False)
ci = welch.confidence_interval(0.95)
print('Difference: {:.2f} [95% CI {:.2f}, {:.2f}], i.e. {:.1f}% higher in selected'.format(
    diff, ci.low, ci.high, perc))
print('Welch t({:.1f} = {:.2f}), p = {:.3g}, Hedges g = {:.2f}'.format(
    welch.df, welch.statistic, welch.pvalue, hedges_g(selec, not_selec)))
mw = stats.mannwhitneyu(selec, not_selec, alternative='two-sided')
print('Robustness check: Mann-Whitney U = {:.0f}, p = {:.3g}'.format(
    mw.statistic, mw.pvalue))

# -----------------------------------------------------------------------------
# 2. Stability check: same 16 participants, screening vs Dataset2 session
# -----------------------------------------------------------------------------
print('=== 2. Screening vs Dataset 2 session (same 16 participants) ===')
paired = df[df['selected']].pivot(index='screening_id', columns='session', values='tsnr')
paired = paired.dropna()

x_scr, x_ds2 = paired['screening'].values, paired['dataset2'].values
print('Screening session: mean tSNR {:.2f} (SD {:.2f})'.format(x_scr.mean(), x_scr.std(ddof=1)))
print('Dataset2 session: mean tSNR {:.2f} (SD {:.2f})'.format(x_ds2.mean(), x_ds2.std(ddof=1)))
rel = stats.ttest_rel(x_ds2, x_scr)
d_z = np.mean(x_ds2 - x_scr) / np.std(x_ds2 - x_scr, ddof=1)
print('Paired t({}) = {:.2f}, p = {:.3g}, d_z = {:.2f}'.format(
    int(rel.df), rel.statistic, rel.pvalue, d_z))
r, p_r = stats.pearsonr(x_scr, x_ds2)
print('Across-session correlation: r = {:.2f}, p = {:.3g}'.format(r, p_r))


