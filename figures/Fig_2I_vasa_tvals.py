#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Sensitivity gain from vascular autorescaling (VasA), Figure 2I.

Reworked version of Fig_2I_vasa_tvals.py. The original ran a paired t-test
across voxels (voxels are not independent) and used only voxels significant
in BOTH maps (selection bias). Following Kazan et al. (2016, NeuroImage), the
gain is now reported as:

  1. Voxel-wise t-value comparison (descriptive): scatter of all voxels in the
     target ROI (C6 left dorsal horn), percent t-increase = regression slope.
  2. Suprathreshold voxel counts and peak t with vs. without VasA
     (from the existing randomise outputs in the same ROI).
  3. Significant voxels, selected on the map without VasA

Original by Ulrike Horn, reworked 11/2026.
"""

import os
import numpy as np
import pandas as pd
import nibabel as nib
import seaborn as sns
import matplotlib.pyplot as plt
from scipy import stats

# -----------------------------------------------------------------------------
# Settings
# -----------------------------------------------------------------------------
data_path = '/data/pt_02661_raw/Heatpain/derivatives/group_analysis'
result_path = '/data/pt_02661_raw/Heatpain/manuscript/results/'
os.makedirs(result_path, exist_ok=True)

dataset = 'both'
design = 'block'
roi = 'dh_left_C6'
n_boot = 10000
rng = np.random.default_rng(2026)

paths = {'without': os.path.join(data_path, dataset, design + '_design_2mm_susan'),
         'vasa': os.path.join(data_path, dataset, design + '_design_2mm_susan_vasa2')}

plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['font.family'] = 'Arial'

def load(path):
    return nib.load(path).get_fdata()


# ROI mask (the one randomise used, already cut to the analysis window)
mask = load(os.path.join(paths['vasa'], roi, roi + '_cut.nii.gz')) > 0
mask_check = load(os.path.join(paths['without'], roi, roi + '_cut.nii.gz')) > 0
assert np.array_equal(mask, mask_check), 'ROI masks differ between analyses'
print('ROI {}: {} voxels'.format(roi, mask.sum()))

# -----------------------------------------------------------------------------
# 1. Voxel-wise t-values, all ROI voxels (descriptive)
# -----------------------------------------------------------------------------
t = {k: load(os.path.join(p, roi, 'cope1_tstat1.nii.gz'))[mask] for k, p in paths.items()}
p_unc = {k: 1 - load(os.path.join(p, roi, 'cope1_tfce_p_tstat1.nii.gz'))[mask] for k, p in paths.items()}
p_fwe = {k: 1 - load(os.path.join(p, roi, 'cope1_tfce_corrp_tstat1.nii.gz'))[mask] for k, p in paths.items()}

fit = stats.linregress(t['without'], t['vasa'])
print('\n=== 1. Voxel-wise t-values (all {} ROI voxels) ==='.format(mask.sum()))
print('Mean t without VasA: {:.2f}, with VasA: {:.2f}'.format(t['without'].mean(), t['vasa'].mean()))
print('Regression slope (VasA on without): {:.3f} -> {:+.1f}% t-score change '
      '(intercept {:.2f}, R2 = {:.2f})'.format(fit.slope, (fit.slope - 1) * 100, fit.intercept, fit.rvalue ** 2))
print('Voxels with higher t under VasA: {:.1f}%'.format(np.mean(t['vasa'] > t['without']) * 100))
print('(Descriptive only: voxels are spatially dependent, so no voxel-wise test.)')

# -----------------------------------------------------------------------------
# 2. Suprathreshold voxel counts and peak t
# -----------------------------------------------------------------------------
print('\n=== 2. Suprathreshold voxels in {} ==='.format(roi))
rows = []
for k in ['without', 'vasa']:
    rows.append({'analysis': k,
                 'peak_t': t[k].max(),
                 'n_p<0.05_unc': int(np.sum(p_unc[k] < 0.05)),
                 'n_p<0.01_unc': int(np.sum(p_unc[k] < 0.01)),
                 'n_p<0.05_FWE': int(np.sum(p_fwe[k] < 0.05)),
                 'min_p_FWE': p_fwe[k].min()})
counts = pd.DataFrame(rows).set_index('analysis')
print(counts.to_string(float_format=lambda v: '{:.4g}'.format(v)))
for col in ['n_p<0.05_unc', 'n_p<0.01_unc', 'n_p<0.05_FWE']:
    a, b = counts.loc['without', col], counts.loc['vasa', col]
    change = '{:+.0f}%'.format((b - a) / a * 100) if a > 0 else 'n/a (0 without VasA)'
    print('{}: {} -> {} ({})'.format(col, a, b, change))

# -----------------------------------------------------------------------------
# 3. Participant level: ROI mean COPE per participant
# -----------------------------------------------------------------------------
copes = {k: load(os.path.join(p, 'cope1_merged_cut.nii.gz')) for k, p in paths.items()}
assert copes['vasa'].shape == copes['without'].shape, 'Different participants in the two analyses?'
roi_means = {k: np.array([c[..., i][mask].mean() for i in range(c.shape[3])]) for k, c in copes.items()}
n = len(roi_means['vasa'])


def group_t(x):
    return x.mean() / x.std(ddof=1) * np.sqrt(len(x))


def cv(x):
    return x.std(ddof=1) / x.mean()


boot_dt, boot_ratio, boot_dcv = [], [], []
for _ in range(n_boot):
    idx = rng.integers(0, n, n)  # resample participants, same ones for both analyses
    tw, tv = group_t(roi_means['without'][idx]), group_t(roi_means['vasa'][idx])
    boot_dt.append(tv - tw)
    boot_ratio.append(tv / tw)
    boot_dcv.append(cv(roi_means['vasa'][idx]) - cv(roi_means['without'][idx]))


def ci(x):
    return np.percentile(x, [2.5, 97.5])


tw, tv = group_t(roi_means['without']), group_t(roi_means['vasa'])
print('\n=== 3. Participant level: mean COPE in {} (n = {}) ==='.format(roi, n))
print('ROI-level group t without VasA: t({}) = {:.2f}, p = {:.3g}'.format(
    n - 1, tw, stats.ttest_1samp(roi_means['without'], 0, alternative='greater').pvalue))
print('ROI-level group t with VasA:    t({}) = {:.2f}, p = {:.3g}'.format(
    n - 1, tv, stats.ttest_1samp(roi_means['vasa'], 0, alternative='greater').pvalue))
lo, hi = ci(boot_dt)
print('Difference in t: {:+.2f} [95% bootstrap CI {:.2f}, {:.2f}]'.format(tv - tw, lo, hi))
lo, hi = ci(boot_ratio)
print('Relative change in t: {:+.1f}% [95% CI {:+.1f}%, {:+.1f}%]'.format(
    (tv / tw - 1) * 100, (lo - 1) * 100, (hi - 1) * 100))
print('Bootstrap: proportion of resamples with higher t under VasA: {:.3f}'.format(np.mean(np.array(boot_dt) > 0)))
cw, cvv = cv(roi_means['without']), cv(roi_means['vasa'])
lo, hi = ci(boot_dcv)
print('Between-subject CV: {:.2f} -> {:.2f} (difference {:+.2f}, 95% CI {:.2f}, {:.2f})'.format(
    cw, cvv, cvv - cw, lo, hi))
print('Correlation of ROI means with vs. without VasA: r = {:.2f}'.format(
    stats.pearsonr(roi_means['without'], roi_means['vasa'])[0]))

# -----------------------------------------------------------------------------
# 4. Significant voxels, selected on the map WITHOUT VasA only (conservative:
#    regression to the mean works against VasA). Main threshold fixed a priori:
#    p < 0.01 uncorrected; p < 0.05 uncorrected and TFCE-FWE p < 0.05 shown as 
#    a sensitivity check.
# -----------------------------------------------------------------------------
print('\n=== 4. Voxels significant WITHOUT VasA (selection independent of VasA map) ===')
roi_idx = np.flatnonzero(mask.ravel())
selections = [('p < 0.01 uncorrected', p_unc['without'] < 0.01, True),
('p < 0.05 uncorrected', p_unc['without'] < 0.05, False),
('p < 0.05 TFCE-FWE', p_fwe['without'] < 0.05, False)]
for label, sel_vox, is_main in selections:
    print('{}{} ({} voxels){}'.format('' if is_main else '(sensitivity) ', label, sel_vox.sum(),
                                      '  <-- main' if is_main else ''))
    if sel_vox.sum() < 2:
        print('  too few voxels, skipped')
        continue
    tw_v, tv_v = t['without'][sel_vox], t['vasa'][sel_vox]
    
    print('   voxel-wise mean t: {:.2f} -> {:.2f} ({:+.1f}%), higher with VasA in {:.0f}% of voxels'.format(
    tw_v.mean(), tv_v.mean(), (tv_v.mean() / tw_v.mean() - 1) * 100, np.mean(tv_v > tw_v) * 100))

# -----------------------------------------------------------------------------
# Figure: all ROI voxels; voxels surviving TFCE-FWE correction (p < 0.05) highlighted
# -----------------------------------------------------------------------------
sns.set_context('poster')
sns.set_style('ticks')
fwe_v = p_fwe['vasa'] < 0.05
fwe_w = p_fwe['without'] < 0.05
groups = [
          (~fwe_v & fwe_w, 'pFWE < 0.05 (only without VasA)', 'tab:blue', 60),
          (fwe_v & ~fwe_w, 'pFWE < 0.05 (only with VasA)', 'tab:red', 60),
          (fwe_v & fwe_w, 'pFWE < 0.05 (both)', 'black', 60),
          (~fwe_v & ~fwe_w, 'pFWE >= 0.05', 'lightgray', 40)]

fig, ax = plt.subplots(1, 1, figsize=(6, 7))
for sel_vox, label, col, size in groups:
    if sel_vox.any():
        ax.scatter(t['without'][sel_vox], t['vasa'][sel_vox], s=size, c=col, edgecolors='black',
                   linewidths=0.5, alpha=0.6, label='{} (n = {})'.format(label, sel_vox.sum()))
ax.legend(frameon=False, fontsize=12, loc='upper left')
lims = [min(t['without'].min(), t['vasa'].min()) - 0.3, max(t['without'].max(), t['vasa'].max()) + 0.3]
ax.plot(lims, lims, ls='--', c='.3', lw=1.5)
xx = np.array(lims)
#ax.plot(xx, fit.intercept + fit.slope * xx, c='black', lw=2)
ax.set_xlim(lims)
ax.set_ylim(lims)
ticks = [v for v in plt.MultipleLocator(1).tick_values(*lims) if lims[0] <= v <= lims[1]]
ax.set_xticks(ticks)
ax.set_yticks(ticks)
ax.set_aspect('equal', 'box')
ax.set_xlabel('T-values without VasA', fontsize=25)
ax.set_ylabel('T-values with VasA', fontsize=25)
sns.despine()
plt.tight_layout()
fig.savefig(os.path.join(result_path, 'vasa_tvalues_scatter_all_voxels_{}_{}.svg'.format(design, roi)),
            transparent=True, bbox_inches='tight', format='svg')
plt.show()


fwe_v = p_fwe['vasa'] < 0.05
fwe_w = p_fwe['without'] < 0.05
print('\n=== Figure 2I voxel groups (TFCE-FWE p < 0.05) ===')
print('Voxels in {}: {}'.format(roi, mask.sum()))
print('FWE significant in both:          {}'.format(np.sum(fwe_v & fwe_w)))
print('FWE significant with VasA only:   {}'.format(np.sum(fwe_v & ~fwe_w)))
print('FWE significant without VasA only: {}'.format(np.sum(~fwe_v & fwe_w)))
print('Not significant in either:        {}'.format(np.sum(~fwe_v & ~fwe_w)))
print('Total FWE with VasA: {}, without VasA: {}'.format(fwe_v.sum(), fwe_w.sum()))