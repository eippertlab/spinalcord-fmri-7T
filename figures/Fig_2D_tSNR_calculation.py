#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Mar 18 13:31:17 2025

@author: uhorn
"""

import os
import numpy as np
import nibabel as nib
from scipy.stats import levene, ttest_ind

dataset1_path = '/data/pt_02616/data/derivatives/group_analysis/'
dataset2_path = '/data/pt_02661_raw/Heatpain/derivatives/group_analysis'
sct_path = '/data/u_uhorn_software/sct_6.1'

raw_tsnr1_file = os.path.join(dataset1_path, 
                         'Raw_tsnr_all_subs_sosGREp3_mean.nii.gz')

raw_tsnr2_file = os.path.join(dataset2_path, 
                         'Raw_tsnr_100_all_subs_dataset1_mean.nii.gz')

raw_tsnr1 = nib.load(raw_tsnr1_file)
raw_tsnr1_img = raw_tsnr1.get_fdata()

raw_tsnr2 = nib.load(raw_tsnr2_file)
raw_tsnr2_img = raw_tsnr2.get_fdata()

cord_mask = os.path.join(sct_path, 'data', 'PAM50', 
                         'template', 'PAM50_cord.nii.gz')
mask = nib.load(cord_mask)
mask_img = mask.get_fdata()

# cutting dataset1
mask_img[:, :, 855:] = 0
mask_img[:, :, :785] = 0

tsnr_values1 = raw_tsnr1_img[mask_img == 1]
tsnr_values2 = raw_tsnr2_img[mask_img == 1]

# Stats
raw_mean1 = np.mean(tsnr_values1)
raw_mean2 = np.mean(tsnr_values2)

print("The mean tSNR in the cord in dataset 1 is {}".format(round(raw_mean1, 3)))
print("The SD of tSNR in dataset 1 is {}".format(round(np.std(tsnr_values1), 3)))
print("The mean tSNR in the cord in dataset 2 is {}".format(round(raw_mean2, 3)))
print("The SD of tSNR in dataset 2 is {}".format(round(np.std(tsnr_values2), 3)))

stat, p_value = levene(tsnr_values1, tsnr_values2)
if p_value < 0.05:
    print('Variances are not equal, p-value: {}'.format(round(p_value,3)))
    equal_var = False
else:
    print('Variances are equal, p-value: {}'.format(round(p_value,3)))
    equal_var = True
t_test = ttest_ind(tsnr_values1, tsnr_values2, 
                   alternative='less', equal_var=equal_var)
print('T value: {}'.format(round(t_test.statistic, 3)))
print('p value: {}'.format(t_test.pvalue))
print('DF: {}'.format(round(t_test.df, 3)))

# Calculate Cohen's d manually
n1, n2 = len(tsnr_values1), len(tsnr_values2)
var1, var2 = np.var(tsnr_values1, ddof=1), np.var(tsnr_values2, ddof=1)
sp = np.sqrt(((n1 - 1) * var1 + (n2 - 1) * var2) / (n1 + n2 - 2))
cohens_d = (np.mean(tsnr_values1) - np.mean(tsnr_values2)) / sp
print('Cohens D: {}'.format(round(cohens_d, 3)))
