import os
import numpy as np
import pandas as pd
import nibabel as nib
import seaborn as sns
import matplotlib.pyplot as plt
import pingouin as pg
from scipy.stats import ttest_1samp, ttest_rel, shapiro, wilcoxon

main_path = '/data/pt_02661_raw/Heatpain/derivatives'
result_path = os.path.join(main_path, 'results')

color_ventral = [5/255, 113/255, 176/255]
color_superficial = [252/255, 141/255, 89/255]
color_middle = [227/255, 74/255, 51/255]
color_deep = [179/255, 0/255, 0/255]

sns.set_context("talk")
sns.set_style("ticks")

my_color = 'black'

design = 'onset'  # block onset
smooth = 'no_smooth'  # 2mm_susan no_smooth
dataset = 'both'  # dataset2 dataset3 both
variant = 'vasa2_lsm2x2x2'

atlas_names = ['L7ToL10', 'L5L6', 'L3L4', 'L1L2']

df = pd.DataFrame([])
analysis_dir = os.path.join(main_path, 'group_analysis', dataset, 
                            design + '_design_' + smooth + '_' + variant)

cope_file = os.path.join(analysis_dir, 'cope1_merged_cut.nii.gz')
cope = nib.load(cope_file)
cope_img = cope.get_fdata()

for atlas in atlas_names:
    
    atlas_file = os.path.join(analysis_dir, 'atlas_C6_' + atlas + '_left_PAM50',
                              'atlas_C6_' + atlas + '_left_PAM50_cut.nii.gz')
    mask = nib.load(atlas_file)
    mask_img = mask.get_fdata()
    
    avg_values = []
    for sub in range(cope_img.shape[3]):
        sub_cope = cope_img[:, :, :, sub]
        avg_sub = np.mean(sub_cope[mask_img > 0])
        avg_values.append(avg_sub)
    
    tmp = pd.DataFrame({atlas: avg_values})
    df = pd.concat([df, tmp], axis=1)

df = df.reset_index()
melted = df.melt(var_name='Atlas', value_name='avg_cope', id_vars='index')
df.to_csv(os.path.join(result_path, 'atlas_roi_single_sub_data_{}_{}_{}_{}.csv'.format(dataset, design, smooth, variant)), index=None)

# one sample t-test against 0, Bonferroni corrected
n_tests = len(atlas_names)
for atlas in atlas_names:
    print('Test for {} > 0:'.format(atlas))
    data = melted[melted['Atlas']==atlas]['avg_cope']
    print('Normality (Shapiro Wilk): {}'.format(shapiro(data)))
    res = ttest_1samp(data, 0, alternative='greater')
    p_bonf = min(res.pvalue * n_tests, 1.0)
    print('t({}) = {:.3f}, p_uncorr = {:.4g}, p_bonf = {:.4g}'.format(
        len(data) - 1, res.statistic, res.pvalue, p_bonf))
    mean_diff = np.mean(data) - 0
    std_dev = np.std(data, ddof=1)
    cohen_d_value = mean_diff/std_dev
    print('Cohens D: {}'.format(cohen_d_value))
    # Bayes factor (one sided)
    bf10 = float(pg.bayesfactor_ttest(res.statistic, nx=len(data), r=0.707))
    print('BF10 = {:.3g}, B01 = {:.3g}'.format(bf10, 1/bf10))
    # Wilcoxon as robustness check when normality fails
    res_w = wilcoxon(data, alternative='greater')
    p_bonf_w = min(res_w.pvalue * n_tests, 1.0)
    n_nonzero = np.count_nonzero(data)
    rank_biserial = 2 * res_w.statistic / (n_nonzero * (n_nonzero + 1) / 2) -1
    print('Wilcoxon: W = {:.1f}, n = {}, p_uncorr = {:.4g}, p_bonf = {:.4g}'.format(
        res_w.statistic, len(data), res_w.pvalue, p_bonf_w))
    print('rank biserial r = {:.3f}'.format(rank_biserial))


print('Test for L1L2 different from L5L6:')
differences = melted[melted['Atlas']=='L1L2']['avg_cope'].values - melted[melted['Atlas']=='L5L6']['avg_cope'].values
print('Normality of differences (Shapiro-Wilk): {}'.format(shapiro(differences)))
res_rel = (ttest_rel(melted[melted['Atlas']=='L1L2']['avg_cope'], 
                     melted[melted['Atlas']=='L5L6']['avg_cope']))
print(res_rel)
mean_diff = np.mean(differences)
std_dev = np.std(differences, ddof=1)
cohen_d_value = mean_diff/std_dev
print('Cohens D_z: {}'.format(cohen_d_value))
bf10 = float(pg.bayesfactor_ttest(res_rel.statistic, nx=len(differences),
                                  paired=True, r=0.707))
print('BF10 = {:.3g}, B01 = {:.3g}'.format(bf10, 1/bf10))

color_order = [color_ventral, color_deep, color_middle, color_superficial]


fig, ax = plt.subplots(1, 1, figsize=(6, 5))
sns.boxplot(y='Atlas', x='avg_cope', data=melted, whis=[0, 100], width=0.6, hue='Atlas', palette=color_order)
sns.stripplot(y='Atlas', x='avg_cope', data=melted, size=5, color='.3', linewidth=0)
# plt.title('Individual mean cope in atlas ROI {}'.format(design))
plt.xlabel('Mean beta value')
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
plt.tight_layout()
fig.savefig(os.path.join(result_path, 'atlas_left_cope_avg_' + dataset + '_' +
                         design + '_' + smooth + '_' + variant + '.png'),
            transparent=True, format='png', bbox_inches='tight')
plt.show()

