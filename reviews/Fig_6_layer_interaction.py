#!/usr/bin/env python3
"""
Figure 6 panel: laminar profile of sustained - phasic responses and the
response type x laminar compartment interaction (reviewer 2, major comment 1).

Per participant and left C6 laminar compartment:

    diff = mean(Block COPE) x SF_block  -  mean(Onset COPE) x SF_onset     (sustained - phasic)

with the scale factors from step 6 of 06_pnm_glm.sh (psc_scale_factors/scale_factors.tsv):
the baseline-to-peak height of one isolated event of each EV's duration, so both responses
are in the same (VasA) units. Averaging is linear, so this equals the lamina mean of a
voxelwise difference image (the earlier voxelwise_interaction.sh route) - no difference
images or randomise runs are needed.

Tests:
  - per lamina: one-sample t-test of diff against 0 (two-sided, Bonferroni over 4 laminae),
    Cohen's d, JZS BF10 (pingouin, r = 0.707)
  - interaction: diff(L5L6) - diff(L1L2) per participant against 0 (two-sided and
    one-sided > 0), Cohen's d, JZS BF10

The tests run for every dataset x input combination listed below; the figure is made for
one of them (fig_dataset, fig_input = the main analysis).

Outputs (results/layer_interaction/):
  layer_interaction_summary.csv                       interaction, all datasets x inputs
  layer_profile_tests_summary.csv                     per-lamina tests, all datasets x inputs
  layer_profile_participants_<dataset>_<input>.csv    one row per participant and lamina
  layer_profile_<fig_dataset>_<fig_input>.png/.svg    the figure panel

Run from Spyder (F5); set the lists below.
Needs numpy, scipy, pandas, nibabel, matplotlib, seaborn, pingouin.
"""
import os
import numpy as np
import pandas as pd
import nibabel as nib
import seaborn as sns
import matplotlib.pyplot as plt
import pingouin as pg
from scipy import stats

# -----------------------------------------------------------------------------
# Settings
# -----------------------------------------------------------------------------
main_path = '/data/pt_02661_raw/Heatpain/derivatives'
result_path = '/data/pt_02661_raw/Heatpain/manuscript/results/'
sf_file = os.path.join(main_path, 'psc_scale_factors', 'scale_factors.tsv')

datasets = ['both', 'dataset2', 'dataset3']
inputs = ['2mm_susan_vasa2',     # folder name after "<design>_design_" (main analysis)
          'no_smooth_vasa2']     # robustness (= within-lamina smoothing for lamina means)
fig_dataset, fig_input = 'both', '2mm_susan_vasa2'   # which combination goes into the figure
ev_of_interest = {'block': 1, 'onset': 1}   # cope1 = EV1 in both designs

layers = ['L1L2', 'L3L4', 'L5L6', 'L7ToL10']                    # superficial -> ventral
layer_names = ['superficial\n(I-II)', 'middle\n(III-IV)', 'deep\n(V-VI)', 'ventral\n(VII-X)']
sup, deep = 'L1L2', 'L5L6'
color_ventral = [5/255, 113/255, 176/255]
color_superficial = [252/255, 141/255, 89/255]
color_middle = [227/255, 74/255, 51/255]
color_deep = [179/255, 0/255, 0/255]
layer_colors = [color_superficial, color_middle, color_deep, color_ventral]

plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['font.family'] = 'Arial'

sns.set_context("talk")
sns.set_style("ticks")
os.makedirs(result_path, exist_ok=True)


# -----------------------------------------------------------------------------
# Scale factors (mean over the reference subjects)
# -----------------------------------------------------------------------------
sf_tab = pd.read_csv(sf_file, sep='\t')
sf_tab = sf_tab[sf_tab['variant'] == '2mm_susan']        # same design for no_smooth
sf = {}
for design, ev in ev_of_interest.items():
    rows = sf_tab[(sf_tab['design'] == design) & (sf_tab['ev'] == ev)]
    if rows.empty:
        raise ValueError('no scale factor for {} EV{} in {}'.format(design, ev, sf_file))
    sf[design] = rows['scale_factor'].mean()
print('Scale factors: block {:.4f}, onset {:.4f} (ratio {:.3f})'.format(
    sf['block'], sf['onset'], sf['block'] / sf['onset']))


def bf10(t, n):
    """Two-sided JZS Bayes factor (r = 0.707), as in Fig_6C_atlas_roi_analysis.py."""
    return float(pg.bayesfactor_ttest(t, nx=n, r=0.707))


# -----------------------------------------------------------------------------
# Lamina means per participant and tests, for one dataset and input
# -----------------------------------------------------------------------------
def analyse(dataset, inp):
    gdir = os.path.join(main_path, 'group_analysis', dataset)
    cope = {d: nib.load(os.path.join(gdir, '{}_design_{}'.format(d, inp), 'cope1_merged_cut.nii.gz')).get_fdata()
            for d in ('block', 'onset')}
    assert cope['block'].shape == cope['onset'].shape, 'block and onset differ in shape / participants'
    n = cope['block'].shape[3]

    rows = []
    for l in layers:
        mask = nib.load(os.path.join(gdir, 'masks', 'atlas_C6_{}_left_PAM50_cut.nii.gz'.format(l))).get_fdata() > 0.5
        assert mask.shape == cope['block'].shape[:3], 'mask and copes differ in shape'
        b = cope['block'][mask].mean(axis=0) * sf['block']       # one value per participant
        o = cope['onset'][mask].mean(axis=0) * sf['onset']
        rows.append(pd.DataFrame({'layer': l, 'participant_index': np.arange(n),
                                  'sustained': b, 'phasic': o, 'diff': b - o}))
    prof = pd.concat(rows, ignore_index=True)

    test_rows = []
    for l in layers:
        v = prof.loc[prof['layer'] == l, 'diff'].values
        res = stats.ttest_1samp(v, 0)
        test_rows.append(dict(dataset=dataset, input=inp, layer=l, n=n, mean=v.mean(),
                              ci95=stats.t.ppf(0.975, n - 1) * v.std(ddof=1) / np.sqrt(n),
                              t=res.statistic, p_two=res.pvalue,
                              p_bonf=min(res.pvalue * len(layers), 1.0),
                              d=v.mean() / v.std(ddof=1), BF10=bf10(res.statistic, n)))
    tests = pd.DataFrame(test_rows)

    d_vals = prof.loc[prof['layer'] == deep, 'diff'].values
    s_vals = prof.loc[prof['layer'] == sup, 'diff'].values
    inter = d_vals - s_vals
    ti = stats.ttest_1samp(inter, 0)
    inter_res = dict(dataset=dataset, input=inp, n=n,
                     deep_sustained_minus_phasic=d_vals.mean(),
                     superficial_sustained_minus_phasic=s_vals.mean(),
                     interaction_mean=inter.mean(), interaction_sd=inter.std(ddof=1),
                     d=inter.mean() / inter.std(ddof=1), t=ti.statistic, df=n - 1,
                     p_two=ti.pvalue,
                     p_one=stats.ttest_1samp(inter, 0, alternative='greater').pvalue,
                     BF10=bf10(ti.statistic, n))
    prof.to_csv(os.path.join(result_path, 'layer_profile_participants_{}_{}.csv'.format(dataset, inp)), index=False)
    return prof, tests, inter_res


all_tests, all_inter, fig_data = [], [], None
for dataset in datasets:
    for inp in inputs:
        if not os.path.isdir(os.path.join(main_path, 'group_analysis', dataset, 'block_design_' + inp)):
            print('skipping {} {}: folder not found'.format(dataset, inp))
            continue
        prof, tests, inter_res = analyse(dataset, inp)
        all_tests.append(tests)
        all_inter.append(inter_res)
        if (dataset, inp) == (fig_dataset, fig_input):
            fig_data = (prof, tests, inter_res)

tests_all = pd.concat(all_tests, ignore_index=True)
inter_all = pd.DataFrame(all_inter)
tests_all.to_csv(os.path.join(result_path, 'layer_profile_tests_summary.csv'), index=False)
inter_all.to_csv(os.path.join(result_path, 'layer_interaction_summary.csv'), index=False)

pd.set_option('display.width', 200)
print('\nPer-lamina tests (sustained - phasic against 0, Bonferroni x{}):'.format(len(layers)))
print(tests_all.drop(columns='ci95').round(4).to_string(index=False))
print('\nInteraction (deep - superficial):')
print(inter_all[['dataset', 'input', 'n', 'interaction_mean', 'd', 't', 'df', 'p_two', 'p_one', 'BF10']]
      .round(4).to_string(index=False))
print('\nWritten to', result_path)


# -----------------------------------------------------------------------------
# Figure: layers on the y-axis (superficial at the bottom), sustained - phasic on x
# -----------------------------------------------------------------------------
if fig_data is None:
    raise ValueError('figure combination {} {} was not analysed'.format(fig_dataset, fig_input))
prof, tests, r = fig_data
n = r['n']
tag = '{}_{}'.format(fig_dataset, fig_input)
fig, ax = plt.subplots(1, 1, figsize=(6, 4))
ax.axvline(0, color='0.5', lw=1, ls='--')
rng_jitter = np.random.default_rng(0)                  # fixed jitter -> reproducible figure
for i, (l, col) in enumerate(zip(layers, layer_colors)):
    v = prof.loc[prof['layer'] == l, 'diff'].values
    ax.scatter(v, i + rng_jitter.uniform(-0.15, 0.15, len(v)), s=25, color=col, alpha=0.6, linewidths=0)
ax.errorbar(tests['mean'], np.arange(len(layers)), xerr=tests['ci95'], color='black',
            marker='o', ms=8, lw=2, capsize=6, zorder=5)
ax.set_yticks(np.arange(len(layers)))
ax.set_yticklabels(layer_names, fontsize=12)
ax.set_ylim(-0.5, len(layers) - 0.5)
ax.set_xlabel('sustained - phasic\n(scaled VasA estimates)')
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

# interaction bracket between superficial and deep
i_sup, i_deep = layers.index(sup), layers.index(deep)
p = r['p_two']
p_txt = 'p = {:.3f}'.format(p) if p >= 0.001 else 'p < 0.001'
xb = ax.get_xlim()[1]
ax.plot([xb, xb * 1.04, xb * 1.04, xb], [i_sup, i_sup, i_deep, i_deep], color='black', lw=1.2, clip_on=False)
ax.text(xb * 1.06, (i_sup + i_deep) / 2, 'interaction\nt({}) = {:.2f}\n{}\nBF$_{{10}}$ = {:.1f}'
        .format(n - 1, r['t'], p_txt, r['BF10']), ha='left', va='center', fontsize=10, clip_on=False)
ax.set_xlim(right=xb)
plt.tight_layout()
for ext in ('png', 'svg'):
    fig.savefig(os.path.join(result_path, 'layer_profile_{}.{}'.format(tag, ext)),
                transparent=True, bbox_inches='tight', dpi=300)
plt.show()
