#!/usr/bin/env python3
"""
Figure 6B with the per-layer randomise TFCE results built in.

For each layer (left C6 atlas masks) the ridge shows the distribution of the group t-values of
all voxels in that layer, in a light shade of the layer colour. The part of the distribution made
up of voxels that are TFCE-FWE significant in that layer's own randomise test
(cope1_tfce_corrp_tstat1 >= 1 - alpha) is filled in the full layer colour. Its area is the
fraction of significant voxels, because both curves use the same kernel and the same
normalisation (number of voxels in the layer). The label next to each ridge gives
"k/N vox, p_FWE = ..." (smallest FWE-corrected p in the layer).

Inputs per design and layer:
  group_analysis/<dataset>/<design>_design_<input>/atlas_C6_<layer>_PAM50/cope1_tstat1.nii.gz
  group_analysis/<dataset>/<design>_design_<input>/atlas_C6_<layer>_PAM50/cope1_tfce_corrp_tstat1.nii.gz
  group_analysis/<dataset>/masks/atlas_C6_<layer>_PAM50_cut.nii.gz
If the atlas folder has no cope1_tstat1, the t-map in PAM50_cord/ is used instead (as in the
original Fig_6B script).

Run from Spyder (F5); all settings are below. Needs numpy, pandas, nibabel, matplotlib.
"""
import os
import numpy as np
import nibabel as nib
import matplotlib.pyplot as plt

# -----------------------------------------------------------------------------
# Settings
# -----------------------------------------------------------------------------
main_path = '/data/pt_02661_raw/Heatpain/derivatives'
result_path = '/data/pt_02661_raw/Heatpain/manuscript/results/'

dataset = 'both'
inp = '2mm_susan_vasa2'          # folder name after "<design>_design_"
designs = {'block': 'Sustained', 'onset': 'Phasic'}
alpha_fwe = 0.05
bw_adjust = 0.5                           # as in the original ridgeplot (Scott's rule x 0.5)
xlim = (-2.5, 5.5)
my_color = 'black'
file_format = 'svg'                       # svg or png

plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['font.family'] = 'Arial'

# rows from top to bottom, as in the original figure
layers = [('L7ToL9_left', 'Ventral (VII-IX)', [5/255, 113/255, 176/255]),
          ('L5L6_left',    'Deep (V/VI)',      [179/255, 0/255, 0/255]),
          ('L3L4_left',    'Middle (III/IV)',  [227/255, 74/255, 51/255]),
          ('L1L2_left',    'Superficial (I/II)', [252/255, 141/255, 89/255])]


# -----------------------------------------------------------------------------
def load(path):
    return nib.load(path).get_fdata()


def layer_values(design, layer):
    gdir = os.path.join(main_path, 'group_analysis', dataset)
    ddir = os.path.join(gdir, '{}_design_{}'.format(design, inp))
    adir = os.path.join(ddir, 'atlas_C6_{}_PAM50'.format(layer))
    mask = load(os.path.join(gdir, 'masks', 'atlas_C6_{}_PAM50_cut.nii.gz'.format(layer))) > 0.5
    t_file = os.path.join(adir, 'cope1_tstat1.nii.gz')
    if not os.path.exists(t_file):
        t_file = os.path.join(ddir, 'PAM50_cord', 'cope1_tstat1.nii.gz')
    tmap = load(t_file)
    corrp = load(os.path.join(adir, 'cope1_tfce_corrp_tstat1.nii.gz'))
    assert tmap.shape == mask.shape == corrp.shape, \
        '{} {}: t-map, corrp and mask differ in shape'.format(design, layer)
    return tmap[mask], corrp[mask]


def kde_parts(t, sig, grid):
    """Density of all voxels and the share of it coming from significant voxels
    (same bandwidth and normalisation, so the second curve lies under the first)."""
    h = bw_adjust * t.std(ddof=1) * len(t) ** (-1 / 5)      # Scott's rule, 1-D
    k = np.exp(-0.5 * ((grid[:, None] - t[None, :]) / h) ** 2) / (h * np.sqrt(2 * np.pi))
    return k.sum(axis=1) / len(t), k[:, sig].sum(axis=1) / len(t)


def p_label(p):
    return 'p(FWE) = {:.3f}'.format(p) if p >= 0.001 else 'p(FWE) < 0.001'


# -----------------------------------------------------------------------------
if __name__ == '__main__':
    plt.rcParams.update({'font.size': 13, 'text.color': my_color, 'axes.labelcolor': my_color,
                         'xtick.color': my_color, 'axes.edgecolor': my_color})
    grid = np.linspace(xlim[0] - 1, xlim[1] + 1, 600)

    for design, title in designs.items():
        vals = [layer_values(design, layer) for layer, _, _ in layers]
        dens = [kde_parts(t, c >= 1 - alpha_fwe, grid) for t, c in vals]
        peak = max(d[0].max() for d in dens)
        step = 0.75 * peak                                   # vertical offset: ridges overlap

        fig, ax = plt.subplots(figsize=(9.5, 4.6))
        n_rows = len(layers)
        for i, ((layer, name, col), (t, c), (d_all, d_sig)) in enumerate(zip(layers, vals, dens)):
            base = (n_rows - 1 - i) * step
            z = 2 * i
            ax.fill_between(grid, base, base + d_all, color=col, alpha=0.3, lw=0, zorder=z)
            ax.fill_between(grid, base, base + d_sig, color=col, alpha=1.0, lw=0, zorder=z + 0.5)
            ax.plot(grid, base + d_all, color='black', lw=1, zorder=z + 1)
            ax.axhline(base, color=col, lw=0.6, zorder=z + 1)

            sig = c >= 1 - alpha_fwe
            p_min = 1 - c.max()
            txt = '{}/{} vox, {}'.format(sig.sum(), len(t), p_label(p_min)) if sig.any() \
                else 'n.s. ({})'.format(p_label(p_min))
            # labels outside the plot area (left: layer, right: TFCE result), at the ridge baseline
            trans = ax.get_yaxis_transform()
            ax.text(-0.02, base, name, transform=trans, ha='right', va='bottom', fontsize=10,
                    color=col, fontweight='bold', clip_on=False)
            ax.text(1.02, base, txt, transform=trans, ha='left', va='bottom', fontsize=10,
                    clip_on=False)
            print('{} {}: {}'.format(design, layer, txt.replace('$_{FWE}$', '_FWE')))
            if sig.any() and (~sig).any():
                print('    t of significant voxels: {:.2f} to {:.2f}; highest t of non-significant voxels: {:.2f} '
                      '({} non-significant voxels have t above the lowest significant t)'
                      .format(t[sig].min(), t[sig].max(), t[~sig].max(), int((t[~sig] > t[sig].min()).sum())))

        ax.axvline(0, color=my_color, lw=1, ls='--', zorder=30)
        ax.set_xlim(xlim)
        ax.set_ylim(-0.05 * step, (n_rows - 1) * step + 1.15 * peak)
        ax.set_yticks([])
        ax.set_xlabel('t-value')
        ax.set_title('{} response ({})'.format(title, inp), fontsize=12)
        for s in ('top', 'right', 'left'):
            ax.spines[s].set_visible(False)
        fig.text(0.99, 0.005, 'dark fill: voxels with TFCE p$_{FWE}$ < %.2f in the layer-wise test'
                 % alpha_fwe, ha='right', va='bottom', fontsize=8)
        fig.tight_layout()
        out = os.path.join(result_path, 'atlas_tvalues_tfce_{}_{}_{}.{}'.format(design, dataset, inp,
                                                                              file_format))
        fig.savefig(out, transparent=True, format=file_format, bbox_inches='tight',
                    dpi=300 if file_format == 'png' else None)
        print('saved', out)
        plt.show()
