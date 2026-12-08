"""
FIR analysis, step 3: average the template-space FIR estimates (fir_02) within the binary
PAM50 layer masks.

For every participant, layer and bin: vasa = mean over mask voxels of the run-averaged
pe_k / VasA map (binary masks, unweighted mean, as in Fig 6C). Only voxels valid in every run
are used (warped validity mask >= MIN_VALID). A layer is skipped when fewer than MIN_VOXELS
template voxels remain (15 template voxels of 0.5 mm iso are about one native voxel).

Writes derivatives/results/fir/fir_timecourses.csv: one row per participant, layer and bin.
Run: edit the SETTINGS block below, then run the script (e.g. F5 in Spyder).
"""
import os
import numpy as np
import pandas as pd
import nibabel as nib

# ===================== SETTINGS: edit here, then run (e.g. F5 in Spyder) =====================
project_dir = '/data/pt_02661_raw/Heatpain'
variant = '2mm_susan'      # FIR FEAT variant from fir_01/fir_02
# =============================================================================================
deriv_dir = os.path.join(project_dir, 'derivatives')
mask_dir = os.path.join(deriv_dir, 'masks', 'fir_template')     # cropped masks from fir_02
N_BINS = 42
MIN_VALID = 0.5
MIN_VOXELS = 15
LAYERS = {'superficial': 'atlas_C6_L1L2_left_PAM50', 'deep': 'atlas_C6_L5L6_left_PAM50'}


def load(f):
    return np.asanyarray(nib.load(f).dataobj, dtype=np.float32)


ref = nib.load(os.path.join(mask_dir, 'PAM50_t2s_crop.nii.gz'))
masks = {layer: load(os.path.join(mask_dir, f'{roi}.nii.gz')) > 0 for layer, roi in LAYERS.items()}

rows = []
for s in range(1, 42):
    tr = 1.123 if s > 16 else 1.12
    fdir = os.path.join(deriv_dir, f'sub-sspr{s:02d}', 'fir_templatespace', f'fir_{variant}')
    f = os.path.join(fdir, 'vasa.nii.gz')
    if not os.path.exists(f):
        print(f'sub-sspr{s:02d}: no template-space FIR ({fdir}), skipped')
        continue
    img = nib.load(f)
    assert img.shape[:3] == ref.shape[:3] and np.allclose(img.affine, ref.affine, atol=1e-3), \
        f'{f} is not on the cropped PAM50 grid of fir_02'
    assert img.shape[3] == N_BINS, f'{f} has {img.shape[3]} volumes, expected {N_BINS}'
    X = load(f)
    valid = load(os.path.join(fdir, 'valid.nii.gz')) >= MIN_VALID
    for layer, mask in masks.items():
        m = mask & valid
        if m.sum() < MIN_VOXELS:
            print(f'sub-sspr{s:02d} {layer}: skipped - {int(m.sum())} valid voxels < {MIN_VOXELS}')
            continue
        tc = X[m].mean(0)
        for k in range(N_BINS):
            rows.append(dict(sub=s, dataset='dataset2' if s <= 16 else 'dataset3', layer=layer,
                             bin=k, time=(k + 0.5) * tr, vasa=float(tc[k]), n_voxels=int(m.sum())))
    print(f'sub-sspr{s:02d} done', flush=True)

out_dir = os.path.join(deriv_dir, 'results', 'fir')
os.makedirs(out_dir, exist_ok=True)
out_csv = os.path.join(out_dir, 'fir_timecourses.csv')
df = pd.DataFrame(rows)
df.to_csv(out_csv, index=False)
print(f'wrote {out_csv} ({df["sub"].nunique()} participants)')
