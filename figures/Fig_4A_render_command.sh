#!/bin/bash
# Fig 4A: coverage across participants (colour) + uncorrected group result (black outline)
# Reconstructed from the published figure; fill in the paths.

project_dir=/data/pt_02661_raw/Heatpain
group_base=$project_dir/derivatives/group_analysis
result_dir=/data/pt_02661_raw/Heatpain/manuscript/results/screenshots
sct_dir=/data/u_uhorn_software/sct_6.1

PAM50_T2=${sct_dir}/data/PAM50/template/PAM50_t2.nii.gz
PAM50_CORD=${sct_dir}/data/PAM50/template/PAM50_cord.nii.gz
COVERAGE_FRACTION=${group_base}/both/all_copes1_normed_sum.nii.gz    # from step_signal_limits
TMAP_UNCORR=${group_base}/both/block_design_2mm_susan_vasa2/PAM50_cord/uncorr_t_map_cope1_99.nii.gz
N_SUBJECTS=39
OUT=${result_dir}/Fig_4A_coverage

# fraction of subjects (0-1) -> number of subjects (1-39), restricted to the cord
fslmaths $COVERAGE_FRACTION -mul $N_SUBJECTS -mas $PAM50_CORD ${result_dir}/coverage_count

# same view as the "coronal" render in Fig_3A_B_render_commands.sh (dataset "both")
fsleyes render -of ${OUT}.png -yh -zh -hc -hl -vl 73 71 831 \
	--xcentre 0.03423 0.655 --xzoom 2500 \
	$PAM50_T2 -dr 0 4500 \
	${result_dir}/coverage_count.nii.gz --cmap render3 -dr 1 $N_SUBJECTS -cr 0.5 $((N_SUBJECTS + 1)) \
	$TMAP_UNCORR --overlayType mask --maskColour 0 0 0 --threshold 0.0001 1000 --outline --outlineWidth 2
	
	fsleyes render -of ${OUT}_levels.png -yh -zh -hc -hl -vl 73 71 831 \
	--xcentre 0.03423 0.655 --xzoom 2500 \
	$PAM50_T2 -dr 0 4500 \
	${result_dir}/coverage_count.nii.gz --cmap render3 -dr 1 $N_SUBJECTS -cr 0.5 $((N_SUBJECTS + 1)) \
	$TMAP_UNCORR --overlayType mask --maskColour 0 0 0 --threshold 0.0001 1000 --outline --outlineWidth 2 /data/pt_02661_raw/Heatpain/derivatives/masks/C5.nii.gz --overlayType label --lut random --outline --outlineWidth 1 /data/pt_02661_raw/Heatpain/derivatives/masks/C6.nii.gz --overlayType label --lut random --outline --outlineWidth 1 /data/pt_02661_raw/Heatpain/derivatives/masks/C7.nii.gz --overlayType label --lut random --outline --outlineWidth 1 /data/pt_02661_raw/Heatpain/derivatives/masks/C8.nii.gz --overlayType label --lut random --outline --outlineWidth 1
