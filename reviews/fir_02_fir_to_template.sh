#!/bin/bash
# -------------------------------------------------------------------------------------------
# FIR analysis, step 2: bring the VasA-scaled FIR estimates into PAM50 template space
#
# The layer masks are only 1-2 voxels thick in native EPI space, so instead of warping the masks
# to the participant, the FIR estimates are warped to the template, exactly like the copes of the
# main analysis (11_group_analysis.sh: same warp, same sct_apply_transfo default interpolation).
#
# Per participant:
#   1. per run (native space, from fir_01): vasa_k = pe_k / VasA map for the 42 bins,
#      inside the FEAT mask with mean_func > 0 and VasA > 0
#   2. runs are averaged (only voxels valid in every run)
#   3. the 4D run mean and the validity mask are warped to PAM50 (data: SCT default
#      interpolation as for the copes; validity mask: linear, thresholded in fir_03)
# The PAM50 destination is cropped once to a box around the two C6 layer masks (+ margin);
# fslroi keeps the world coordinates, so the cropped images line up with the full template.
#
# Output: derivatives/sub-sspr<XX>/fir_templatespace/fir_2mm_susan/vasa.nii.gz, valid.nii.gz
#         derivatives/masks/fir_template/<roi>.nii.gz (cropped binary masks for fir_03)
# -------------------------------------------------------------------------------------------

# ===================== SETTINGS =====================
project_dir=/data/pt_02661_raw/Heatpain
fsl_dir=/software/fsl/6.0.7.13/debian-trixie-amd64
sct_dir=/data/u_uhorn_software/sct_6.1
variant=no_smooth                  # FIR FEAT variant from fir_01
subjects=$(seq 1 41)
n_parallel=41                       # participants processed at the same time
N_BINS=42
z_margin=20                        # PAM50 slices (0.5 mm) kept above/below the C6 masks
xy_margin=10                       # PAM50 voxels kept around the masks in-plane
# ====================================================

mask_dir=$project_dir/derivatives/masks
crop_dir=$mask_dir/fir_template
template=${sct_dir}/data/PAM50/template/PAM50_t2s.nii.gz
rois="atlas_C6_L1L2_left_PAM50 atlas_C6_L5L6_left_PAM50"     # superficial, deep (stimulated side)

FSLDIR=${fsl_dir}
. ${FSLDIR}/etc/fslconf/fsl.sh
PATH=${FSLDIR}/share/fsl/bin:${FSLDIR}/bin:${PATH}
export FSLDIR PATH FSLOUTPUTTYPE=NIFTI_GZ
export PATH="${sct_dir}/bin:${PATH}"

num_runs_of() { case $1 in 6|25|27|29) echo 2 ;; 31) echo 3 ;; *) echo 4 ;; esac; }

# -------------------------------------------------------------------------------------------
# 1. cropped PAM50 reference and masks (once)
# -------------------------------------------------------------------------------------------
mkdir -p $crop_dir
rm -f $crop_dir/*.nii.gz
fslmaths $template -mul 0 $crop_dir/tmp_union
for roi in $rois; do
	[ -f $mask_dir/${roi}.nii.gz ] || { echo "ERROR - missing $mask_dir/${roi}.nii.gz"; exit 1; }
	fslmaths $crop_dir/tmp_union -add $mask_dir/${roi}.nii.gz $crop_dir/tmp_union
done
read -r xmin xsize ymin ysize zmin zsize _ <<< "$(fslstats $crop_dir/tmp_union -w)"
box() {   # box <min> <size> <margin> <dim>  ->  start length
	local a=$(( $1 - $3 )) b=$(( $1 + $2 + $3 ))
	[ $a -lt 0 ] && a=0; [ $b -gt $4 ] && b=$4
	echo "$a $(( b - a ))"
}
roi_box="$(box $xmin $xsize $xy_margin $(fslval $template dim1)) $(box $ymin $ysize $xy_margin $(fslval $template dim2)) $(box $zmin $zsize $z_margin $(fslval $template dim3))"
echo "cropping PAM50 to x/y/z start-length: ${roi_box}"
fslroi $template $crop_dir/PAM50_t2s_crop $roi_box
for roi in $rois; do
	fslroi $mask_dir/${roi}.nii.gz $crop_dir/tmp_roi $roi_box
	fslmaths $crop_dir/tmp_roi -bin $crop_dir/${roi} -odt char      # > 0, as in Fig 6C
	echo "${roi}: $(fslstats $crop_dir/${roi} -V | awk '{print $1}') template voxels"
done
rm -f $crop_dir/tmp_*.nii.gz

# -------------------------------------------------------------------------------------------
# 2. per participant: run mean in native space, then warp to PAM50
# -------------------------------------------------------------------------------------------
process_subject() {
	local subject=$1 sub run feat vasa k
	printf -v sub "%02d" $subject
	local deriv=$project_dir/derivatives/sub-sspr${sub}
	local warp=$deriv/func_anat/optimal_anat_norm_EPI_seg_centermass_seg_bsplinesyn/warp_MOCO_MEAN_all_runs2PAM50_t2s.nii.gz
	[ -f $warp ] || { echo "sub-sspr${sub}: missing $warp, skipped"; return; }
	local out=$deriv/fir_templatespace/fir_${variant}
	local tmp=$out/tmp
	rm -rf $out; mkdir -p $tmp
	local n=0
	for run in $(seq 1 $(num_runs_of $subject)); do
		feat=$deriv/func/run-${run}/feat_fir_${variant}.feat
		vasa=$deriv/func/run-${run}/film_ols_fir_${variant}/vasaSmooth0mm.nii.gz
		if [ ! -f $feat/stats/pe${N_BINS}.nii.gz ] || [ ! -f $vasa ]; then
			echo "sub-sspr${sub} run-${run}: no FIR FEAT output or VasA map, skipped"; continue
		fi
		fslmerge -t $tmp/pe $(for k in $(seq 1 $N_BINS); do echo $feat/stats/pe${k}; done)
		fslmaths $feat/mean_func -thr 0 -bin -mas $feat/mask $tmp/valid_r
		fslmaths $vasa -thr 0 -bin -mas $tmp/valid_r $tmp/valid_r
		fslmaths $tmp/pe -div $vasa -mas $tmp/valid_r $tmp/vasa_r
		if [ $n -eq 0 ]; then
			mv $tmp/vasa_r.nii.gz $tmp/vasa_sum.nii.gz; mv $tmp/valid_r.nii.gz $tmp/valid.nii.gz
		else
			fslmaths $tmp/vasa_sum -add $tmp/vasa_r $tmp/vasa_sum
			fslmaths $tmp/valid -mul $tmp/valid_r $tmp/valid
		fi
		n=$((n + 1))
		rm -f $tmp/pe.nii.gz
	done
	if [ $n -eq 0 ]; then rm -rf $out; return; fi
	fslmaths $tmp/vasa_sum -div $n -mas $tmp/valid $tmp/vasa
	sct_apply_transfo -i $tmp/vasa.nii.gz -d $crop_dir/PAM50_t2s_crop.nii.gz -w $warp \
		-o $out/vasa.nii.gz -v 0 > $tmp/sct_vasa.log 2>&1 \
		|| { echo "sub-sspr${sub}: ERROR warping vasa, see $tmp/sct_vasa.log"; return; }
	sct_apply_transfo -i $tmp/valid.nii.gz -d $crop_dir/PAM50_t2s_crop.nii.gz -w $warp \
		-x linear -o $out/valid.nii.gz -v 0 > $tmp/sct_valid.log 2>&1 \
		|| { echo "sub-sspr${sub}: ERROR warping valid, see $tmp/sct_valid.log"; return; }
	echo "$n runs" > $out/n_runs.txt
	rm -rf $tmp
	echo "sub-sspr${sub}: $n runs -> $out"
}

for subject in $subjects; do
	process_subject $subject &
	while [ $(jobs -rp | wc -l) -ge $n_parallel ]; do sleep 2; done
done
wait
echo "Done: FIR estimates in PAM50 space."
