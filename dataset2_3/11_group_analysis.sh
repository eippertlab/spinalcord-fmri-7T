#!/bin/bash

# =============================================================================
# 11_group_analysis.sh  -  template-space normalisation and group analysis
# =============================================================================
#
# Per subject (steps 1-5):
#   1. normalize_func      register the mean EPI (MOCO_MEAN_all_runs) to PAM50 (uses anat warps)
#   2. copes2template      warp the subject-level copes into PAM50 space
#   3. tsnr2template       mean tSNR over runs (raw, denoised) -> PAM50
#   4. tsnr2template_100   tSNR of the first 100 volumes of run 1 -> PAM50 (comparison with screening data)
# Group (steps 6-14):
#   5. average_epi         mean / SD / tSNR of the normalised EPIs per dataset
#   6. average_tsnr        mean tSNR maps per dataset and both combined
#   7. average_tsnr_100    mean tSNR (first 100 volumes), dataset 2
#   8. signal_limits       where do all subjects have data? (defines the slice window used below)
#   9. collect_copes       merge the subjects' copes per design and dataset
#  10. create_masks        PAM50 horn and spinal-level masks
#  11. cut_masks           masks cut to each dataset's slice window
#  12. randomise           TFCE in the whole cord and in the target ROI (left dorsal horn C6)
#  13. randomise_atlas     TFCE within the laminar atlas ROIs (left C6)
#  14. extract_copes	   per-subject template-space cope values of every voxel in a mask (read by Fig_4B and Fig_4C)

# -----------------------------------------------------------------------------
# Which steps do you want to run?
# -----------------------------------------------------------------------------
normalize_func=0
copes2template=0
tsnr2template=0
tsnr2template_100=0

average_epi=0
average_tsnr=0
average_tsnr_100=0
signal_limits=1
collect_copes=0
create_masks=0
cut_masks=0
randomise_cord_roi=0
randomise_atlas=0
extract_copes=0

parallel_subjects=1      # 1 = per-subject steps for all subjects in parallel

# -----------------------------------------------------------------------------
# Analyses (= subject-level output names from 08_subject_level_model.sh)
# -----------------------------------------------------------------------------
#analyses="block_design_2mm_susan onset_design_2mm_susan
          #block_design_2mm_susan_vasa2 onset_design_2mm_susan_vasa2
          #block_design_2mm_susan_even_odd_vasa2 onset_design_2mm_susan_even_odd_vasa2
          #block_design_no_smooth_vasa2 onset_design_no_smooth_vasa2"
analyses="block_design_no_smooth_vasa2 onset_design_no_smooth_vasa2"

# analyses tested within the laminar atlas ROIs
#atlas_analyses="block_design_2mm_susan_vasa2 onset_design_2mm_susan_vasa2
                #block_design_no_smooth_vasa2 onset_design_no_smooth_vasa2"
atlas_analyses="block_design_no_smooth_vasa2 onset_design_no_smooth_vasa2"

datasets="both dataset2 dataset3"  # both dataset2 dataset3
excluded_in_both="1 12"     # measured twice (in dataset 2 and 3) -> left out of "both"

# randomise
randomise_opts="-v 2 -1 --uncorrp -T -x -c 2.3 -C 2.3"
randomise_seed=1            # fixed seed -> reproducible permutation p-values (empty = random)
roi_mask=dh_left_C6         # target ROI (in masks/)
atlas_masks="atlas_C6_L1L2_left_PAM50 atlas_C6_L3L4_left_PAM50 atlas_C6_L5L6_left_PAM50 atlas_C6_L7ToL9_left_PAM50"

# extract copes: analyses and masks
extract_analyses="block_design_2mm_susan"
extract_masks="dh_left PAM50_cord"

# signal_limits: which copes define where subjects have data
signal_ref_analysis=block_design_2mm_susan

# -----------------------------------------------------------------------------
# Directories and software
# -----------------------------------------------------------------------------
project_dir=/data/pt_02661_raw/Heatpain
code_dir=$project_dir/code
fsl_dir=/software/fsl/6.0.7.13/debian-trixie-amd64
sct_dir=/data/u_uhorn_software/sct_6.1
mask_dir=$project_dir/derivatives/masks
atlas_dir=$project_dir/derivatives/atlas
group_base=$project_dir/derivatives/group_analysis

pam50_t2s=${sct_dir}/data/PAM50/template/PAM50_t2s.nii.gz
pam50_cord=${sct_dir}/data/PAM50/template/PAM50_cord.nii.gz
norm_name=optimal_anat_norm_EPI_seg_centermass_seg_bsplinesyn     # registration output folder

export PATH="${sct_dir}/bin:${PATH}"


# =============================================================================
# Helper functions
# =============================================================================

num_runs_of() {
	case $1 in
		6|25|27|29) echo 2 ;;
		31)         echo 3 ;;
		*)          echo 4 ;;
	esac
}

# number of subject-level copes per analysis
num_copes_of() {
	case $1 in
		block*even_odd*) echo 2 ;;
		block*)          echo 1 ;;
		onset*even_odd*) echo 5 ;;
		onset*)          echo 3 ;;
	esac
}

# subjects belonging to a dataset
subjects_of() {
	case $1 in
		dataset2) seq 1 16 ;;
		dataset3) seq 17 41 ;;
		both)     for s in $(seq 1 41); do
		              [[ " $excluded_in_both " == *" $s "* ]] || echo $s
		          done ;;
	esac
}

# slice window (first slice, number of slices) where all subjects of a dataset have data
# (from signal_limits: dataset2 785-855, dataset3 790-859, both 790-855)
cut_of() {
	case $1 in
		dataset2) echo "785 70" ;;
		dataset3) echo "790 69" ;;
		both)     echo "790 65" ;;
	esac
}

# cut an image in z to a dataset's window: zcut <in> <out> <dataset>
zcut() {
	fslroi $1 $2 0 -1 0 -1 $(cut_of $3) 0 -1
}

sub_of() { local s; printf -v s "%02d" $1; echo $s; }

# warp an image of one subject into PAM50: to_template <subject> <in> <out>
to_template() {
	local sub=$(sub_of $1)
	sct_apply_transfo -i $2 -d $pam50_t2s \
		-w $project_dir/derivatives/sub-sspr${sub}/func_anat/${norm_name}/warp_MOCO_MEAN_all_runs2PAM50_t2s.nii.gz \
		-o $3
}

# merge per-subject images into a 4D file: merge_subjects <out> <dataset> <path pattern with SUB>
merge_subjects() {
	local out=$1 dataset=$2 pattern=$3 files=()
	for s in $(subjects_of $dataset); do
		files+=("${pattern//SUB/$(sub_of $s)}")
	done
	fslmerge -t $out "${files[@]}"
}

# tSNR from a 4D file: tsnr_of <in4d> <prefix>  -> <prefix>_mean, _sd, _tsnr
tsnr_of() {
	fslmaths $1 -Tmean ${2}_mean
	fslmaths $1 -Tstd  ${2}_sd
	fslmaths ${2}_mean -div ${2}_sd ${2}_tsnr
}


# =============================================================================
# Per-subject steps (1-5)
# =============================================================================
step_normalize_func() {
	local subject=$1 sub=$(sub_of $1)
	local func_dir=$project_dir/derivatives/sub-sspr${sub}/func
	local anat_dir=$project_dir/derivatives/sub-sspr${sub}/anat
	local out=$project_dir/derivatives/sub-sspr${sub}/func_anat/${norm_name}
	mkdir -p $out
	sct_register_multimodal \
		-i $pam50_t2s -d $func_dir/second_level/MOCO_MEAN_all_runs.nii.gz \
		-iseg $pam50_cord -dseg $func_dir/second_level/MOCO_MEAN_deepseg_manual.nii.gz \
		-param step=1,type=seg,algo=centermass:step=2,type=seg,algo=bsplinesyn,metric=MeanSquares,smooth=1,slicewise=1,iter=3 \
		-initwarp $anat_dir/warp_template2anat.nii.gz -initwarpinv $anat_dir/warp_anat2template.nii.gz \
		-x spline -ofolder $out
}

step_copes2template() {
	local subject=$1 sub=$(sub_of $1)
	for analysis in $analyses; do
		local gfeat=$project_dir/derivatives/sub-sspr${sub}/func/second_level/${analysis}.gfeat
		local out=$project_dir/derivatives/sub-sspr${sub}/copes_templatespace/${analysis}
		if [ ! -d $gfeat ]; then echo "sub-${sub}: missing ${gfeat}, skipped"; continue; fi
		mkdir -p $out
		for cope in $(seq 1 $(num_copes_of $analysis)); do
			to_template $subject $gfeat/cope${cope}.feat/stats/cope1.nii.gz $out/cope${cope}.nii.gz
		done
	done
}

step_tsnr2template() {
	local subject=$1 sub=$(sub_of $1)
	local func_dir=$project_dir/derivatives/sub-sspr${sub}/func
	local sl=$func_dir/second_level
	local raw=() den=()
	for run in $(seq 1 $(num_runs_of $subject)); do
		raw+=($func_dir/run-${run}/bold_tsnr.nii.gz)
		den+=($func_dir/run-${run}/bold_denoised_tsnr.nii.gz)
	done
	fslmerge -t $sl/Raw_tsnr_all_runs "${raw[@]}"
	fslmaths $sl/Raw_tsnr_all_runs -Tmean $sl/Raw_tsnr_all_runs_mean
	fslmerge -t $sl/Denoised_tsnr_all_runs "${den[@]}"
	fslmaths $sl/Denoised_tsnr_all_runs -Tmean $sl/Denoised_tsnr_all_runs_mean
	to_template $subject $sl/Raw_tsnr_all_runs_mean.nii.gz      $sl/Raw_tsnr_all_runs_mean_templatespace.nii.gz
	to_template $subject $sl/Denoised_tsnr_all_runs_mean.nii.gz $sl/Denoised_tsnr_all_runs_mean_templatespace.nii.gz
}

step_tsnr2template_100() {
	local subject=$1 sub=$(sub_of $1)
	local run_dir=$project_dir/derivatives/sub-sspr${sub}/func/run-1
	for img in bold bold_denoised; do
		fslroi $run_dir/${img} $run_dir/${img}_100 0 100
		tsnr_of $run_dir/${img}_100 $run_dir/${img}_100
		to_template $subject $run_dir/${img}_100_tsnr.nii.gz $run_dir/${img}_100_tsnr_templatespace.nii.gz
	done
}

process_subject() {
	local subject=$1
	echo "subject $(sub_of $subject)"
	mkdir -p $project_dir/derivatives/sub-sspr$(sub_of $subject)/func_anat
	[ $normalize_func    -eq 1 ] && step_normalize_func    $subject
	[ $copes2template    -eq 1 ] && step_copes2template    $subject
	[ $tsnr2template     -eq 1 ] && step_tsnr2template     $subject
	[ $tsnr2template_100 -eq 1 ] && step_tsnr2template_100 $subject
}


# =============================================================================
# Group steps (6-12)
# =============================================================================
step_average_epi() {
	mkdir -p $group_base; cd $group_base
	local p=EPI_MOCO_optimal_norm_segcentermass_segbsplinesyn
	for dataset in dataset2 dataset3; do
		echo "Average EPI: ${dataset}"
		merge_subjects ${p}_merged_${dataset} $dataset \
			"$project_dir/derivatives/sub-sspr""SUB""/func_anat/${norm_name}/MOCO_MEAN_all_runs_reg.nii.gz"
		fslmaths ${p}_merged_${dataset} -Tmean ${p}_mean_${dataset}
		fslmaths ${p}_merged_${dataset} -Tstd  ${p}_std_${dataset}
		fslmaths ${p}_mean_${dataset} -div ${p}_std_${dataset} ${p}_tsnr_${dataset}
	done
}

step_average_tsnr() {
	mkdir -p $group_base; cd $group_base
	for dataset in $datasets; do
		echo "Average tSNR: ${dataset}"
		for kind in Raw Denoised; do
			merge_subjects ${kind}_tsnr_all_subs_${dataset} $dataset \
				"$project_dir/derivatives/sub-sspr""SUB""/func/second_level/${kind}_tsnr_all_runs_mean_templatespace.nii.gz"
			fslmaths ${kind}_tsnr_all_subs_${dataset} -Tmean ${kind}_tsnr_all_subs_${dataset}_mean
		done
	done
}

step_average_tsnr_100() {
	mkdir -p $group_base; cd $group_base
	merge_subjects Raw_tsnr_100_all_subs_dataset2 dataset2 \
		"$project_dir/derivatives/sub-sspr""SUB""/func/run-1/bold_100_tsnr_templatespace.nii.gz"
	fslmaths Raw_tsnr_100_all_subs_dataset2 -Tmean Raw_tsnr_100_all_subs_dataset2_mean
	merge_subjects Denoised_tsnr_100_all_subs_dataset2 dataset2 \
		"$project_dir/derivatives/sub-sspr""SUB""/func/run-1/bold_denoised_100_tsnr_templatespace.nii.gz"
	fslmaths Denoised_tsnr_100_all_subs_dataset2 -Tmean Denoised_tsnr_100_all_subs_dataset2_mean
}

# fraction of subjects with data per voxel (1 = all subjects); check against the cord mask and
# update cut_of() if the windows change
step_signal_limits() {
	for dataset in $datasets; do
		local out=$group_base/$dataset; mkdir -p $out
		local masks=() n=0
		for s in $(subjects_of $dataset); do
			local d=$project_dir/derivatives/sub-sspr$(sub_of $s)/copes_templatespace/${signal_ref_analysis}
			fslmaths $d/cope1 -abs -bin $d/cope1_mask
			masks+=($d/cope1_mask); n=$((n+1))
		done
		fslmerge -t $out/all_copes1_masks "${masks[@]}"
		fslmaths $out/all_copes1_masks -Tmean $out/all_copes1_normed_sum
		rm -f $out/all_copes1_masks.nii.gz
		echo "${dataset} (${n} subjects): fsleyes $out/all_copes1_normed_sum.nii.gz $pam50_cord"
	done
}

step_collect_copes() {
	for analysis in $analyses; do
		for dataset in $datasets; do
			local out=$group_base/$dataset/$analysis; mkdir -p $out
			echo "Collecting copes: ${analysis} / ${dataset}"
			for cope in $(seq 1 $(num_copes_of $analysis)); do
				merge_subjects $out/cope${cope}_merged $dataset \
					"$project_dir/derivatives/sub-sspr""SUB""/copes_templatespace/${analysis}/cope${cope}.nii.gz"
				zcut $out/cope${cope}_merged $out/cope${cope}_merged_cut $dataset
			done
		done
	done
}

declare -A horn_atlas=( [vh_left]=30 [vh_right]=31 [dh_left]=34 [dh_right]=35 )
levels="5 6 7 8"

step_create_masks() {
	mkdir -p $mask_dir
	for region in "${!horn_atlas[@]}"; do
		fslmaths ${sct_dir}/data/PAM50/atlas/PAM50_atlas_${horn_atlas[$region]}.nii.gz -thr 0.5 -bin $mask_dir/${region}
	done
	cp ${sct_dir}/data/PAM50/template/PAM50_spinal_levels.nii.gz $mask_dir/
	for level in $levels; do
		fslmaths $mask_dir/PAM50_spinal_levels -thr $level -uthr $level -bin $mask_dir/C${level}
		for region in "${!horn_atlas[@]}"; do
			fslmaths $mask_dir/${region} -mas $mask_dir/C${level} $mask_dir/${region}_C${level}
		done
	done
	
	# grey matter mask
	fslmaths ${sct_dir}/data/PAM50/template/PAM50_gm.nii.gz -thr 0.5 -bin ${mask_dir}/PAM50_gm_bin
	# laminar atlas from 13_atlas_to_PAM50.sh
	for side in left right; do
		for lam in L1L2 L3L4 L5L6 L7ToL9; do
			cp ${atlas_dir}/atlas_C6_${lam}_${side}_PAM50.nii.gz ${mask_dir}/
		done
	done
}

step_cut_masks() {
	for dataset in $datasets; do
		local out=$group_base/$dataset/masks; mkdir -p $out
		echo "Cutting masks: ${dataset}"
		local names=(PAM50_gm_bin)
		for region in "${!horn_atlas[@]}"; do
			names+=($region)
			for level in $levels; do names+=(${region}_C${level}); done
		done
		for level in $levels; do names+=(C${level}); done
		for side in left right; do
			for lam in L1L2 L3L4 L5L6 L7ToL9; do names+=(atlas_C6_${lam}_${side}_PAM50); done
		done
		for m in "${names[@]}"; do
			zcut $mask_dir/${m} $out/${m}_cut $dataset
		done
	done
}


# =============================================================================
# Randomise (13-14)
# =============================================================================

# one randomise run + standard outputs: run_randomise <merged_cut 4D> <mask_cut> <out dir> <cope> <extra uncorr thr>
run_randomise() {
	local input=$1 mask=$2 out=$3 cope=$4 extra_thr=$5
	local seed=""; [ -n "$randomise_seed" ] && seed="--seed=${randomise_seed}"
	mkdir -p $out; cd $out
	randomise -i $input -m $mask $randomise_opts $seed -o cope${cope}

	local p=cope${cope}
	# uncorrected TFCE p < .01 (and optionally < .05)
	for thr in 0.99 $extra_thr; do
		local t=""; [ $thr = 0.99 ] && t="_99"
		fslmaths ${p}_tfce_p_tstat1 -thr $thr -bin uncorr_p_mask_${p}${t}
		fslmaths ${p}_tstat1 -mas uncorr_p_mask_${p}${t} uncorr_t_map_${p}${t}
	done
	# corrected TFCE p < .05
	fsl-cluster -i ${p}_tfce_corrp_tstat1 -t 0.95 -c ${p}_tstat1 --scalarname="1-p" > cluster_${p}_tfce.csv
	fslmaths ${p}_tfce_corrp_tstat1 -thr 0.95 -bin corr_p_mask_${p}
	fslmaths ${p}_tstat1 -mas corr_p_mask_${p} corr_t_map_${p}
	echo "$(basename $(dirname $out))/$(basename $out) cope${cope}: max 1-p = $(fslstats ${p}_tfce_corrp_tstat1 -R | awk '{print $2}')"
}

# whole cord + target ROI
step_randomise_cord_roi() {
	for analysis in $analyses; do
		for dataset in $datasets; do
			local g=$group_base/$dataset/$analysis
			[ -f $g/cope1_merged_cut.nii.gz ] || { echo "$g: no merged copes, run collect_copes"; continue; }

			mkdir -p $g/PAM50_cord $g/$roi_mask
			zcut $pam50_cord $g/PAM50_cord/PAM50_cord_cut $dataset
			zcut $mask_dir/${roi_mask} $g/$roi_mask/${roi_mask}_cut $dataset

			for cope in $(seq 1 $(num_copes_of $analysis)); do
				run_randomise $g/cope${cope}_merged_cut $g/PAM50_cord/PAM50_cord_cut $g/PAM50_cord $cope
				run_randomise $g/cope${cope}_merged_cut $g/$roi_mask/${roi_mask}_cut  $g/$roi_mask  $cope
			done
		done
	done
}

# laminar atlas ROIs
step_randomise_atlas() {
	for analysis in $atlas_analyses; do
		for dataset in $datasets; do
			local g=$group_base/$dataset/$analysis
			[ -f $g/cope1_merged_cut.nii.gz ] || { echo "$g: no merged copes, run collect_copes"; continue; }
			for mask in $atlas_masks; do
				mkdir -p $g/$mask
				zcut $atlas_dir/${mask} $g/$mask/${mask}_cut $dataset
				for cope in $(seq 1 $(num_copes_of $analysis)); do
					run_randomise $g/cope${cope}_merged_cut $g/$mask/${mask}_cut $g/$mask $cope 0.95
				done
			done
		done
	done
}


# =============================================================================
# Extraction of subject-level copes (14)
# =============================================================================

# all voxels of the whole-length (uncut) mask, one column per voxel:
# rows 1-3 = x, y, z voxel coordinates in PAM50, row 4 = cope value
step_extract_copes() {
	for analysis in $extract_analyses; do
		for subject in {1..41}; do
			local sub=$(sub_of $subject)
			local d=$project_dir/derivatives/sub-sspr${sub}/copes_templatespace/${analysis}
			[ -f $d/cope1.nii.gz ] || { echo "sub-${sub}: missing ${d}/cope1, run copes2template"; continue; }
			echo "Extracting copes: ${analysis} / sub-${sub}"
			mkdir -p $d/extracted
			for mask in $extract_masks; do
				local m=$mask_dir/${mask}
				[ $mask = PAM50_cord ] && m=$pam50_cord
				for cope in $(seq 1 $(num_copes_of $analysis)); do
					fslmeants -i $d/cope${cope} -m $m --showall -o $d/extracted/${mask}_cope${cope}_all.txt
				done
			done
		done
	done
}


# =============================================================================
# Run
# =============================================================================
if [ $((normalize_func + copes2template + tsnr2template + tsnr2template_100)) -gt 0 ]; then
	for subject in {1..41}; do
		if [ $parallel_subjects -eq 1 ]; then
			process_subject $subject &
		else
			process_subject $subject
		fi
	done
	wait
fi

[ $average_epi        -eq 1 ] && step_average_epi
[ $average_tsnr       -eq 1 ] && step_average_tsnr
[ $average_tsnr_100   -eq 1 ] && step_average_tsnr_100
[ $signal_limits      -eq 1 ] && step_signal_limits
[ $collect_copes      -eq 1 ] && step_collect_copes
[ $create_masks       -eq 1 ] && step_create_masks
[ $cut_masks          -eq 1 ] && step_cut_masks
[ $randomise_cord_roi -eq 1 ] && step_randomise_cord_roi
[ $randomise_atlas    -eq 1 ] && step_randomise_atlas
[ $extract_copes      -eq 1 ] && step_extract_copes

echo "Done."
