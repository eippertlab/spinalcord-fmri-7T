#!/bin/bash

# =============================================================================
# 08_subject_level_model.sh  -  second-level (subject-level) FEAT across runs
# =============================================================================
#
# Combines each subject's runs with a fixed-effects FEAT in subject space (identity registration
# to the mean motion-corrected image of all runs), for every
#     design   (block, onset)
#   x variant  (2mm_susan, no_smooth, 2mm_susan_even_odd)
#   x input    (plain first level, and/or VasA-corrected first level)
#
# Output: <subject>/func/second_level/<design>_design_<variant>[_<vasa tag>].gfeat
#   e.g.  block_design_2mm_susan.gfeat, block_design_2mm_susan_vasa2.gfeat
# Existing output folders of the same name are deleted first (FEAT would otherwise create "+").

# -----------------------------------------------------------------------------
# What do you want to run?
# -----------------------------------------------------------------------------
run_plain=1          # second level on feat_<design>_<variant>.feat
run_vasa=1           # second level on <vasa_prefix>_<design>_<variant>.feat

designs="block onset" # block onset
variants="2mm_susan no_smooth 2mm_susan_even_odd" # 2mm_susan no_smooth 2mm_susan_even_odd

vasa_prefix=vasa2_film_ols   # first-level VasA folders: run-X/<vasa_prefix>_<design>_<variant>.feat
vasa_tag=vasa2           # suffix of the VasA second-level output name

# -----------------------------------------------------------------------------
# Directories and software
# -----------------------------------------------------------------------------
project_dir=/data/pt_02661_raw/Heatpain
code_dir=$project_dir/code                                   # templates/ inside
fsl_dir=/software/fsl/6.0.7.13/debian-trixie-amd64
sct_dir=/data/u_uhorn_software/sct_6.1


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

# template for a given input type and variant
template_of() {
	local input=$1 design=$2 variant=$3
	local t=$code_dir/templates
	if [ $input = vasa ]; then
		[[ $variant == *even_odd ]] && echo $t/vasa_${design}_design_second_level_even_odd.fsf \
		                            || echo $t/vasa_${design}_design_second_level.fsf
	else
		[[ $variant == *even_odd ]] && echo $t/${design}_design_even_odd_second_level.fsf \
		                            || echo $t/${design}_design_second_level.fsf
	fi
}

# first-level folder for a given input type
first_level_dir() {
	local input=$1 run=$2 design=$3 variant=$4
	if [ $input = vasa ]; then
		echo $out_dir/run-${run}/${vasa_prefix}_${design}_${variant}.feat
	else
		echo $out_dir/run-${run}/feat_${design}_${variant}.feat
	fi
}

# replace FEAT's registration by identity to the mean image of all runs (subject space)
use_subject_space() {
	local feat_dir=$1
	cp $FSLDIR/etc/flirtsch/ident.mat $feat_dir/reg/example_func2standard.mat
	cp $seclevel_dir/MOCO_MEAN_all_runs.nii.gz $feat_dir/reg/standard.nii.gz
}


# =============================================================================
# Second level for one design / variant / input
# =============================================================================
run_second_level() {
	local input=$1 design=$2 variant=$3
	local out_name=${design}_design_${variant}
	[ $input = vasa ] && out_name=${out_name}_${vasa_tag}
	local fsf=$seclevel_dir/${out_name}.fsf
	local tag="sub-${sub} ${out_name}"

	# collect the first-level folders that exist
	local feat_dirs=()
	for run in $(seq 1 $num_runs); do
		local d=$(first_level_dir $input $run $design $variant)
		if [ -d $d ]; then
			feat_dirs+=($d)
		else
			echo "$tag: WARNING - missing $d"
		fi
	done
	if [ ${#feat_dirs[@]} -lt 2 ]; then
		echo "$tag: fewer than 2 first-level folders, skipped"; return
	fi
	local n=${#feat_dirs[@]}

	for d in "${feat_dirs[@]}"; do use_subject_space $d; done

	# fill the template
	local template=$(template_of $input $design $variant)
	[ -f $template ] || { echo "$tag: template $template not found, skipped"; return; }
	cp $template $fsf

	local tmp=$seclevel_dir/.tmp_${out_name}
	: > ${tmp}_dirs; : > ${tmp}_evs; : > ${tmp}_groups
	for i in $(seq 1 $n); do
		printf '# 4D AVW data or FEAT directory (%s)\nset feat_files(%s) "%s"\n\n' $i $i ${feat_dirs[$((i-1))]} >> ${tmp}_dirs
		printf '# Higher-level EV value for EV 1 and input %s\nset fmri(evg%s.1) 1\n\n' $i $i >> ${tmp}_evs
		printf '# Group membership for input %s\nset fmri(groupmem.%s) 1\n\n' $i $i >> ${tmp}_groups
	done
	sed -i -e "/MY_FEATDIRS/{r ${tmp}_dirs" -e 'd}' $fsf
	sed -i -e "/MY_EV_VALUES/{r ${tmp}_evs" -e 'd}' $fsf
	sed -i -e "/MY_MEMBERSHIP/{r ${tmp}_groups" -e 'd}' $fsf
	rm -f ${tmp}_dirs ${tmp}_evs ${tmp}_groups

	sed -i -E "s/^set fmri\(npts\) .*/set fmri(npts) ${n}/" $fsf
	sed -i -E "s/^set fmri\(multiple\) .*/set fmri(multiple) ${n}/" $fsf
	sed -i "s#MY_FSLDIR#${fsl_dir}#g" $fsf
	sed -i "s/sub-sspr01/sub-sspr${sub}/g" $fsf
	# output name set explicitly (independent of what the template contains)
	sed -i -E "s#^set fmri\(outputdir\) .*#set fmri(outputdir) \"${seclevel_dir}/${out_name}\"#" $fsf

	rm -rf $seclevel_dir/${out_name}.gfeat
	echo "$tag: running second level on ${n} runs"
	( cd $seclevel_dir && feat $fsf )

	if [ ! -f $seclevel_dir/${out_name}.gfeat/cope1.feat/stats/cope1.nii.gz ]; then
		echo "$tag: ERROR - no cope1 in output (see $seclevel_dir/${out_name}.gfeat/report_log.html)"
	fi
}


# =============================================================================
# Per-subject driver
# =============================================================================
process_subject() {
	subject=$1
	printf -v sub "%02d" $subject
	out_dir=$project_dir/derivatives/sub-sspr${sub}/func
	seclevel_dir=$out_dir/second_level
	num_runs=$(num_runs_of $subject)
	echo "subject ${sub}: ${num_runs} runs"

	for variant in $variants; do
		for design in $designs; do
			[ $run_plain -eq 1 ] && run_second_level plain $design $variant
			[ $run_vasa  -eq 1 ] && run_second_level vasa  $design $variant
		done
	done
}

for subject in {1..41}; do
	process_subject $subject &
done
wait
echo "All parallel processes completed."
