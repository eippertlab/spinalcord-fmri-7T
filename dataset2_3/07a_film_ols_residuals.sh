#!/bin/bash

# DESCRIPTION
# ###########
# Re-runs the first-level GLM of every run and design WITHOUT prewhitening, to
# get unwhitened (OLS) residuals for the VasA map.
#
# For each FEAT folder it takes the exact film_gls command FEAT used (from the
# FEAT logs), so the model is identical (all EVs, confound EVs, voxelwise EVs,
# contrasts), and then changes only three things:
#   1) adds --noest                -> no autocorrelation estimation = no prewhitening (OLS)
#   2) removes whitening-only options (--sa, --ms, --tukey, --mt, --pava, --epith, --ac, --ar)
#   3) writes the results to a separate folder: run-X/film_ols_<design>/
#      (the original feat_<design>.feat folders are not changed)
#
# Output per run and design: run-X/film_ols_<design>/res4d.nii.gz (+ pe/cope etc.)
# The exact command that was run is saved as run-X/film_ols_<design>/film_ols_command.txt
#
# Set dry_run=1 first to only print the commands without running them.

dry_run=0   # 1 = only print commands, 0 = run them

project_dir=/data/pt_02661_raw/Heatpain  # general project folder

designs="block_2mm_susan onset_2mm_susan block_2mm_susan_even_odd onset_2mm_susan_even_odd block_no_smooth onset_no_smooth"

# get the film_gls command FEAT used from a FEAT folder (logs first, then report_log.html)
get_film_command() {
	local feat_dir=$1
	local cmd=""
	if [ -d ${feat_dir}/logs ]; then
		cmd=$(grep -h "film_gls" ${feat_dir}/logs/* 2>/dev/null | grep -e "--pd=" | head -1)
	fi
	if [ -z "$cmd" ] && [ -f ${feat_dir}/report_log.html ]; then
		cmd=$(grep -h "film_gls" ${feat_dir}/report_log.html | grep -e "--pd=" | head -1 \
			| sed -e 's/<[^>]*>//g' -e 's/&gt;/>/g' -e 's/&lt;/</g' -e 's/&amp;/\&/g')
	fi
	echo "$cmd"
}

# turn FEAT's film_gls command into the unwhitened version
make_ols_command() {
	local cmd=$1
	local ols_dir=$2
	echo "$cmd" \
		| sed -E 's#/afs/cbs.mpg.de/software/fsl/6.0.3/ubuntu-bionic-amd64/bin/film_gls#film_gls#' \
		| sed -E 's/^[[:space:]]+//' \
		| sed -E "s#--rn=[^[:space:]]+#--rn=${ols_dir}#" \
		| sed -E 's/[[:space:]]--sa([[:space:]]|$)/ /g' \
		| sed -E 's/[[:space:]]--pava([[:space:]]|$)/ /g' \
		| sed -E 's/[[:space:]]--ac([[:space:]]|$)/ /g' \
		| sed -E 's/[[:space:]]--ar([[:space:]]|$)/ /g' \
		| sed -E 's/[[:space:]]--(ms|tukey|mt|epith)=[^[:space:]]+/ /g' \
		| sed -E 's/[[:space:]]+/ /g; s/[[:space:]]$//' \
		| sed -E 's/$/ --noest/'
}

process_subject() {
	subject=$1
	printf -v sub "%02d" $subject
	echo "subject: " $sub
	sub_dir=$project_dir/derivatives/sub-sspr${sub}/func

	# when some runs were not recorded
	if [[ $subject == 25 || $subject == 27 || $subject == 29 || $subject == 6 ]]; then
		num_runs=2
	elif [[ $subject == 31 ]]; then
		num_runs=3
	else
		num_runs=4
	fi

	for run in $(seq 1 $num_runs); do
		for design in $designs; do
			feat_dir=$sub_dir/run-${run}/feat_${design}.feat
			ols_dir=$sub_dir/run-${run}/film_ols_${design}

			if [ ! -d $feat_dir ]; then
				echo "sub-${sub} run-${run} ${design}: FEAT folder missing, skipped"
				continue
			fi

			film_cmd=$(get_film_command $feat_dir)
			if [ -z "$film_cmd" ]; then
				echo "sub-${sub} run-${run} ${design}: no film_gls command found in logs, skipped"
				continue
			fi
			if ! echo "$film_cmd" | grep -q -e "--rn="; then
				echo "sub-${sub} run-${run} ${design}: film_gls command has no --rn option, skipped: $film_cmd"
				continue
			fi

			ols_cmd=$(make_ols_command "$film_cmd" "$ols_dir")

			if [ $dry_run = 1 ]; then
				echo "sub-${sub} run-${run} ${design}:"
				echo "   original: $film_cmd"
				echo "   new:      $ols_cmd"
				continue
			fi

			# film_gls would create "<name>+" if the folder exists, so remove old output first
			rm -rf $ols_dir

			# run from inside the FEAT folder, because FEAT's command uses relative paths
			cd $feat_dir
			eval "$ols_cmd" > /dev/null

			if [ -f ${ols_dir}/res4d.nii.gz ]; then
				echo "$ols_cmd" > ${ols_dir}/film_ols_command.txt
				echo "sub-${sub} run-${run} ${design}: done"
			else
				echo "sub-${sub} run-${run} ${design}: WARNING - no res4d written, check: $ols_cmd"
			fi
		done
	done
}

# Loop across subjects in parallel
for subject in {1..41}; do
	process_subject $subject &
done

# Wait for all background processes to finish
wait
echo "All parallel processes completed."
