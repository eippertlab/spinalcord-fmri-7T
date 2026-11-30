#!/bin/bash

# =============================================================================
# 06_pnm_glm.sh  -  physiological noise model, onset files and first-level GLMs
# =============================================================================
#
# Steps (switch on/off below):
#   1. PNM           noise regressors per run (PNM + CSF + motion + esPCA) -> pnm/pnm_evlist.txt
#   2. ONSETS        3-column onset files (block, onset, onset rest)
#   3. ONSETS_EO     the same split into even/odd trials
#   4. FIRST_LEVEL   FEAT for every design (block, onset) x variant (2mm_susan, no_smooth, 2mm_susan_even_odd)
#   5. OLS_RESID     re-fit of each first level WITHOUT prewhitening (film_gls --noest), using the exact
#                    film_gls command FEAT logged. Only res4d is kept (+ the command used), for VasA.
#                    Output: run-X/film_ols_<design>_<variant>/res4d.nii.gz
#   6. SCALE_FACTORS height of a single isolated event per task EV (same HRF/TR/duration as the real
#                    model), to put Block and Onset responses on a common scale.
#                    Output: derivatives/psc_scale_factors/scale_factors.tsv
#
# Steps 4 and 5 can be run together (5 then runs straight after each FEAT) or on their own
# (5 on existing FEAT folders).

# -----------------------------------------------------------------------------
# Which steps do you want to run?
# -----------------------------------------------------------------------------
run_pnm=0
run_onsets=0
run_onsets_even_odd=0
run_first_level=1
run_ols_residuals=1
run_scale_factors=1     # single-event models -> scale factors for comparable Block/Onset amplitudes

# which first-level designs and variants
designs="block onset"
variants="2mm_susan no_smooth 2mm_susan_even_odd"

# -----------------------------------------------------------------------------
# Directories and software
# -----------------------------------------------------------------------------
project_dir=/data/pt_02661_raw/Heatpain                          # general project folder
code_dir=$project_dir/code                                       # code folder (templates/ inside)
sct_dir=/data/u_uhorn_software/sct_6.1                           # Spinal Cord Toolbox

# -----------------------------------------------------------------------------
# Runs in which FILM prewhitening is switched off (because FILM crashed).
# Key = "<variant>:<design>:<subject>:<run>", e.g. "2mm_susan:block:13:1".
# Empty for the re-run with the new FSL version - add entries only if FILM still crashes.
# -----------------------------------------------------------------------------
declare -A film_off=(
)
# Entries used with FSL 6.0.3 (for reference):
#   2mm_susan:          block 13:1 19:2 19:3 23:4 | onset 1:3 2:4 3:4 11:1 19:4 26:4 31:3
#   no_smooth:          block 5:4 23:1 23:4       | onset 11:3 12:4 23:1 39:3
#   2mm_susan_even_odd: block 17:2 19:2 23:1 31:3 | onset 4:3 11:3 12:3 16:1 23:1 23:4 34:3


# =============================================================================
# Helper functions
# =============================================================================

num_runs_of() {               # runs recorded per subject
	case $1 in
		6|25|27|29) echo 2 ;;
		31)         echo 3 ;;
		*)          echo 4 ;;
	esac
}

tr_of() {                     # repetition time per subject (dataset 2 vs 3)
	if [ $1 -gt 16 ]; then echo 1.123; else echo 1.12; fi
}

raw_dir_of() {                # raw data folder per subject
	local sub; printf -v sub "%02d" $1
	if [ $1 -gt 16 ]; then
		echo $project_dir/raw_data/dataset3/sub-sspr${sub}/func
	else
		echo $project_dir/raw_data/dataset2/sub-sspr${sub}/func
	fi
}

# write an FSL 3-column file: write_3col <file> <duration> <onset1> <onset2> ...
write_3col() {
	local file=$1 duration=$2; shift 2
	: > $file
	for onset in "$@"; do
		echo "$onset $duration 1" >> $file
	done
}

# onsets (column 1, without header) from a BIDS events file
read_onsets() {
	awk -F'\t' 'NR > 1 {print $1}' "$1"
}

plus3() {                     # onset + 3 s (start of the "rest" regressor in the onset design)
	echo "$1 + 3.0" | bc -l
}


# =============================================================================
# 1. PNM
# =============================================================================
make_pnm() {
	local subject=$1 run=$2
	local func_dir=$out_dir/run-${run}
	local tr=$(tr_of $subject)
	cd $func_dir

	rm -rf pnm; mkdir pnm
	fslFixText physio.txt pnm/pnm_input.txt
	local sr=$(<physio_sr.txt)
	echo "sub-${sub} run-${run}: physio sampling rate ${sr}"

	popp -i pnm/pnm_input.txt -o pnm/pnm -s ${sr} --tr=${tr} \
		--smoothcard=0.1 --smoothresp=0.1 --resp=3 --cardiac=2 --trigger=1 --pulseox_trigger
	pnm_evs -i MOCO.nii.gz -c pnm/pnm_card.txt -r pnm/pnm_resp.txt -o pnm/pnm --tr=${tr} \
		--oc=4 --or=4 --multc=2 --multr=2 --csfmask=CSF_only.nii.gz --sliceorder=down --slicedir=z

	# voxelwise EV list: PNM + motion + esPCA
	ls -1 $(imglob -extensions ${func_dir}/pnm/pnmev0*) > pnm/pnm_evlist.txt
	for p in x y x_diff y_diff x_squared y_squared x_squared_diff y_squared_diff; do
		echo "${func_dir}/moco_params_${p}.nii.gz" >> pnm/pnm_evlist.txt
	done
	for c in 1 2 3 4 5; do
		echo "${func_dir}/espca_component-${c}.nii.gz" >> pnm/pnm_evlist.txt
	done
}


# =============================================================================
# 2./3. Onset files
# =============================================================================
make_onsets() {
	local subject=$1 run=$2
	local func_dir=$out_dir/run-${run}
	local event_file=$(raw_dir_of $subject)/sub-sspr${sub}_task-longpain_run-${run}_events.tsv
	cd $func_dir

	local onsets=($(read_onsets $event_file))
	local rest=()
	for o in "${onsets[@]}"; do rest+=($(plus3 $o)); done

	write_3col design_block_regr.txt      30 "${onsets[@]}"
	write_3col design_onset_regr.txt       3 "${onsets[@]}"
	write_3col design_onset_regr_rest.txt 27 "${rest[@]}"
}

make_onsets_even_odd() {
	local subject=$1 run=$2
	local func_dir=$out_dir/run-${run}
	local event_file=$(raw_dir_of $subject)/sub-sspr${sub}_task-longpain_run-${run}_events.tsv
	cd $func_dir

	local onsets=($(read_onsets $event_file))
	local even=() odd=() rest_even=() rest_odd=()
	local i is_even
	for i in "${!onsets[@]}"; do
		# trial number = i+1. Runs 1-2: trials 2,4,6... are "even".
		# Runs 3-4: labels are swapped, because the very first stimulus may be much stronger.
		is_even=$(( (i + 1) % 2 == 0 ))
		[ $run -gt 2 ] && is_even=$(( 1 - is_even ))
		if [ $is_even -eq 1 ]; then
			even+=(${onsets[$i]});  rest_even+=($(plus3 ${onsets[$i]}))
		else
			odd+=(${onsets[$i]});   rest_odd+=($(plus3 ${onsets[$i]}))
		fi
	done

	write_3col design_block_regr_even.txt      30 "${even[@]}"
	write_3col design_block_regr_odd.txt       30 "${odd[@]}"
	write_3col design_onset_regr_even.txt       3 "${even[@]}"
	write_3col design_onset_regr_odd.txt        3 "${odd[@]}"
	write_3col design_onset_regr_rest_even.txt 27 "${rest_even[@]}"
	write_3col design_onset_regr_rest_odd.txt  27 "${rest_odd[@]}"
}


# =============================================================================
# 4. First-level FEAT
# =============================================================================
# writes the subject/run-specific fsf into the run folder: prepare_fsf <subject> <run> <design> <variant>
prepare_fsf() {
	local subject=$1 run=$2 design=$3 variant=$4
	local func_dir=$out_dir/run-${run}
	local fsf=${design}_design_${variant}.fsf
	cd $func_dir

	# template: even/odd designs have their own template
	if [[ $variant == *even_odd ]]; then
		cp ${code_dir}/templates/${design}_design_even_odd.fsf $fsf
	else
		cp ${code_dir}/templates/${design}_design.fsf $fsf
	fi

	# unsmoothed variant: no smoothing + own output name
	if [[ $variant == no_smooth ]]; then
		sed -i "s/set fmri(smooth) 2/set fmri(smooth) 0.0/g" $fsf
		sed -i "s/feat_${design}_2mm_susan/feat_${design}_no_smooth/g" $fsf
	fi

	# motion outliers as confound EVs only if they exist
	if [ ! -f OUTLIERS.txt ]; then
		sed -i "s/set fmri(confoundevs) 1/set fmri(confoundevs) 0/g" $fsf
		sed -i "s/# Confound EVs text file for analysis 1//g" $fsf
		sed -i 's/set confoundev_files(1) "MY_OUTPUTDIR\/OUTLIERS.txt"//g' $fsf
	fi

	# templates were made for sub-01 run-1
	sed -i "s/sub-sspr01/sub-sspr${sub}/g" $fsf
	sed -i "s/run-1/run-${run}/g" $fsf
	sed -i "s#MY_OUTPUTDIR#${func_dir}#g" $fsf

	# templates come from sub-01 (TR 1.12): set the subject's real TR (dataset 3: 1.123 s)
	sed -i -E "s/^set fmri\(tr\) .*/set fmri(tr) $(tr_of $subject)/" $fsf
	grep -q "^set fmri(tr) $(tr_of $subject)$" $fsf || { echo "sub-${sub} run-${run}: ERROR - TR not set in $fsf"; return 1; }

	# sub-21 run-1 has one volume less
	if [[ $subject == 21 && $run == 1 ]]; then
		sed -i "s/set fmri(npts) 460/set fmri(npts) 459/g" $fsf
	fi

	# switch off prewhitening only where listed above
	if [[ -n "${film_off[${variant}:${design}:${subject}:${run}]+x}" ]]; then
		echo "sub-${sub} run-${run} ${design}_${variant}: prewhitening OFF (listed in film_off)"
		sed -i "s/set fmri(prewhiten_yn) 1/set fmri(prewhiten_yn) 0/g" $fsf
	fi
}

run_feat() {
	local subject=$1 run=$2 design=$3 variant=$4
	local func_dir=$out_dir/run-${run}
	local feat_name=feat_${design}_${variant}
	local fsf=${design}_design_${variant}.fsf

	prepare_fsf $subject $run $design $variant
	cd $func_dir
	rm -rf ${feat_name}.feat
	echo "sub-${sub} run-${run} ${design}_${variant}: running FEAT"
	feat $fsf
	
	# warn if FEAT failed, or if FILM did not prewhiten
	if [ ! -f ${feat_name}.feat/stats/cope1.nii.gz ]; then
		echo "sub-${sub} run-${run} ${design}_${variant}: ERROR - FEAT produced no stats (see ${func_dir}/${feat_name}.feat/report_log.html)"
	elif [[ -z "${film_off[${variant}:${design}:${subject}:${run}]+x}" ]] && \
	   [ ! -f ${feat_name}.feat/stats/threshac1.nii.gz ]; then
		echo "sub-${sub} run-${run} ${design}_${variant}: WARNING - no threshac1, FILM prewhitening may have failed"
	fi
}


# =============================================================================
# 5. OLS re-fit (no prewhitening) for VasA residuals
# =============================================================================

# film_gls command FEAT used (logs first, then report_log.html)
get_film_command() {
	local feat_dir=$1 cmd=""
	cmd=$(grep -h "film_gls" ${feat_dir}/logs/* 2>/dev/null | grep -e "--pd=" | head -1)
	if [ -z "$cmd" ] && [ -f ${feat_dir}/report_log.html ]; then
		cmd=$(grep -h "film_gls" ${feat_dir}/report_log.html | grep -e "--pd=" | head -1 \
			| sed -e 's/<[^>]*>//g' -e 's/&gt;/>/g' -e 's/&lt;/</g' -e 's/&amp;/\&/g')
	fi
	echo "$cmd"
}

# same command without prewhitening, results to ols_dir
make_ols_command() {
	echo "$1" \
		| sed -E 's/^[[:space:]]+//' \
		| sed -E 's#^[^[:space:]]*/film_gls#film_gls#' \
		| sed -E "s#--rn=[^[:space:]]+#--rn=$2#" \
		| sed -E 's/[[:space:]]--(sa|pava|ac|ar)([[:space:]]|$)/ /g' \
		| sed -E 's/[[:space:]]--(ms|tukey|mt|epith)=[^[:space:]]+/ /g' \
		| sed -E 's/[[:space:]]+/ /g; s/[[:space:]]$//; s/$/ --noest/'
}

run_ols() {
	local subject=$1 run=$2 design=$3 variant=$4
	local feat_dir=$out_dir/run-${run}/feat_${design}_${variant}.feat
	local ols_dir=$out_dir/run-${run}/film_ols_${design}_${variant}
	local tag="sub-${sub} run-${run} ${design}_${variant}"

	[ -d $feat_dir ] || { echo "$tag: no FEAT folder, OLS skipped"; return; }

	local film_cmd=$(get_film_command $feat_dir)
	if [ -z "$film_cmd" ] || ! echo "$film_cmd" | grep -q -e "--rn="; then
		echo "$tag: no usable film_gls command in FEAT logs, OLS skipped"; return
	fi
	local ols_cmd=$(make_ols_command "$film_cmd" "$ols_dir")

	rm -rf $ols_dir                 # film_gls would otherwise create "<name>+"
	( cd $feat_dir && eval "$ols_cmd" > /dev/null )   # FEAT's command uses relative paths

	if [ -f $ols_dir/res4d.nii.gz ]; then
		# keep only the residuals (and the command used, for provenance)
		echo "$ols_cmd" > $ols_dir/film_ols_command.txt
		find $ols_dir -mindepth 1 ! -name res4d.nii.gz ! -name film_ols_command.txt -delete
		echo "$tag: OLS residuals done"
	else
		echo "$tag: WARNING - OLS fit wrote no res4d: $ols_cmd"
	fi
}


# =============================================================================
# 6. Scale factors for comparable response amplitudes (single-event models)
# =============================================================================
# For every task EV (3-column EV) of a design, builds the same model with ONE isolated event of
# the same duration in the middle of the run, no temporal filtering, no derivatives, no
# orthogonalisation and no confound EVs, and lets FSL's feat_model convolve it exactly as in the
# real analysis. Scale factor = peak of that regressor minus its baseline (first time point).
#
# Use:  scaled response = VasA-corrected cope x scale factor   (do NOT divide by mean_func:
#       VasA already normalises). Makes Block (30 s) and Onset (3 s) responses comparable.
#
# The factor depends only on TR, HRF settings and event duration, so it is computed for one
# reference run per dataset (sf_subjects) and written to:
#       <project>/derivatives/psc_scale_factors/scale_factors.tsv

sf_subjects="1 17"       # one reference subject per dataset (dataset 2: <=16, dataset 3: >16)

single_event_scale_factors() {
	local subject=$1 design=$2 variant=$3
	local run=1
	local func_dir=$out_dir/run-${run}
	local fsf=${design}_design_${variant}.fsf
	local sf_dir=$project_dir/derivatives/psc_scale_factors/sub-${sub}_${design}_${variant}
	local out_tsv=$project_dir/derivatives/psc_scale_factors/scale_factors.tsv

	prepare_fsf $subject $run $design $variant
	rm -rf $sf_dir; mkdir -p $sf_dir
	cp $func_dir/$fsf $sf_dir/design.fsf
	cd $sf_dir

	local n_evs=$(grep -E "^set fmri\(evs_orig\) " design.fsf | awk '{print $3}')
	local tr=$(grep -E "^set fmri\(tr\) " design.fsf | awk '{print $3}')
	local npts=$(grep -E "^set fmri\(npts\) " design.fsf | awk '{print $3}')
	local mid=$(echo "$npts * $tr / 2" | bc -l)

	# no filtering, derivatives, orthogonalisation or confound EVs
	sed -i -E 's/^(set fmri\(tempfilt_yn[0-9]+\)) 1/\1 0/' design.fsf
	sed -i -E 's/^(set fmri\(deriv_yn[0-9]+\)) 1/\1 0/' design.fsf
	sed -i -E 's/^(set fmri\(ortho[0-9]+\.[0-9]+\)) 1/\1 0/' design.fsf
	sed -i -E 's/^set fmri\(confoundevs\) 1/set fmri(confoundevs) 0/' design.fsf

	# replace every 3-column task EV by a single event of the same duration
	local task_evs=()
	for i in $(seq 1 $n_evs); do
		local shape=$(grep -E "^set fmri\(shape${i}\) " design.fsf | awk '{print $3}')
		[ "$shape" = "3" ] || continue
		local ev_file=$(grep -E "^set fmri\(custom${i}\) " design.fsf | sed -E 's/.*"(.*)".*/\1/')
		local dur=$(awk 'NF>=2 {print $2; exit}' "$ev_file")
		echo "$mid $dur 1" > single_event_ev${i}.txt
		sed -i -E "s#^set fmri\(custom${i}\) .*#set fmri(custom${i}) \"${sf_dir}/single_event_ev${i}.txt\"#" design.fsf
		task_evs+=("$i:$dur")
	done

	feat_model design > feat_model.log 2>&1
	if [ ! -f design.mat ]; then
		echo "sub-${sub} ${design}_${variant}: WARNING - feat_model failed, see $sf_dir/feat_model.log"
		return
	fi

	# with derivatives off, design.mat column i = EV i
	for entry in "${task_evs[@]}"; do
		local i=${entry%%:*} dur=${entry##*:}
		local title=$(grep -E "^set fmri\(evtitle${i}\) " design.fsf | sed -E 's/.*"(.*)".*/\1/')
		local sf=$(awk -v c=$i 'f {v=$c; if (n==0) {b=v; m=v}; if (v>m) m=v; n++} /\/Matrix/ {f=1} END {printf "%.6f", m-b}' design.mat)
		printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" $sub $tr $design $variant $i "$title" $dur $sf \
			>> ${out_tsv}.tmp_${sub}_${design}_${variant}
		echo "sub-${sub} ${design}_${variant}: EV${i} (${title}, ${dur} s) scale factor = ${sf}"
	done
}

compute_scale_factors() {
	local base=$project_dir/derivatives/psc_scale_factors
	mkdir -p $base
	rm -f $base/scale_factors.tsv.tmp_*
	for subject in $sf_subjects; do
		printf -v sub "%02d" $subject
		out_dir=$project_dir/derivatives/sub-sspr${sub}/func
		for variant in $variants; do
			[ $variant = no_smooth ] && continue      # same design as 2mm_susan
			for design in $designs; do
				single_event_scale_factors $subject $design $variant
			done
		done
	done
	printf "sub\ttr\tdesign\tvariant\tev\tev_title\tduration_s\tscale_factor\n" > $base/scale_factors.tsv
	cat $base/scale_factors.tsv.tmp_* >> $base/scale_factors.tsv 2>/dev/null
	rm -f $base/scale_factors.tsv.tmp_*
	echo "Scale factors written to $base/scale_factors.tsv"
	column -t -s $'\t' $base/scale_factors.tsv
}


# =============================================================================
# Per-subject driver
# =============================================================================
process_subject() {
	subject=$1
	printf -v sub "%02d" $subject
	out_dir=$project_dir/derivatives/sub-sspr${sub}/func
	local num_runs=$(num_runs_of $subject)
	echo "subject ${sub}: ${num_runs} runs"

	for run in $(seq 1 $num_runs); do
		[ $run_pnm             -eq 1 ] && make_pnm             $subject $run
		[ $run_onsets          -eq 1 ] && make_onsets          $subject $run
		[ $run_onsets_even_odd -eq 1 ] && make_onsets_even_odd $subject $run
	done

	for variant in $variants; do
		for design in $designs; do
			for run in $(seq 1 $num_runs); do
				[ $run_first_level   -eq 1 ] && run_feat $subject $run $design $variant
				[ $run_ols_residuals -eq 1 ] && run_ols  $subject $run $design $variant
			done
		done
	done
}

# all subjects in parallel (steps 1-5)
if [ $((run_pnm + run_onsets + run_onsets_even_odd + run_first_level + run_ols_residuals)) -gt 0 ]; then
	for subject in {1..41}; do
		process_subject $subject &
	done
	wait
	echo "All parallel processes completed."
fi

# step 6 (only a few quick models, not parallel)
[ $run_scale_factors -eq 1 ] && compute_scale_factors
