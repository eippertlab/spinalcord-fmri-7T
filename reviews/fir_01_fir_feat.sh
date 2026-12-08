#!/bin/bash
# =============================================================================
# FIR analysis, step 1: first-level FIR GLM in FEAT + VasA map (reviewer 1, point 3)
# =============================================================================
# For every subject and run:
#   1. writes the FIR bin files  run-X/fir/bin_01.txt ... bin_42.txt
#      (bin k: one row per trial, onset + (k-1)*TR, duration TR, value 1)
#   2. builds fir_design_<variant>.fsf from the block template with the same settings as the
#      main analysis (prepare_fsf logic of the TR-fixed 06_pnm_glm.sh: smoothing per variant,
#      OUTLIERS confound file, voxelwise PNM/motion/esPCA list, subject TR, npts)
#      and replaces the task EV/contrasts with 42 unconvolved FIR EVs (make_fir_fsf below)
#   3. runs FEAT -> run-X/feat_fir_<variant>.feat
#   4. OLS re-fit + VasA map from the FIR residuals -> run-X/film_ols_fir_<variant>/vasaSmooth0mm.nii.gz
#
# The design is strictly periodic (30 s on / 30 s off), so the FIR covers 0-47 s after onset
# and the last ~12 s of each cycle are the implicit baseline.
# =============================================================================

# --------------------------------
# Which steps do you want to run?
# --------------------------------
run_fir_feat=1     # 1. bin files + fsf + first-level FIR FEAT
run_vasa=1         # 2. OLS re-fit of the FIR FEAT + VasA map (needs the FIR FEAT from step 1)

variants="2mm_susan"          # main analysis (2 mm SUSAN, as in the paper)
N_BINS=42                     # 42 x 1.12 s = 47 s

project_dir=/data/pt_02661_raw/Heatpain
code_dir=$project_dir/code
fsl_dir=/software/fsl/6.0.7.13/debian-trixie-amd64

FSLDIR=${fsl_dir}
. ${FSLDIR}/etc/fslconf/fsl.sh
PATH=${FSLDIR}/share/fsl/bin:${FSLDIR}/bin:${PATH}
export FSLDIR PATH

num_runs_of() { case $1 in 6|25|27|29) echo 2 ;; 31) echo 3 ;; *) echo 4 ;; esac; }
tr_of()       { if [ $1 -gt 16 ]; then echo 1.123; else echo 1.12; fi; }

write_bins() {                # write_bins <func_dir> <tr>
	local func_dir=$1 tr=$2
	mkdir -p $func_dir/fir
	rm -f $func_dir/fir/bin_*.txt
	for k in $(seq 1 $N_BINS); do
		local f=$(printf "%s/fir/bin_%02d.txt" $func_dir $k)
		awk -v k=$k -v tr=$tr '{printf "%.4f %.4f 1\n", $1 + (k-1)*tr, tr}' \
			$func_dir/design_block_regr.txt > $f
	done
}

# make_fir_fsf <fsf in> <fsf out> <bin_dir> <n_bins>
# drops the template's task EV + contrast lines and appends
# n_bins unconvolved, temporally filtered FIR EVs with one t-contrast per bin
make_fir_fsf() {
	local in=$1 out=$2 bin_dir=$3 n=$4
	# 1. remove all per-EV, contrast and count lines of the template
	grep -v -E '^set fmri\((evtitle|shape|convolve|convolve_phase|tempfilt_yn|deriv_yn|custom|gammasigma|gammadelay|ortho)[0-9]+' $in \
	| grep -v -E '^set fmri\((con_real|con_orig|conpic_real|conpic_orig|conname_real|conname_orig|ftest_real|ftest_orig)[0-9]*\.' \
	| grep -v -E '^set fmri\(conmask[0-9]+_[0-9]+\)' \
	| grep -v -E '^set fmri\((evs_orig|evs_real|ncon_orig|ncon_real|nftests_orig|nftests_real|con_mode_old|con_mode)\) ' > $out

	# 2. append the FIR EVs and contrasts
	{
	echo "# ---------------- FIR design ----------------"
	echo "set fmri(evs_orig) $n"; echo "set fmri(evs_real) $n"
	for e in $(seq 1 $n); do
		printf 'set fmri(evtitle%d) "bin%02d"\n' $e $e
		echo "set fmri(shape$e) 3"            # custom 3-column file
		echo "set fmri(convolve$e) 0"         # no convolution
		echo "set fmri(convolve_phase$e) 0"
		echo "set fmri(tempfilt_yn$e) 1"      # same high-pass as the data
		echo "set fmri(deriv_yn$e) 0"
		printf 'set fmri(custom%d) "%s/bin_%02d.txt"\n' $e $bin_dir $e
		for j in $(seq 0 $n); do echo "set fmri(ortho$e.$j) 0"; done
	done
	echo "set fmri(con_mode_old) orig"; echo "set fmri(con_mode) orig"
	echo "set fmri(ncon_orig) $n"; echo "set fmri(ncon_real) $n"
	echo "set fmri(nftests_orig) 0"; echo "set fmri(nftests_real) 0"
	for c in $(seq 1 $n); do
		for kind in orig real; do
			echo "set fmri(conpic_$kind.$c) 1"
			printf 'set fmri(conname_%s.%d) "bin%02d"\n' $kind $c $c
			for e in $(seq 1 $n); do echo "set fmri(con_$kind$c.$e) $([ $e -eq $c ] && echo 1 || echo 0)"; done
		done
	done
	for c in $(seq 1 $n); do
		for d in $(seq 1 $n); do if [ $d -ne $c ]; then echo "set fmri(conmask${c}_${d}) 0"; fi; done
	done
	} >> $out
}

prepare_fir_fsf() {           # prepare_fir_fsf <subject> <run> <variant>
	local subject=$1 run=$2 variant=$3
	local sub; printf -v sub "%02d" $subject
	local func_dir=$project_dir/derivatives/sub-sspr${sub}/func/run-${run}
	local fsf=fir_design_${variant}.fsf
	local tr=$(tr_of $subject)
	cd $func_dir

	cp ${code_dir}/templates/block_design.fsf tmp_block_${variant}.fsf
	local t=tmp_block_${variant}.fsf

	if [[ $variant == no_smooth ]]; then
		sed -i "s/set fmri(smooth) 2/set fmri(smooth) 0.0/g" $t
	fi
	# own output folder
	sed -i "s/feat_block_2mm_susan/feat_fir_${variant}/g" $t
	grep -q "feat_fir_${variant}" $t || { echo "sub-${sub} run-${run}: ERROR - output dir not renamed"; return 1; }

	if [ ! -f OUTLIERS.txt ]; then
		sed -i "s/set fmri(confoundevs) 1/set fmri(confoundevs) 0/g" $t
		sed -i "s/# Confound EVs text file for analysis 1//g" $t
		sed -i 's/set confoundev_files(1) "MY_OUTPUTDIR\/OUTLIERS.txt"//g' $t
	fi
	sed -i "s/sub-sspr01/sub-sspr${sub}/g" $t
	sed -i "s/run-1/run-${run}/g" $t
	sed -i "s#MY_OUTPUTDIR#${func_dir}#g" $t
	sed -i -E "s/^set fmri\(tr\) .*/set fmri(tr) ${tr}/" $t
	grep -q "^set fmri(tr) ${tr}$" $t || { echo "sub-${sub} run-${run}: ERROR - TR not set"; return 1; }
	if [[ $subject == 21 && $run == 1 ]]; then
		sed -i "s/set fmri(npts) 460/set fmri(npts) 459/g" $t
	fi

	write_bins $func_dir $tr
	make_fir_fsf $t $fsf $func_dir/fir $N_BINS
	echo "sub-${sub} run-${run}: wrote $fsf"
	rm -f $t
}

# -----------------------------------------------------------------------------
# VasA map from the FIR model's own residuals
# -----------------------------------------------------------------------------
# 1. OLS re-fit without prewhitening (the film_gls command FEAT logged + --noest, as in step 5
#    of the TR-fixed 06_pnm_glm.sh) -> run-X/film_ols_fir_<variant>/res4d.nii.gz
# 2. VasA as in 07_VasA_modified.sh: linear detrend, amplitude spectrum, mean amplitude in
#    0.01-0.08 Hz -> run-X/film_ols_fir_<variant>/vasaSmooth0mm.nii.gz
#    (bin width = Nyquist / number of frequency bins = 1/(N*TR), as in the current 07)

get_film_command() {
	local feat_dir=$1 cmd=""
	cmd=$(grep -h "film_gls" ${feat_dir}/logs/* 2>/dev/null | grep -e "--pd=" | head -1)
	if [ -z "$cmd" ] && [ -f ${feat_dir}/report_log.html ]; then
		cmd=$(grep -h "film_gls" ${feat_dir}/report_log.html | grep -e "--pd=" | head -1 \
			| sed -e 's/<[^>]*>//g' -e 's/&gt;/>/g' -e 's/&lt;/</g' -e 's/&amp;/\&/g')
	fi
	echo "$cmd"
}

make_ols_command() {
	echo "$1" \
		| sed -E 's/^[[:space:]]+//' \
		| sed -E 's#^[^[:space:]]*/film_gls#film_gls#' \
		| sed -E "s#--rn=[^[:space:]]+#--rn=$2#" \
		| sed -E 's/[[:space:]]--(sa|pava|ac|ar)([[:space:]]|$)/ /g' \
		| sed -E 's/[[:space:]]--(ms|tukey|mt|epith)=[^[:space:]]+/ /g' \
		| sed -E 's/[[:space:]]+/ /g; s/[[:space:]]$//; s/$/ --noest/'
}

fir_vasa() {                  # fir_vasa <func_dir> <variant> <tr> <tag>
	local func_dir=$1 variant=$2 tr=$3 tag=$4
	local feat_dir=$func_dir/feat_fir_${variant}.feat
	local ols_dir=$func_dir/film_ols_fir_${variant}

	local film_cmd=$(get_film_command $feat_dir)
	if [ -z "$film_cmd" ] || ! echo "$film_cmd" | grep -q -e "--rn="; then
		echo "$tag: no usable film_gls command in FEAT logs, VasA skipped"; return
	fi
	local ols_cmd=$(make_ols_command "$film_cmd" "$ols_dir")
	rm -rf $ols_dir
	( cd $feat_dir && eval "$ols_cmd" > /dev/null )
	[ -f $ols_dir/res4d.nii.gz ] || { echo "$tag: WARNING - OLS fit wrote no res4d"; return; }
	echo "$ols_cmd" > $ols_dir/film_ols_command.txt
	find $ols_dir -mindepth 1 ! -name res4d.nii.gz ! -name film_ols_command.txt -delete

	cd $ols_dir
	local n=$(fslval res4d.nii.gz dim4)
	seq 1 $n > tmpReg.txt
	fsl_glm -i res4d.nii.gz -d tmpReg.txt --out_res=tmpDetrend.nii.gz -m $feat_dir/mask.nii.gz --demean
	fslpspec tmpDetrend.nii.gz tmpPSD.nii.gz
	fslmaths tmpPSD.nii.gz -sqrt -div $(echo "$n/2" | bc -l) tmpAmp.nii.gz
	local nbins=$(fslval tmpAmp.nii.gz dim4)
	local bw=$(echo "(1/(2*$tr))/$nbins" | bc -l)     # Nyquist / number of bins
	# first bin >= 0.01 Hz and last bin <= 0.08 Hz (bin i has frequency i*bw, i = 1..nbins)
	local lo=$(echo "a=0.01/$bw; scale=0; if (a == a/1) a/1 else a/1 + 1" | bc -l)
	local hi=$(echo "scale=0; 0.08/$bw" | bc -l)
	fslroi tmpAmp.nii.gz tmpBand.nii.gz $((lo-1)) $((hi-lo+1))
	fslmaths tmpBand.nii.gz -Tmean vasaSmooth0mm.nii.gz
	rm -f tmpReg.txt tmp*.nii.gz
	echo "$tag: VasA map done (bins $lo-$hi of $nbins)"
}

process_subject() {
	local subject=$1
	local sub; printf -v sub "%02d" $subject
	for run in $(seq 1 $(num_runs_of $subject)); do
		local func_dir=$project_dir/derivatives/sub-sspr${sub}/func/run-${run}
		for variant in $variants; do
			local tag="sub-${sub} run-${run} fir_${variant}"

			# 1. FIR FEAT
			if [ $run_fir_feat -eq 1 ]; then
				prepare_fir_fsf $subject $run $variant || continue
				cd $func_dir
				rm -rf feat_fir_${variant}.feat
				echo "$tag: running FEAT"
				feat fir_design_${variant}.fsf
				if [ ! -f feat_fir_${variant}.feat/stats/pe${N_BINS}.nii.gz ]; then
					echo "$tag: ERROR - no stats (see report_log.html)"
				elif [ ! -f feat_fir_${variant}.feat/stats/threshac1.nii.gz ]; then
					echo "$tag: WARNING - no threshac1, FILM may have failed"
				fi
			fi

			# 2. OLS residuals + VasA map
			if [ $run_vasa -eq 1 ]; then
				if [ -f $func_dir/feat_fir_${variant}.feat/stats/pe${N_BINS}.nii.gz ]; then
					fir_vasa $func_dir $variant $(tr_of $subject) "$tag"
				else
					echo "$tag: no FIR FEAT output, VasA skipped"
				fi
			fi
		done
	done
}

for subject in {1..41}; do
	process_subject $subject &
done
wait
echo "FIR FEATs done."
