#!/usr/bin/env bash
set -euo pipefail

usage() {
    echo "Usage: $0 <macro> <workers> [input-json] [output-root] [max-files] [max-configs] [analysis-json]" >&2
    echo "Macros: calculate_v2ptrho, calculate_c22deltapt, calculate_pidptcorrelations, calculate_flowGfwOmegaXi, calculate_flowPbpbPikp, calculate_ptspectra, calculate_pid_v2_rp_gap_variance, calculate_pid_charged_sc, calculate_rho2_pid" >&2
    echo "calculate_rho2_pid: a .txt output (default) writes a shard list and <stem>_shards/ without merging" >&2
    exit 2
}

(( $# >= 2 && $# <= 7 )) || usage
macro=$1
workers=$2
default_input=../config/cent_cfg.json
case "$macro" in
    calculate_v2ptrho) default_output=myAnalysisResultV2PtRho.root ;;
    calculate_c22deltapt) default_output=myAnalysisResultC22DeltaPt_pt04.root ;;
    calculate_pidptcorrelations) default_output=myAnalysisResultPidPtCorrelations.root ;;
    calculate_flowGfwOmegaXi) default_output=myAnalysisResultFlowGfwOmegaXi.root ;;
    calculate_flowPbpbPikp) default_output=myAnalysisResultFlowPbpbPikp.root ;;
    calculate_ptspectra) default_output=myAnalysisResultPtSpectra.root ;;
    calculate_pid_v2_rp_gap_variance) default_output=pid_v2_rp_gap_moments.root; default_input=../config/cent_cfg_ampt.json ;;
    calculate_pid_charged_sc) default_output=pid_charged_sc_moments.root; default_input=../config/cent_cfg_ampt.json ;;
    # .txt keeps rho2 batches as a shard list; a .root output merges all
    # batches in one process, whose memory grows with the statistics.
    calculate_rho2_pid) default_output=rho2_pid_moments.txt; default_input=../config/cent_cfg_ampt.json ;;
    *) usage ;;
esac
[[ $workers =~ ^[1-9][0-9]*$ ]] || usage

input=${3:-$default_input}
output=${4:-$default_output}
max_files=${5:--1}
max_configs=${6:--1}
analysis=${7:-../config/$macro.json}
[[ $max_files =~ ^-?[0-9]+$ && $max_configs =~ ^-?[0-9]+$ ]] || usage
command -v root >/dev/null || { echo "ROOT is not available; load ROOT first" >&2; exit 1; }

cd "$(dirname "$0")"
rho2_list=false
if [[ $macro == calculate_rho2_pid ]]; then
    if [[ $output == *.txt ]]; then
        rho2_list=true
        # Relative to script/, like the other default paths.
        shard_dir="${output%.txt}_shards"
        if [[ -e $shard_dir ]] && [[ -n $(ls -A "$shard_dir") ]]; then
            echo "Shard directory $shard_dir is not empty; choose another output or remove it" >&2
            exit 1
        fi
        mkdir -p "$shard_dir"
    else
        echo "Warning: a .root output merges every rho2 batch in one process; its memory grows with the number of events. Use a .txt output for large inputs." >&2
    fi
fi
part_dir=$(mktemp -d "${TMPDIR:-/tmp}/ampt-shards.XXXXXX")
parts=()
pids=()

root_quote() {
    local value=$1
    value=${value//\\/\\\\}
    value=${value//\"/\\\"}
    printf '%s' "$value"
}

input=$(root_quote "$input")
analysis=$(root_quote "$analysis")
for (( shard = 0; shard < workers; ++shard )); do
    if [[ $rho2_list == true ]]; then
        part="$shard_dir/worker_${shard}.txt"
    else
        part="$part_dir/part_${shard}.root"
    fi
    part_arg=$(root_quote "$part")
    parts+=("$part")
    if [[ $macro == calculate_c22deltapt ]]; then
        # -1 让入口从分析 JSON 的 c22_delta_pt_output.use_pure 读取模式。
        call=$(printf '%s.cpp("%s","%s",%s,%s,-1,"%s",%d,%d)' \
            "$macro" "$input" "$part_arg" "$max_files" "$max_configs" "$analysis" "$shard" "$workers")
    else
        call=$(printf '%s.cpp("%s","%s",%s,%s,"%s",%d,%d)' \
            "$macro" "$input" "$part_arg" "$max_files" "$max_configs" "$analysis" "$shard" "$workers")
    fi
    root -n -l -b -q "$call" >"$part_dir/part_${shard}.log" 2>&1 &
    pids+=("$!")
done

failed=0
for pid in "${pids[@]}"; do
    if ! wait "$pid"; then
        failed=1
    fi
done
for part in "${parts[@]}"; do
    if [[ ! -s $part ]]; then
        failed=1
    fi
done
if (( failed )); then
    echo "A shard failed; logs and partial files are in $part_dir" >&2
    exit 1
fi

if [[ $rho2_list == true ]]; then
    # Concatenate in worker order; each line is an absolute shard path.
    cat "${parts[@]}" > "$output"
    rm -f "${parts[@]}"
    echo "Shard list: $output ($(wc -l < "$output") files in $shard_dir)"
    rm -rf "$part_dir"
    exit 0
fi

printf '%s\n' "${parts[@]}" > "$part_dir/inputs.txt"
output_arg=$(root_quote "$output")
input_list_arg=$(root_quote "$part_dir/inputs.txt")
rho2_merge=false
if [[ $macro == calculate_rho2_pid ]]; then
    rho2_merge=true
fi
merge_call=$(printf 'merge_results.cpp("%s","%s",%s)' "$output_arg" "$input_list_arg" "$rho2_merge")
if ! root -n -l -b -q "$merge_call"; then
    echo "Merge failed; logs and partial files are in $part_dir" >&2
    exit 1
fi
if [[ $macro == calculate_pid_charged_sc ]]; then
    # Verify the baseline and all mergeable variance components, including
    # the matched-sample gap correlator and the common subsample groups.
    check_call=$(printf '{ TFile f("%s", "READ"); bool ok=!f.IsZombie(); for (const char* s : {"Charged","Pion","Kaon","Proton"}) { auto d=f.GetDirectory((std::string("pid-charged-sc/")+s).c_str()); for (const char* n : {"pTwoGapForVariance","pTwoFull","pFourFull","pTwoGapForVarianceByGroup","pTwoFullByGroup","pFourFullByGroup","hFlowVarianceValidEvents"}) { if (!d || !d->Get(n)) ok=false; } } auto d=f.GetDirectory("pid-charged-sc/Charged"); for (const char* n : {"pTwoCharged","pFourCharged","pTwoChargedByGroup","pFourChargedByGroup"}) { if (!d || !d->Get(n)) ok=false; } gSystem->Exit(ok ? 0 : 1); }' "$output_arg")
    if ! root -n -l -b -q -e "$check_call"; then
        echo "Missing SC baseline or flow variance components; logs and partial files are in $part_dir" >&2
        exit 1
    fi
fi
echo "Merged output: $output"
rm -rf "$part_dir"
