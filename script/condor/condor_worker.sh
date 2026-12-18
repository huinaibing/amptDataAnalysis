#!/usr/bin/env bash
set -euo pipefail

# 参数由 analysis.dag 的 VARS 提供；每个节点的 ProcId 都可能是 0。
die() { echo "错误：$*" >&2; exit 1; }
(( $# == 5 )) || die "用法：condor_worker.sh analysis|merge shard result.root expected-count eos-output"
mode=$1
shard=$2
result=$3
expected=$4
eos_output=$5
[[ $mode == analysis || $mode == merge ]] || die "未知的作业模式。"
[[ $shard =~ ^[0-9]+$ && $expected =~ ^[0-9]+$ ]] || die "分片编号/预期数量无效。"
[[ $eos_output =~ ^(root://[A-Za-z0-9_.:-]+)(//eos/[A-Za-z0-9_./-]+/)$ ]] || die "EOS 输出目录无效。"
eos_endpoint=${BASH_REMATCH[1]}
eos_path=${BASH_REMATCH[2]#/}

scratch=$(pwd -P)
source "$scratch/job_config.sh"
(( shard < SHARD_COUNT )) || die "分片编号超出范围。"
# rho2-pid 的结果是分片清单（.txt）：分析节点上传各批次文件，合并节点只拼接清单，
# 任何节点都不在内存中合并随统计量增长的 THnSparse。
rho2_list=false
result_suffix=.root
if [[ $MACRO == calculate_rho2_pid ]]; then
    rho2_list=true
    result_suffix=.txt
fi
if [[ $mode == analysis ]]; then
    [[ $result == "part_${shard}${result_suffix}" ]] || die "分片输出名不匹配。"
else
    [[ $result == "$OUTPUT_NAME" && $expected == "$SHARD_COUNT" ]] || die "合并输出/数量不匹配。"
fi

[[ -r $ROOT_SETUP ]] || die "找不到普通 ROOT 环境：$ROOT_SETUP"
# LCG/thisroot.sh 可能读取未定义变量；只在加载环境时关闭 nounset。
set +u
source "$ROOT_SETUP"
set -u
command -v root >/dev/null || die "加载环境后仍未找到 root。"
command -v xrdcp >/dev/null || die "加载环境后仍未找到 xrdcp。"
command -v xrdfs >/dev/null || die "加载环境后仍未找到 xrdfs。"
echo "Worker: $(hostname); ROOT setup: $ROOT_SETUP; mode: $mode; shard: $shard"
if command -v root-config >/dev/null; then
    root-config --version
fi

tar -xzf "$scratch/analysis.tar.gz" -C "$scratch"
mkdir -p "$scratch/work"
output="$scratch/work/$result"
cd "$scratch/analysis/script"

root_quote() {
    local value=$1
    value=${value//\\/\\\\}
    value=${value//\"/\\\"}
    printf '%s' "$value"
}

output_arg=$(root_quote "$output")
if [[ $mode == merge && $rho2_list == true ]]; then
    [[ $(wc -l < "$scratch/merge_inputs.txt") -eq $SHARD_COUNT ]] || die "合并清单数量不正确。"
    : > "$output"
    while read -r part_url; do
        [[ -n $part_url ]] || continue
        part_list="$scratch/work/$(basename "$part_url")"
        xrdcp --force "$part_url" "$part_list" || die "无法下载分片清单：$part_url"
        [[ -s $part_list ]] || die "分片清单为空：$part_url"
        while read -r shard_path; do
            [[ -n $shard_path ]] || continue
            xrdfs "$eos_endpoint" stat "$shard_path" > /dev/null || die "EOS 上缺少分片文件：$shard_path"
            printf '%s\n' "$shard_path" >> "$output"
        done < "$part_list"
    done < "$scratch/merge_inputs.txt"
    xrdfs "$eos_endpoint" mkdir -p "$eos_path" || die "无法创建 EOS 输出目录。"
    xrdcp --force "$output" "${eos_output}${result}" || die "分片清单上传 EOS 失败。"
    echo "Verified output: $result ($(wc -l < "$output") shard files); uploaded to ${eos_output}${result}"
    exit 0
fi
if [[ $mode == analysis ]]; then
    if [[ $MACRO == calculate_c22deltapt ]]; then
        # -1 让入口从分析 JSON 的 c22_delta_pt_output.use_pure 读取模式。
        call=$(printf '%s.cpp("../config/input.json","%s",%s,%s,-1,"../config/analysis.json",%s,%s)' \
            "$MACRO" "$output_arg" "$MAX_FILES" "$MAX_CONFIGS" "$shard" "$SHARD_COUNT")
    else
        call=$(printf '%s.cpp("../config/input.json","%s",%s,%s,"../config/analysis.json",%s,%s)' \
            "$MACRO" "$output_arg" "$MAX_FILES" "$MAX_CONFIGS" "$shard" "$SHARD_COUNT")
    fi
else
    [[ $(wc -l < "$scratch/merge_inputs.txt") -eq $SHARD_COUNT ]] || die "合并清单数量不正确。"
    list_arg=$(root_quote "$scratch/merge_inputs.txt")
    rho2_merge=false
    if [[ $MACRO == calculate_rho2_pid ]]; then
        rho2_merge=true
    fi
    call=$(printf 'merge_results.cpp("%s","%s",%s)' "$output_arg" "$list_arg" "$rho2_merge")
fi

# -n 避免用户 rootlogon.C 加载已安装的 O2Physics 同名类。
if ! root -n -l -b -q "$call" 2>&1 | tee "$scratch/work/root.log"; then
    die "ROOT 运行失败。"
fi
if grep -E '^Error in <|^Fatal in <|\*\*\* Break \*\*\*' "$scratch/work/root.log" |
    grep -vE '^Error in <(TNetXNGFile::Open|TFile::TFile|TFile::Open)>: .*([[]3011[]].*No such file or directory|does not exist)' > /dev/null; then
    die "发现 ROOT I/O 错误，拒绝上传部分结果。"
fi
if [[ $mode == analysis ]]; then
    loaded=$(grep -c '^Added input file: ' "$scratch/work/root.log" || true)
    skipped=$(grep -c '^Skipped missing input file: ' "$scratch/work/root.log" || true)
    [[ $((loaded + skipped)) -eq $expected ]] || die "预期 $expected 个输入文件，实际加入 $loaded 个，跳过 $skipped 个。"
    grep -qE '^Processed [0-9]+ AMPT events; wrote ' "$scratch/work/root.log" || die "分析未正常结束。"
    echo "Input files: loaded=$loaded; skipped=$skipped"
else
    grep -q "^Merged $SHARD_COUNT files into " "$scratch/work/root.log" || die "合并未正常结束。"
fi

[[ -s $output ]] || die "输出为空或不存在。"
if [[ $rho2_list == true ]]; then
    # 宏写出的清单是本地绝对路径 work/part_<shard>_NNNNN.root；逐个检查后上传。
    shard_check=$(printf '{ std::ifstream in("%s"); bool ok=true; int n=0; for (std::string p; std::getline(in, p);) { if (p.empty()) continue; ++n; TFile f(p.c_str(), "READ"); ok = ok && !f.IsZombie() && !f.TestBit(TFile::kRecovered) && f.Get("rho2-pid/schema") && f.Get("rho2-pid/Baseline/hPairMoments") && f.Get("rho2-pid/ThreeSubevent/hPairMoments"); } gSystem->Exit(ok && n > 0 ? 0 : 1); }' "$output_arg")
    if ! root -n -l -b -q -e '#include <fstream>' -e "$shard_check"; then
        die "rho2-pid 分片文件检查失败。"
    fi
    xrdfs "$eos_endpoint" mkdir -p "$eos_path" || die "无法创建 EOS 输出目录。"
    eos_list="$scratch/work/eos_${result}"
    : > "$eos_list"
    while read -r shard_file; do
        [[ -n $shard_file ]] || continue
        name=$(basename "$shard_file")
        [[ $name =~ ^part_${shard}_[0-9]+\.root$ ]] || die "分片文件名不匹配：$name"
        xrdcp --force "$shard_file" "${eos_output}${name}" || die "分片文件上传 EOS 失败：$name"
        # 清单记录 EOS FUSE 路径，lxplus 上可直接用 TFile 打开。
        printf '%s%s\n' "$eos_path" "$name" >> "$eos_list"
    done < "$output"
    # 清单最后上传：清单存在即表示其中所有分片已上传。
    xrdcp --force "$eos_list" "${eos_output}${result}" || die "分片清单上传 EOS 失败。"
    echo "Verified output: $result ($(wc -l < "$eos_list") shard files); uploaded to ${eos_output}"
    exit 0
fi
task_arg=$(root_quote "$TASK_DIR")
# 重新打开已关闭的文件，拒绝 zombie、恢复过的文件或缺少任务目录的输出。
check_call=$(printf '{ TFile f("%s", "READ"); auto d = f.GetDirectory("%s"); gSystem->Exit(f.IsZombie() || f.TestBit(TFile::kRecovered) || !d || d->GetListOfKeys()->GetSize() == 0 ? 1 : 0); }' \
    "$output_arg" "$task_arg")
if [[ $MACRO == calculate_pid_charged_sc ]]; then
    # Both analysis shards (including empty shards) and merged files must
    # contain the independent charged baseline before uploading to EOS.
    check_call=$(printf '{ TFile f("%s", "READ"); auto d=f.GetDirectory("pid-charged-sc/Charged"); gSystem->Exit(f.IsZombie() || f.TestBit(TFile::kRecovered) || !d || !d->Get("pTwoCharged") || !d->Get("pFourCharged") || !d->Get("pTwoChargedByGroup") || !d->Get("pFourChargedByGroup") ? 1 : 0); }' "$output_arg")
fi
if ! root -n -l -b -q -e '#include "../external/o2physics/FlowContainerRoot.h"' -e "$check_call"; then
    die "输出 ROOT 文件检查失败。"
fi

# ROOT 结果由 worker 上传；ON_EXIT 只回传日志，不要求失败作业存在 ROOT 文件。
xrdfs "$eos_endpoint" mkdir -p "$eos_path" || die "无法创建 EOS 输出目录。"
xrdcp --force "$output" "${eos_output}${result}" || die "ROOT 结果上传 EOS 失败。"
echo "Verified output: $result; uploaded to ${eos_output}${result}"
