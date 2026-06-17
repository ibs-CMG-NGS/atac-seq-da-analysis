#!/usr/bin/env bash
# run_all.sh
# configs/ 안의 모든 프로젝트 config를 순회하며 Snakemake를 순차 실행.
# Snakemake DAG가 이미 변경분만 다시 계산하므로, 조건/로직을 바꾼 뒤
# 일괄 실행해서 모든 프로젝트의 최신 결과를 유지하는 용도.
#
# Usage:
#   ./run_all.sh                              # configs/config_*.y*ml 전체 실행
#   ./run_all.sh -i "*pym*"                   # pym이 포함된 config만 실행
#   ./run_all.sh -x "*ljh*" -x "*ben*"        # ljh, ben은 제외하고 나머지 실행
#   ./run_all.sh -c 16                        # cores 16으로 실행
#   ./run_all.sh -n                           # dry-run (snakemake --dryrun passthrough)
#
# -i/-x는 여러 번 줄 수 있으며 glob 패턴(config 파일명 기준)으로 매칭됨.
# -i를 하나도 안 주면 전체 대상, -x에 매칭되면 무조건 제외.

set -uo pipefail

CORES=8
DRYRUN=""
INCLUDE_PATTERNS=()
EXCLUDE_PATTERNS=()

usage() {
    grep '^#' "$0" | sed 's/^# \?//' | sed -n '2,16p'
    exit 1
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--include) INCLUDE_PATTERNS+=("$2"); shift 2 ;;
        -x|--exclude) EXCLUDE_PATTERNS+=("$2"); shift 2 ;;
        -c|--cores)   CORES="$2"; shift 2 ;;
        -n|--dry-run) DRYRUN="--dryrun"; shift ;;
        -h|--help)    usage ;;
        *) echo "Unknown option: $1" >&2; usage ;;
    esac
done

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

LOG_DIR="logs/batch_run"
mkdir -p "$LOG_DIR"

matches_any() {
    local name="$1"; shift
    local pattern
    for pattern in "$@"; do
        [[ "$name" == $pattern ]] && return 0
    done
    return 1
}

shopt -s nullglob
configs=(configs/config_*.yaml configs/config_*.yml)
shopt -u nullglob
IFS=$'\n' configs=($(printf '%s\n' "${configs[@]}" | sort)); unset IFS

targets=()
for cfg in "${configs[@]}"; do
    name="$(basename "$cfg")"
    if [[ ${#INCLUDE_PATTERNS[@]} -gt 0 ]] && ! matches_any "$name" "${INCLUDE_PATTERNS[@]}"; then
        continue
    fi
    if [[ ${#EXCLUDE_PATTERNS[@]} -gt 0 ]] && matches_any "$name" "${EXCLUDE_PATTERNS[@]}"; then
        continue
    fi
    targets+=("$cfg")
done

if [[ ${#targets[@]} -eq 0 ]]; then
    echo "실행 대상 config가 없습니다 (include/exclude 패턴 확인 필요)."
    exit 1
fi

echo "=== 실행 대상 (${#targets[@]}개) ==="
printf '  %s\n' "${targets[@]}"
echo

declare -A STATUS
for cfg in "${targets[@]}"; do
    name="$(basename "$cfg" | sed -E 's/\.ya?ml$//')"
    log="$LOG_DIR/${name}.log"
    echo ">>> [$name] snakemake --configfile $cfg --cores $CORES $DRYRUN"
    if snakemake --configfile "$cfg" --cores "$CORES" $DRYRUN > "$log" 2>&1; then
        STATUS["$name"]="OK"
        echo "    OK (log: $log)"
    else
        STATUS["$name"]="FAILED"
        echo "    FAILED (log: $log)"
    fi
    echo
done

echo "=== 결과 요약 ==="
for name in "${!STATUS[@]}"; do
    printf '  %-30s %s\n' "$name" "${STATUS[$name]}"
done

for name in "${!STATUS[@]}"; do
    [[ "${STATUS[$name]}" == "FAILED" ]] && exit 1
done
exit 0
