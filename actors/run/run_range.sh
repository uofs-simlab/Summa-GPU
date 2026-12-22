#!/usr/bin/env bash
set -euo pipefail
bundle=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
mode=${1:?Usage: bash run_range.sh actor|base START COUNT GPUS [HOURS]}
case "$mode" in actor|base) ;; *) echo 'Choose actor or base'; exit 2;; esac
start=${2:?Specify start GRU};count=${3:?Specify GRU count};gpus=${4:?Specify physical GPU list}
args=(--start-gru "$start" --grus "$count" --gpus "$gpus")
if [[ -n "${5:-}" ]]; then args+=(--smoke-hours "$5"); fi
exec bash "$bundle/run_${mode}.sh" "${args[@]}"
