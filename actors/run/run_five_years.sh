#!/usr/bin/env bash
set -euo pipefail
bundle=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
mode=${1:-actor}
case "$mode" in actor|base) ;; *) echo 'Usage: bash run_five_years.sh actor|base [physical_gpu_list]'; exit 2;; esac
exec bash "$bundle/run_${mode}.sh" --gpus "${2:-0}"
