#!/usr/bin/env bash
set -euo pipefail
bundle=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
mode=${1:-actor}
case "$mode" in actor|base) ;; *) echo 'Usage: bash run_pilot.sh actor|base [physical_gpu]'; exit 2;; esac
exec bash "$bundle/run_${mode}.sh" --limit 32 --smoke-hours 48 --gpus "${2:-0}"
