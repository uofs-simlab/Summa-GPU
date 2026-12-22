#!/usr/bin/env bash
set -euo pipefail
source "$(dirname -- "${BASH_SOURCE[0]}")/common.sh"
mode=${1:-actor}
case "$mode" in actor|base) ;; *) echo 'Choose actor or base'; exit 2;; esac
case_path=$(cat "$EXPERIMENT_ROOT/output/latest_${mode}.txt")
echo "Watching: $case_path"
exec tail -n 50 -F "$case_path/summa_${mode}.log"
