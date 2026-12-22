#!/usr/bin/env bash
set -euo pipefail
source "$(dirname -- "${BASH_SOURCE[0]}")/common.sh"
mode=${1:-actor}
case "$mode" in actor|base) ;; *) echo 'Choose actor or base'; exit 2;; esac
case_path=$(cat "$EXPERIMENT_ROOT/output/latest_${mode}.txt")
echo "Results: $case_path"
cat "$case_path/run_summary.json"
cat "$case_path/timing.csv"
echo "Per-group timing: $case_path/group_timing.csv"
echo "Raw logs and NetCDF: $case_path/detailed/groups/group_*/"
