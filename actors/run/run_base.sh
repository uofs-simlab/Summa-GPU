#!/usr/bin/env bash
set -euo pipefail
source "$(dirname -- "${BASH_SOURCE[0]}")/common.sh"
if [[ -n "${BASE_ENV_SCRIPT:-}" ]]; then source "$BASE_ENV_SCRIPT"; fi
# Baseline gets neither actor patches nor the actor reduction interposer.
unset LD_PRELOAD SUMMA_REDUCTION_GRID
exec python3 "$bundle/runtime/experiment.py" run --mode base "$@"
