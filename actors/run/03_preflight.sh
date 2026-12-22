#!/usr/bin/env bash
set -euo pipefail
source "$(dirname -- "${BASH_SOURCE[0]}")/common.sh"
for mode in actor base; do
  (
    env_script="${ACTOR_ENV_SCRIPT:-}"
    if [[ "$mode" == base ]]; then env_script="${BASE_ENV_SCRIPT:-}"; fi
    if [[ -n "$env_script" ]]; then source "$env_script"; fi
    unset LD_PRELOAD SUMMA_REDUCTION_GRID
    if [[ "$mode" == actor && -n "${ACTOR_REDUCTION_LIBRARY:-}" ]]; then
      export LD_PRELOAD="$ACTOR_REDUCTION_LIBRARY" SUMMA_REDUCTION_GRID=1
    fi
    python3 "$bundle/runtime/experiment.py" preflight --mode "$mode"
  )
done
