#!/usr/bin/env bash
set -euo pipefail
source "$(dirname -- "${BASH_SOURCE[0]}")/common.sh"
if [[ -n "${ACTOR_ENV_SCRIPT:-}" ]]; then source "$ACTOR_ENV_SCRIPT"; fi
unset LD_PRELOAD SUMMA_REDUCTION_GRID
if [[ -n "${ACTOR_REDUCTION_LIBRARY:-}" ]]; then
  export LD_PRELOAD="$ACTOR_REDUCTION_LIBRARY" SUMMA_REDUCTION_GRID=1
fi
exec python3 "$bundle/runtime/experiment.py" run --mode actor "$@"
