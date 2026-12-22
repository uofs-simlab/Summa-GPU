#!/usr/bin/env bash
set -euo pipefail
source "$(dirname -- "${BASH_SOURCE[0]}")/common.sh"
if [[ -n "${ACTOR_ENV_SCRIPT:-}" ]]; then source "$ACTOR_ENV_SCRIPT"; fi
if [[ "${INPUT_LAYOUT:-packed}" == direct ]]; then
  exec python3 "$bundle/runtime/prepare_direct.py"
fi
exec python3 "$bundle/runtime/prepare_inputs.py"
