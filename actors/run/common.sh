#!/usr/bin/env bash
set -euo pipefail
bundle=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
config=${EXPERIMENT_CONFIG:-"$bundle/experiment.env"}
if [[ ! -f "$config" ]]; then
  echo "Copy $bundle/experiment.env.example to $bundle/experiment.env and fill the build/settings paths."
  exit 2
fi
source "$config"
export EXPERIMENT_BUNDLE="$bundle"
export PYTHONUNBUFFERED=1
