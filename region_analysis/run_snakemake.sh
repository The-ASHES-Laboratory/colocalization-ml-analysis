#!/usr/bin/env bash
set -euo pipefail
# By Carter Clinton, Ph.D.

# Auto-detect project root from this script's location
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="${SCRIPT_DIR}"

cd "${PROJECT_ROOT}"

# Ensure tabix is available (set TABIX_BIN if not on PATH)
export TABIX_BIN="${TABIX_BIN:-tabix}"

if [ "$#" -gt 0 ]; then
  SNAKE_ARGS="$*"
else
  SNAKE_ARGS="--cores 4"
fi

# Run Snakemake (activate your snakemake conda env first: conda activate la_multitrait)
env TMPDIR="${PROJECT_ROOT}/tmp" \
    SNAKEMAKE_TMPDIR="${PROJECT_ROOT}/tmp" \
    PYTHONPATH="${PROJECT_ROOT}" \
    snakemake ${SNAKE_ARGS}
