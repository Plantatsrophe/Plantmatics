#!/usr/bin/env bash
# evaluate_packera_sp_nov.sh - Root wrapper for independent Packera sp. nov. 5-stream evaluation.
set -euo pipefail

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY_BIN="${PROJECT_ROOT}/.venv/bin/python"
if [[ ! -x "${PY_BIN}" ]]; then
  PY_BIN="$(command -v python3)"
fi

exec "${PY_BIN}" "${PROJECT_ROOT}/scripts/pipeline/evaluate_novel_taxa.py" "$@"
