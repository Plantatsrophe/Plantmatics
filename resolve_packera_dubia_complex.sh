#!/usr/bin/env bash
# ==============================================================================
# Script: resolve_packera_dubia_complex.sh
# Description:
#   Convenience launcher for the six-stage Packera dubia species-complex
#   discovery, congeneric misidentification purge, purified intraspecific
#   delimitation, unconfounded 15 km spatial/monographer sensitivity audits,
#   and supervised candidate-lineage diagnosability workflow inside a single
#   timestamped parent folder runs/<prefix>_YYYYMMDD_HHMMSS/.
#   Forwards all CLI flags (--focal-taxon, --prefix, --parent-run-id,
#   --discovery-run-id, --geographic-scope, --gold-anchors, --spatial-thin-km,
#   --resume, --force, --gold-only, --skip-harvest, --skip-discovery,
#   --summarize-only, --dry-run, -j/--threads, --gpu-batch-size, --db,
#   --output-dir) to scripts/pipeline/resolve_focal_species_complex.py.
# ==============================================================================

set -euo pipefail

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export PYTHONPATH="${PROJECT_ROOT}${PYTHONPATH:+:${PYTHONPATH}}"
cd "${PROJECT_ROOT}"

if [[ -x "${PROJECT_ROOT}/.venv/bin/python" ]]; then
  PYTHON_BIN="${PROJECT_ROOT}/.venv/bin/python"
else
  PYTHON_BIN="python3"
fi

exec "${PYTHON_BIN}" "${PROJECT_ROOT}/scripts/pipeline/resolve_focal_species_complex.py" "$@"
