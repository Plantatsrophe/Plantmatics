#!/usr/bin/env bash
# scripts/pipeline/sh/pipe_preflight_cohort_a.sh - Thin shell launcher for scripts/pipeline/preflight_cohort.py.

_pipe_run_preflight_subset_filter() {
  local _root_data="${1:-}"
  if [[ -z "${_root_data}" ]]; then
    _root_data="${PROJECT_ROOT}/data"
  fi
  echo "[Preflight] Balancing/filtering ${RUN_DIR}/data/tables/ for taxa='${CUSTOM_TAXA_CSV:-}' focal='${FOCAL_TAXON:-}' exclude='${EXCLUDE_TAXON_CSV:-}' determiner_tier='${DETERMINER_TIER:-}' exclude_misidentified='${EXCLUDE_MISIDENTIFIED:-false}' spatial_thin_km='${SPATIAL_THIN_KM:-0}' max_per_state='${MAX_PER_STATE:-}' max_per_region='${MAX_PER_REGION:-}' no_spatial_weights='${NO_SPATIAL_WEIGHTS:-false}'..."
  "${PYTHON_MAIN}" "${PROJECT_ROOT}/scripts/pipeline/preflight_cohort.py" \
    "${RUN_DIR}" "${_root_data}" "${FOCAL_TAXON:-}" "${EXCLUDE_TAXON_CSV:-}" \
    "${INTRASPECIFIC_MODE:-false}" "${GOLD_ANCHORS:-75}" "${DETERMINER_TIER:-}" \
    "${EXCLUDE_MISIDENTIFIED:-false}" "${TRIAGE_SOURCE:-ALL}" "${AUTO_NEIGHBORS:-false}" \
    "${MIN_AFFINITY:-0.03}" "${SPATIAL_THIN_KM:-0}" "${MAX_PER_STATE:-}" "${MAX_PER_REGION:-}" \
    "${NO_SPATIAL_WEIGHTS:-false}" "${REUSE_CANONICAL_DATA:-false}" "${CUSTOM_TAXA_CSV:-}" \
    "${SEED_DATA_DIR:-}" "${START_STEP:-1}" "${USDA_COUNTY_FILTER:-}" \
    "${USDA_COUNTY_BUFFER_KM:-50.0}" "${USDA_EXEMPT_GOLD:-true}" \
    "${PROJECT_ROOT}" "${GEOGRAPHIC_SCOPE:-eastern_na}" "${INCLUDE_WESTERN:-false}" \
    "${REASSIGNED_FROM:-}"
}

run_preflight_subset_filter() {
  _pipe_run_preflight_subset_filter "$@"
}
