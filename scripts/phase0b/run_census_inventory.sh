#!/usr/bin/env bash
# Rerun the Phase 0b CELLxGENE Census inventory without any assistant in the loop.
#
# Works from any directory: paths resolve from this script's location.
#
# Usage:
#   scripts/phase0b/run_census_inventory.sh            # re-tabulate from the saved parquet
#                                                      # if it exists, else query Census
#   scripts/phase0b/run_census_inventory.sh --refresh  # force a fresh Census query
#                                                      # (network, ~minutes, rewrites parquet)
#
# Environment overrides:
#   OSARC_PY       python interpreter (default: the osarc-cart mamba env)
#   CENSUS_VERSION Census release (default: pinned in census_inventory.py, 2025-11-08)
#
# Outputs (data/interim/phase0b/):
#   census_cells.parquet                 per-cell metadata, five Tier A organs, primary only
#   census_summary.tsv                   organ x suspension_type, all disease states
#   census_normal_summary.tsv            same, disease == normal
#   census_dataset_by_compartment.tsv    organ x suspension x dataset x cell_type, normal only
#   logs/census_inventory_<timestamp>.log
#
# Memory: re-tabulation peaks ~4.5 GB; the fresh query holds all 41M rows as
# categoricals before writing. Do not convert id columns to str (see tabulate()).
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
out_dir="$repo/data/interim/phase0b"
prefix="$out_dir/census"

py="${OSARC_PY:-}"
if [[ -z "$py" ]]; then
  for cand in "${MAMBA_ROOT_PREFIX:-}/envs/osarc-cart/bin/python" \
              "${CONDA_PREFIX_1:-}/envs/osarc-cart/bin/python" \
              "$HOME/miniforge3/envs/osarc-cart/bin/python" \
              "$HOME/mambaforge/envs/osarc-cart/bin/python"; do
    [[ -x "$cand" ]] && { py="$cand"; break; }
  done
fi
[[ -n "$py" && -x "$py" ]] || {
  echo "ERROR: osarc-cart python not found. Create it from env/environment.lock.yml," \
       "or set OSARC_PY=/path/to/python." >&2
  exit 1
}

args=("$prefix")
[[ -n "${CENSUS_VERSION:-}" ]] && args+=(--census-version "$CENSUS_VERSION")

case "${1:-}" in
  --refresh) mode="query" ;;
  "")        if [[ -f "$prefix"_cells.parquet ]]; then mode="parquet"; else mode="query"; fi ;;
  -h|--help) sed -n '2,25p' "$0"; exit 0 ;;
  *)         echo "unknown argument: $1 (try --help)" >&2; exit 2 ;;
esac
[[ "$mode" == "parquet" ]] && args+=(--from-parquet)

mkdir -p "$out_dir/logs"
log="$out_dir/logs/census_inventory_$(date +%Y%m%dT%H%M%S).log"

{
  echo "date:   $(date -Iseconds)"
  echo "host:   $(hostname)"
  echo "python: $py ($("$py" -I -c 'import sys; print(sys.version.split()[0])'))"
  echo "mode:   $mode"
  echo "cmd:    $py -I $here/census_inventory.py ${args[*]}"
  echo
} | tee "$log"

# -I: isolated mode, so nothing in the cwd or data dirs can shadow a stdlib module.
"$py" -I "$here/census_inventory.py" "${args[@]}" 2>&1 | tee -a "$log"
echo "log: $log"
