#!/usr/bin/env bash
# Rerun the cross-dataset donor overlap check without any assistant in the loop.
#
# Requires data/interim/phase0b/census_cells.parquet (run_census_inventory.sh first).
#
# Usage:
#   scripts/phase0b/run_census_donor_overlap.sh            # offline if the cache exists,
#                                                          # else fetch donor attributes
#   scripts/phase0b/run_census_donor_overlap.sh --refresh  # force a fresh Census fetch
#
# Environment overrides: OSARC_PY, CENSUS_VERSION (default pinned 2025-11-08).
#
# Outputs (data/interim/phase0b/):
#   census_datasets.parquet, census_donor_attributes.parquet   cache (Census fetch)
#   census_donor_label_overlap.tsv    every label in >1 dataset, classified R1-R4
#   census_donor_persons.tsv          record -> person-cluster keys
#   census_organ_donors.tsv           records vs estimated persons, organ x suspension
#   census_compartment_donors.tsv     same, per cell type (what donor floors read)
#   logs/census_donor_overlap_<timestamp>.log
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
out_dir="$repo/data/interim/phase0b"
prefix="$out_dir/census"

py="${OSARC_PY:-}"
if [[ -z "$py" ]]; then
  for cand in "${MAMBA_ROOT_PREFIX:-}/envs/osarc-cart/bin/python" \
              "$HOME/miniforge3/envs/osarc-cart/bin/python" \
              "$HOME/mambaforge/envs/osarc-cart/bin/python"; do
    [[ -x "$cand" ]] && { py="$cand"; break; }
  done
fi
[[ -n "$py" && -x "$py" ]] || {
  echo "ERROR: osarc-cart python not found; set OSARC_PY=/path/to/python." >&2; exit 1; }

[[ -f "$prefix"_cells.parquet ]] || {
  echo "ERROR: $prefix""_cells.parquet missing; run run_census_inventory.sh first." >&2; exit 1; }

args=("$prefix")
[[ -n "${CENSUS_VERSION:-}" ]] && args+=(--census-version "$CENSUS_VERSION")
case "${1:-}" in
  --refresh) mode="fetch" ;;
  "") if [[ -f "$prefix"_datasets.parquet && -f "$prefix"_donor_attributes.parquet ]]; then
        mode="cache"; else mode="fetch"; fi ;;
  -h|--help) sed -n '2,22p' "$0"; exit 0 ;;
  *) echo "unknown argument: $1 (try --help)" >&2; exit 2 ;;
esac
[[ "$mode" == "cache" ]] && args+=(--from-cache)

mkdir -p "$out_dir/logs"
log="$out_dir/logs/census_donor_overlap_$(date +%Y%m%dT%H%M%S).log"
{
  echo "date:   $(date -Iseconds)"
  echo "python: $py"
  echo "mode:   $mode"
  echo "cmd:    $py -I $here/census_donor_overlap.py ${args[*]}"
  echo
} | tee "$log"
"$py" -I "$here/census_donor_overlap.py" "${args[@]}" 2>&1 | tee -a "$log"
echo "log: $log"
