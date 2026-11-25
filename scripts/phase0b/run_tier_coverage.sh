#!/usr/bin/env bash
# Recompute observed coverage for config/liability_tiers.yaml. Rerun after ANY edit to the
# tier table. Offline; needs the outputs of run_census_inventory.sh and
# run_census_donor_overlap.sh, plus cite_annotated_metadata.tsv.
#
# Usage: scripts/phase0b/run_tier_coverage.sh [path/to/liability_tiers.yaml]
# Env:   OSARC_PY
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
cfg="${1:-$repo/config/liability_tiers.yaml}"
d="$repo/data/interim/phase0b"
py="${OSARC_PY:-$HOME/miniforge3/envs/osarc-cart/bin/python}"
[[ -x "$py" ]] || { echo "ERROR: set OSARC_PY to the osarc-cart python" >&2; exit 1; }
for f in census_cells.parquet census_donor_persons.tsv cite_annotated_metadata.tsv; do
  [[ -f "$d/$f" ]] || { echo "ERROR: missing $d/$f" >&2; exit 1; }
done
mkdir -p "$d/logs"
log="$d/logs/tier_coverage_$(date +%Y%m%dT%H%M%S).log"
{ echo "date: $(date -Iseconds)"; echo "config: $cfg ($(sha256sum "$cfg" | cut -c1-12))"; echo; } | tee "$log"
"$py" -I "$here/tier_coverage.py" "$cfg" "$d" "$d/tier_coverage.tsv" 2>&1 | tee -a "$log"
