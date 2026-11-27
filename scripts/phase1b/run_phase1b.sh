#!/usr/bin/env bash
# Reproduce Phase 1b through the normal-tissue liability checkpoint, in dependency order.
#
# Usage:  scripts/phase1b/run_phase1b.sh [--skip-atlas]
#   --skip-atlas   skip the R export (needs the 6.1 GB RDS and ~5 min); reuses atlas_*.tsv
# Env:    OSARC_PY, OSARC_RSCRIPT
#
# Steps 5-10. Resumable: census_evidence.py skips compartments already cached under
# data/interim/phase1b/per-compartment/. Nothing here touches GSE16091.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
cd "$repo"
export OSARC_PY="${OSARC_PY:-$HOME/miniforge3/envs/osarc-cart/bin/python}"
export OSARC_RSCRIPT="${OSARC_RSCRIPT:-$HOME/miniforge3/envs/osarc-cart/bin/Rscript}"
py="$OSARC_PY"; rs="$OSARC_RSCRIPT"
[[ -x "$py" ]] || { echo "ERROR: set OSARC_PY" >&2; exit 1; }
atlas=1
for a in "$@"; do case "$a" in --skip-atlas) atlas=0;; *) echo "unknown: $a" >&2; exit 2;; esac; done

out="data/interim/phase1b"
ts="$(date -u +%Y%m%dT%H%M%S)"
mkdir -p "$out/logs"
exec > >(tee -a "$out/logs/run_phase1b_${ts}.log") 2>&1
echo "== run_phase1b ${ts}Z =="

echo; echo "-- step 5: candidate universe"
"$py" -I scripts/phase1b/candidate_universe.py . "$out/candidate_universe.tsv"

if [[ $atlas -eq 1 ]]; then
  echo; echo "-- step 2/6: atlas count-to-metadata join + marrow export (R)"
  "$rs" scripts/phase1b/atlas_counts_export.R \
    data/interim/extract_cite_meta/20250502_Annotated_BM_map.RDS \
    "$out/candidate_universe.tsv" "$out/atlas"
else
  echo; echo "-- step 2/6: atlas export SKIPPED (--skip-atlas), reusing $out/atlas_*.tsv"
fi

echo; echo "-- step 6: tumor input ingestion validation"
"$py" -I scripts/phase1b/validate_tumor_inputs.py . "$out"

echo; echo "-- step 7: marrow donor-level liability evidence"
"$py" -I scripts/phase1b/marrow_evidence.py . "$out"

echo; echo "-- step 8: Census donor- and compartment-level evidence (resumable)"
"$py" -I scripts/phase1b/census_evidence.py . "$out"

echo; echo "-- step 9: GTEx organ-level evidence + threshold sensitivity"
"$py" -I scripts/phase1b/gtex_evidence.py . "$out"

echo; echo "-- step 10: integrated Tier A gate + coverage census"
"$py" -I scripts/phase1b/integrate_liability.py . "$out"

echo; echo "-- benchmark and control report (liability axis only)"
"$py" -I scripts/phase1b/benchmark_liability_report.py . "$out"

echo; echo "-- tests"
"$py" -m pytest tests/ -q

echo; echo "== run_phase1b done =="
