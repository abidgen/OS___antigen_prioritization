#!/usr/bin/env bash
# Export residual matrices for every finished inferCNV run that lacks them. Rerun-safe.
set -uo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"; cd "$repo"
rs="${OSARC_INFERCNV_RSCRIPT:-$HOME/miniforge3/envs/osarc-infercnv/bin/Rscript}"
for d in data/interim/phase1b/infercnv_output/*/; do
  p="$(basename "$d")"
  [[ -f "$d/run.final.infercnv_obj" ]] || { echo "[$p] no object yet"; continue; }
  [[ -f "$d/residuals.tsv.gz" ]] && { echo "[$p] residuals present"; continue; }
  "$rs" scripts/phase1b/extract_infercnv_residuals.R "$d" "$p" 2>&1 | sed "s/^/[$p] /"
done
