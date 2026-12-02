#!/usr/bin/env bash
# Run inferCNV for every patient, sequentially, in the dedicated env. Resumable: a patient
# whose output directory already holds a residual matrix is skipped, so an interrupted run
# continues where it stopped.
set -uo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
cd "$repo"
rs="${OSARC_INFERCNV_RSCRIPT:-$HOME/miniforge3/envs/osarc-infercnv/bin/Rscript}"
threads="${OSARC_THREADS:-6}"
in_root="data/interim/phase1b/infercnv_input"
out_root="data/interim/phase1b/infercnv_output"
go="data/interim/phase1b/gene_order_gencode_v32.tsv"
mkdir -p "$out_root" "data/interim/phase1b/logs"

for d in "$in_root"/*; do
  p="$(basename "$d")"
  o="$out_root/$p"
  if compgen -G "$o/infercnv*observations.txt" > /dev/null; then
    echo "[$p] already done, skipping"; continue
  fi
  echo "[$p] starting $(date -u +%H:%M:%S)"
  "$rs" scripts/phase1b/run_infercnv.R "$d" "$go" "$o" "$p" "$threads" \
    > "data/interim/phase1b/logs/infercnv_${p}.log" 2>&1
  code=$?
  echo "[$p] exit $code $(date -u +%H:%M:%S)"
done
echo "ALL INFERCNV RUNS ATTEMPTED"
