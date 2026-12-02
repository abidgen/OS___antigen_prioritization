#!/usr/bin/env bash
# Targeted inferCNV reruns for the scDblFinder propagated sensitivity (BC16, BC5 only).
# Same settings as the primary runs; only the input cell set differs.
set -uo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
cd "$repo"
rs="${OSARC_INFERCNV_RSCRIPT:-$HOME/miniforge3/envs/osarc-infercnv/bin/Rscript}"
threads="${OSARC_THREADS:-6}"
in_root="data/interim/phase1b/infercnv_input_scdbl"
out_root="data/interim/phase1b/infercnv_output_scdbl"
go="data/interim/phase1b/gene_order_gencode_v32.tsv"
mkdir -p "$out_root" "data/interim/phase1b/logs"
for d in "$in_root"/*; do
  p="$(basename "$d")"; o="$out_root/$p"
  if [[ -f "$o/residuals.tsv.gz" ]]; then echo "[$p] already done"; continue; fi
  echo "[$p] starting $(date -u +%H:%M:%S)"
  "$rs" scripts/phase1b/run_infercnv.R "$d" "$go" "$o" "$p" "$threads" \
    > "data/interim/phase1b/logs/infercnv_scdbl_${p}.log" 2>&1
  echo "[$p] exit $? $(date -u +%H:%M:%S)"
  "$rs" scripts/phase1b/extract_infercnv_residuals.R "$o" "$p" \
    >> "data/interim/phase1b/logs/infercnv_scdbl_${p}.log" 2>&1
  echo "[$p] residuals exit $? $(date -u +%H:%M:%S)"
done
echo "TARGETED RERUNS DONE"
