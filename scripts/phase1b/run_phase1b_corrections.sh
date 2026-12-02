#!/usr/bin/env bash
# Reproduce the owner-requested Phase 1b corrections and sensitivity analyses, in dependency
# order, from the staged primary outputs. Nothing here re-runs QC, clustering or the primary
# inferCNV: those are consumed as they stand, and the primary results are never overwritten.
#
# Usage:  scripts/phase1b/run_phase1b_corrections.sh
# Env:    OSARC_PY, OSARC_INFERCNV_RSCRIPT, OSARC_THREADS
#
# GSE16091 is not touched at any step.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
cd "$repo"
py="${OSARC_PY:-$HOME/miniforge3/envs/osarc-cart/bin/python}"
rs="${OSARC_INFERCNV_RSCRIPT:-$HOME/miniforge3/envs/osarc-infercnv/bin/Rscript}"
out=data/interim/phase1b
mkdir -p "$out/logs"
ts="$(date -u +%Y%m%dT%H%M%S)"
exec > >(tee -a "$out/logs/run_phase1b_corrections_${ts}.log") 2>&1
echo "== run_phase1b_corrections ${ts}Z =="

echo; echo "-- item 1: full-feature tumour evidence (implementation correction)"
"$py" -I scripts/phase1b/full_feature_evidence.py . "$out"

echo; echo "-- item 2: candidate denominator reconciliation, corrected semantics"
"$py" -I scripts/phase1b/denominator_reconciliation.py . "$out"

echo; echo "-- item 2: benchmark investigation (clinical annotations restored, class-stratified)"
"$py" -I scripts/phase1b/benchmark_investigation.py . "$out"

echo; echo "-- item 3: controlled within-patient depth downsampling"
"$py" -I scripts/phase1b/depth_downsampling.py . "$out"

echo; echo "-- item 4a: export QC-passing cells before Scrublet removal"
"$py" -I scripts/phase1b/scdblfinder_export.py . "$out"
echo "-- item 4b: scDblFinder, per patient (R)"
"$rs" scripts/phase1b/run_scdblfinder.R "$out"
echo "-- item 4c: scDblFinder agreement and exclusion sensitivity"
"$py" -I scripts/phase1b/scdblfinder_sensitivity.py . "$out"
echo "-- item 4d/4e: targeted inferCNV reruns and the propagated sensitivity"
"$py" -I scripts/phase1b/scdbl_targeted_rerun_export.py . "$out"
bash scripts/phase1b/run_scdbl_infercnv.sh
"$py" -I scripts/phase1b/scdbl_propagated_sensitivity.py . "$out"

echo; echo "-- item 5: downstream classification sensitivity, consensus propagated"
"$py" -I scripts/phase1b/classification_downstream_sensitivity.py . "$out"

echo; echo "-- item 6: leave-marker-out circularity sensitivity"
"$py" -I scripts/phase1b/leave_marker_out_sensitivity.py . "$out"

echo; echo "-- item 7: indeterminate mesenchymal localization scenarios"
"$py" -I scripts/phase1b/localization_bounds.py . "$out"

echo; echo "-- item 8: GSE21257 bulk, all 53 pre-chemotherapy biopsies"
"$py" -I scripts/phase1b/gse21257_bulk.py . "$out"

echo; echo "-- item 9: Harmony annotation-robustness sensitivity"
"$py" -I scripts/phase1b/harmony_annotation_sensitivity.py . "$out"

echo; echo "-- item 10: integrated 2,801-candidate evidence and attrition"
"$py" -I scripts/phase1b/integrated_pilot_evidence.py . "$out"
"$py" -I scripts/phase1b/eligible40_attrition.py . "$out"

echo; echo "-- item 12: verify published manifests, write the new ones"
"$py" -I scripts/phase1b/make_manifest.py "$out"

echo; echo "-- tests"
PYTHONPATH=src "$py" -m pytest tests/ -q

echo; echo "== done =="
