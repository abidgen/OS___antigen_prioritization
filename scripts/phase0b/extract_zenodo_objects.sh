#!/usr/bin/env bash
# Extract the pediatric-atlas analysis objects from the staged Zenodo zips and export their
# cell metadata to TSV. Derived, regenerable outputs (not versioned; ~10 GB of objects).
#
#   20250917_cite.zip    -> <interim>/extract_cite_meta/{20250502_Annotated_BM_map,
#                           healthy_ref_combined_9donors,meta_scDbl}.RDS
#   20250917_spatial.zip -> <interim>/extract_spatial/adata_spatial_annotated.h5ad
#   Seurat meta.data     -> <interim>/phase0b/cite_annotated_metadata.tsv   (annotated map)
#                           <interim>/phase0b/cite_9donor_metadata.tsv      (9-donor reference)
#
# Zip CRCs are checked on extraction (unzip -t first). Raw zips stay untouched.
# Usage: scripts/phase0b/extract_zenodo_objects.sh [INTERIM_DIR]   (default data/interim)
# Env:   OSARC_RSCRIPT   Needs ~11 GB free disk; ran on a 30 GB-RAM workstation (6.4 GB RDS).
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
raw="$repo/data/raw/zenodo_18632238"
interim="${1:-$repo/data/interim}"
rs="${OSARC_RSCRIPT:-$HOME/miniforge3/envs/osarc-cart/bin/Rscript}"
[[ -x "$rs" ]] || { echo "ERROR: set OSARC_RSCRIPT to the osarc-cart Rscript" >&2; exit 1; }
(cd "$raw" && awk -F'\t' '!/^#/ && $4=="OK"{n++} END{exit !(n==5)}' MANIFEST.txt) \
  || { echo "ERROR: Zenodo MANIFEST does not show 5 verified files" >&2; exit 1; }

extract() {  # zip member outdir
  local z="$1" m="$2" d="$3" f; f="$d/$(basename "$m")"
  mkdir -p "$d"
  if [[ -f "$f" ]]; then echo "exists: $f"; return; fi
  unzip -tqq "$z" "$m"
  unzip -p "$z" "$m" > "$f.partial" && mv "$f.partial" "$f"
  echo "extracted $(basename "$m")"
}
for m in 20250502_Annotated_BM_map.RDS healthy_ref_combined_9donors.RDS meta_scDbl.RDS; do
  extract "$raw/20250917_cite.zip" "20250917_cite/output/$m" "$interim/extract_cite_meta"
done
sp_member="$(unzip -Z1 "$raw/20250917_spatial.zip" | grep -v '^__MACOSX' | grep '/adata_spatial_annotated.h5ad$')"
extract "$raw/20250917_spatial.zip" "$sp_member" "$interim/extract_spatial"

mkdir -p "$interim/phase0b"
"$rs" "$here/export_seurat_meta.R" "$interim/extract_cite_meta/20250502_Annotated_BM_map.RDS" \
  "$interim/phase0b/cite_annotated_metadata.tsv" > "$interim/phase0b/cite_annotated_metadata.summary.txt"
"$rs" "$here/export_seurat_meta.R" "$interim/extract_cite_meta/healthy_ref_combined_9donors.RDS" \
  "$interim/phase0b/cite_9donor_metadata.tsv" > "$interim/phase0b/cite_9donor_metadata.summary.txt"
(cd "$interim/phase0b" && sha256sum cite_annotated_metadata.tsv cite_9donor_metadata.tsv)
