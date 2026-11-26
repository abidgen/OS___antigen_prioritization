#!/usr/bin/env bash
# Reproduce ALL of Phase 0b, in dependency order, with no assistant in the loop.
#
# Every number in data/interim/phase0b/INVENTORY.md and data_provenance.md comes from a step
# below. Steps are idempotent: fetches re-verify staged files and never overwrite them, so a
# rerun on a machine that already has data/raw/ is an integrity check plus a recompute.
#
# Usage:  scripts/phase0b/run_all_phase0b.sh [--skip-heavy] [--census-extract]
#   --skip-heavy      skip the Zenodo md5 re-verification (15 GB) and the RDS/h5ad extraction +
#                     Seurat metadata export (~10 GB written, needs R); use when they already exist
#   --census-extract  also run the full Census expression extract (network, long; resumable,
#                     skips compartments already in its MANIFEST.tsv)
# Env:    OSARC_PY, OSARC_RSCRIPT (default: the osarc-cart env)
#
# MANUAL INPUTS (no scriptable source; see data_provenance.md):
#   - data/raw/GSE253355_paper/: Cell supplement, not open access via Europe PMC. Download
#     mmc1.xlsx + mmc2.xlsx from doi:10.1016/j.cell.2024.04.013 in a browser, then
#       scripts/phase0b/stage_local_copy.sh GSE253355_paper "<why>" "<origin>" mmc1.xlsx mmc2.xlsx
#   - The Europe PMC bundles (surfaceome, GSE152048 paper) are scripted but the endpoint is
#     flaky (truncated 200s, 500s). On failure, download the bundle by hand and pass
#     --from-zip PATH to the same fetch script.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
cd "$repo"
export OSARC_PY="${OSARC_PY:-$HOME/miniforge3/envs/osarc-cart/bin/python}"
py="$OSARC_PY"
[[ -x "$py" ]] || { echo "ERROR: set OSARC_PY to the osarc-cart python" >&2; exit 1; }
heavy=1; cx=0
for a in "$@"; do case "$a" in --skip-heavy) heavy=0;; --census-extract) cx=1;; *) echo "unknown: $a" >&2; exit 2;; esac; done
d=data/interim/phase0b; hgnc=data/raw/hgnc/2026-11-24/hgnc_complete_set.txt
mkdir -p "$d/logs"
log="$d/logs/run_all_phase0b_$(date +%Y%m%dT%H%M%S).log"
exec > >(tee -a "$log") 2>&1
step() { echo; echo "=== [$(date +%H:%M:%S)] $*"; }
echo "run_all_phase0b: $(date -Iseconds)  python=$py  heavy=$heavy"

# ---------------------------------------------------------------- 1. raw inputs
step "1a Zenodo 18632238 (pediatric atlas)"
if [[ -f data/raw/zenodo_18632238/MANIFEST.txt ]]; then
  if (( heavy )); then
    (cd data/raw/zenodo_18632238 && awk -F'\t' '!/^#/{print $2"  "$1}' MANIFEST.txt | md5sum -c -)
  else echo "staged; md5 re-verification skipped (--skip-heavy)"; fi
else
  scripts/phase0b/fetch_zenodo.sh --record 18632238 --dest data/raw/zenodo_18632238 --expect-files 5
fi
step "1b HGNC snapshot 2026-11-24";      scripts/phase0b/fetch_hgnc.sh 2026-11-24
step "1c Bausch-Fluck surfaceome";       scripts/phase0b/fetch_surfaceome.sh 2026-11-25
step "1d GSE39058 + manifest";           scripts/phase0b/fetch_gse39058.sh
step "1e GSE21257 series matrix";        scripts/phase0b/fetch_geo.sh GSE21257 matrix GSE21257_series_matrix.txt.gz
step "1f GSE152048 matrices + series matrix"
scripts/phase0b/fetch_geo.sh GSE152048 matrix GSE152048_series_matrix.txt.gz
scripts/phase0b/fetch_geo.sh GSE152048 suppl $(for b in 2 3 5 6 10 11 16 17 20 21 22; do printf 'GSE152048_BC%s.matrix.tar.gz ' "$b"; done)
step "1g GSE152048 paper supplement (clinical table)"
scripts/phase0b/fetch_epmc_supp.sh PMC7730477 GSE152048_paper 41467_2020_20059_MOESM1_ESM.pdf 41467_2020_20059_MOESM12_ESM.xlsx -- 2026-11-25
step "1h GSE245108 metadata (annotation, panel, series matrix)"
scripts/phase0b/fetch_geo.sh GSE245108 suppl GSE245108_Level3M-titrated-cell-annotation.txt.gz \
  GSE245108_Level3R-Titrated-Titration-Annotation.txt.gz GSE245108_titrated_AML_annotation.txt.gz \
  GSE245108_titrated_mix_human.csv.gz
scripts/phase0b/fetch_geo.sh GSE245108 matrix GSE245108_series_matrix.txt.gz
step "1h2 GSE245108 h5 matrices for the sex-gene check (WM22/WF32 + 4 control libraries)"
scripts/phase0b/fetch_geo.sh GSE245108 suppl $(for l in CD34-1 CD34-2 CD271-1 CD271-2 CD34-3 CD34-4 BF21-CD34 WM34-CD34; do
  printf 'GSE245108_%s_filtered_feature_bc_matrix.h5 ' "$l"; done)
step "1i GTEx v10 (md5-verified against the bucket)"; scripts/phase0b/fetch_gtex.sh
step "1j GSE253355 paper tables (manual copy; verify only)"
(cd data/raw/GSE253355_paper/2026-11-25 && sha256sum -c SHA256SUMS) \
  || echo "WARNING: GSE253355_paper not staged — manual step, see header"

# ---------------------------------------------------------------- 2. derived objects
if (( heavy )); then step "2 extract Zenodo objects + export Seurat metadata"; scripts/phase0b/extract_zenodo_objects.sh
else step "2 extraction skipped (--skip-heavy)"; fi
step "2b atlas panels (ADT, Xenium)"
"$py" -I scripts/phase0b/atlas_panels.py data/raw/zenodo_18632238/20250917_cite.zip \
  data/interim/extract_spatial/adata_spatial_annotated.h5ad "$d"

# ---------------------------------------------------------------- 3. Phase 0b analyses
step "3a ADT -> gene maps (atlas, GSE245108)"
"$py" -I scripts/phase0b/adt_gene_map.py "$d/adt_panel_zenodo18632238.tsv" "$hgnc" "$d/adt_gene_map.tsv"
"$py" -I scripts/phase0b/gse245108_panel.py data/raw/GSE245108/GSE245108_titrated_mix_human.csv.gz "$d/adt_panel_gse245108.tsv"
"$py" -I scripts/phase0b/adt_gene_map.py "$d/adt_panel_gse245108.tsv" "$hgnc" "$d/adt_gene_map_gse245108.tsv"
step "3b Census inventory (offline re-tabulation if the parquet exists)"; scripts/phase0b/run_census_inventory.sh
step "3c Census donor overlap";           scripts/phase0b/run_census_donor_overlap.sh
step "3d HSC donors: atlas + GSE245108 (metadata only)"
"$py" -I scripts/phase0b/atlas_hsc_donors.py "$d/cite_annotated_metadata.tsv" data/raw/zenodo_18632238/Figure_scripts.zip "$d/atlas"
"$py" -I scripts/phase0b/gse245108_hsc_donors.py data/raw/GSE245108 "$d/gse245108_hsc"
step "3e detection-probability grid (sampling arithmetic, not a risk estimate)"
"$py" -I scripts/phase0b/detection_probability.py "$d/hsc_detection_probability"
step "3f Tier coverage";                  scripts/phase0b/run_tier_coverage.sh
step "3f2 compartment sub-label x assay coverage (metadata only)"
"$py" -I scripts/phase0b/compartment_sublabel_coverage.py config/liability_tiers.yaml "$d" "$d/compartment_sublabel_coverage.tsv"
step "3g surfaceome measurability";       scripts/phase0b/run_surfaceome_overlap.sh
step "3h benchmark/control panel membership (no expression)"
"$py" -I scripts/phase0b/panel_benchmark_check.py config/benchmarks.yaml "$d/panel_benchmark_check.tsv" \
  atlas_adt="$d/adt_gene_map.tsv" gse245108_adt="$d/adt_gene_map_gse245108.tsv"
step "3i GSE152048 clinical table check + matrix inventory"
"$py" -I scripts/phase0b/gse152048_clinical_check.py data/raw/GSE152048_paper/2026-11-25/41467_2020_20059_MOESM1_ESM.pdf config/gse152048_clinical.tsv
"$py" -I scripts/phase0b/gse152048_inventory.py data/raw/GSE152048 config/gse152048_clinical.tsv "$d/gse152048_inventory.tsv"
step "3j GSE21257 manifest";              "$py" -I scripts/phase0b/gse21257_manifest.py data/raw/GSE21257/GSE21257_series_matrix.txt.gz "$d/gse21257_manifest.tsv"
step "3k GTEx v10 inventory";             "$py" -I scripts/phase0b/gtex_inventory.py data/raw/gtex_v10 "$d/gtex_v10_inventory.tsv"
step "3l GSE245108 sex-gene check of library -> donor assignments (sex genes only)"
"$py" -I scripts/phase0b/gse245108_sex_check.py data/raw/GSE245108 "$d/gse245108_sex_check.tsv"
step "3m Census expression extract: plan (metadata, cross-checked vs tier_coverage)"
"$py" -I scripts/phase0b/census_expression_extract.py plan config/liability_tiers.yaml config/benchmarks.yaml "$hgnc" "$d"
if (( cx )); then step "3n Census expression extract (raw counts, gene universe, per compartment; reuses cells on disk)"
  "$py" -I scripts/phase0b/census_expression_extract.py extract "$d" --prune-obsolete
else step "3n Census expression extract skipped (pass --census-extract)"; fi
step "3o Census extract join check (offline, sex genes only) on every extracted file"
"$py" -I scripts/phase0b/census_expression_extract.py verify "$d"

# ---------------------------------------------------------------- 4. fixture + tests
step "4 mini fixture regeneration check + tests"
"$py" -m pytest -q tests
echo; echo "run_all_phase0b: done $(date -Iseconds); log $log"
