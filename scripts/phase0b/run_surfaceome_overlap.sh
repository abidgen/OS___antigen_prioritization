#!/usr/bin/env bash
# Per-assay measurability of the Bausch-Fluck surfaceome (2,886 proteins) in the pediatric
# atlas assays. Offline; needs fetch_surfaceome.sh, fetch_hgnc.sh, adt_gene_map.py outputs and
# the Zenodo CITE zip.
#
# Usage: scripts/phase0b/run_surfaceome_overlap.sh [SURFACEOME_DAY] [HGNC_DAY]
#        (defaults: the newest staged snapshot of each)
# Env:   OSARC_PY
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
d="$repo/data/interim/phase0b"
newest() { ls -1d "$1"/*/ 2>/dev/null | sort | tail -1 | xargs -r basename; }
sday="${1:-$(newest "$repo/data/raw/surfaceome")}"
hday="${2:-$(newest "$repo/data/raw/hgnc")}"
surf="$repo/data/raw/surfaceome/$sday/pnas.1808790115.sd01.xls"
hgnc="$repo/data/raw/hgnc/$hday/hgnc_complete_set.txt"
cite="$repo/data/raw/zenodo_18632238/20250917_cite.zip"
py="${OSARC_PY:-$HOME/miniforge3/envs/osarc-cart/bin/python}"
[[ -x "$py" ]] || { echo "ERROR: set OSARC_PY to the osarc-cart python" >&2; exit 1; }
for f in "$surf" "$hgnc" "$cite" "$d/adt_gene_map.tsv" "$d/xenium_panel_476.tsv"; do
  [[ -f "$f" ]] || { echo "ERROR: missing $f" >&2; exit 1; }
done
(cd "$repo/data/raw/surfaceome/$sday" && sha256sum -c --quiet SHA256SUMS)
mkdir -p "$d/logs"
log="$d/logs/surfaceome_overlap_$(date +%Y%m%dT%H%M%S).log"
{ echo "date: $(date -Iseconds)"; echo "surfaceome: $surf"; echo "hgnc: $hgnc"; echo; } | tee "$log"
"$py" -I "$here/surfaceome_overlap.py" "$surf" "$hgnc" "$d/adt_gene_map.tsv" \
  "$d/xenium_panel_476.tsv" "$cite" "$d/surfaceome_measurability" \
  --sheet 11.7_Surfaceome --header-row 1 --expect-rows 2886 2>&1 | tee -a "$log"
