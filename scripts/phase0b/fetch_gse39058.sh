#!/usr/bin/env bash
# Fetch GSE39058 series-matrix files into immutable data/raw/GSE39058/, record sha256, then
# build the platform -> GSM -> patient manifest. Safe to rerun: existing raw files are kept
# and re-verified against the recorded checksums, never overwritten.
#
# Usage: scripts/phase0b/fetch_gse39058.sh        (env override: OSARC_PY)
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
raw="$repo/data/raw/GSE39058"
out="$repo/data/interim/phase0b/gse39058_manifest.tsv"
py="${OSARC_PY:-$HOME/miniforge3/envs/osarc-cart/bin/python}"
[[ -x "$py" ]] || { echo "ERROR: set OSARC_PY to the osarc-cart python" >&2; exit 1; }
base="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE39nnn/GSE39058/matrix"
files=(GSE39058-GPL14951_series_matrix.txt.gz GSE39058-GPL15762_series_matrix.txt.gz)

mkdir -p "$raw"
for f in "${files[@]}"; do
  if [[ ! -f "$raw/$f" ]]; then
    tmp="$(mktemp "$raw/.partial.XXXXXX")"
    curl -fsSL -o "$tmp" "$base/$f"
    gzip -t "$tmp"
    mv "$tmp" "$raw/$f"
    chmod 0444 "$raw/$f"
    echo "fetched $f ($(date -Iseconds))" >> "$raw/ACCESS_LOG.txt"
  fi
done
if [[ -f "$raw/SHA256SUMS" ]]; then
  (cd "$raw" && sha256sum -c SHA256SUMS)
else
  (cd "$raw" && sha256sum "${files[@]}" > SHA256SUMS && chmod a-w SHA256SUMS)
fi
"$py" -I "$here/gse39058_manifest.py" "$out" "${files[@]/#/$raw/}"
