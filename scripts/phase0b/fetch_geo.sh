#!/usr/bin/env bash
# Fetch named GEO files into immutable data/raw/<GSE>/ and record a sha256 and an access line
# per file. Safe to rerun: files already staged are re-verified against SHA256SUMS and are never
# overwritten. GEO publishes no checksums, so each download is checked for integrity by type
# (gzip -t, tar listing, HDF5 signature) before it is kept.
#
# Usage: scripts/phase0b/fetch_geo.sh GSEnnnnnn {suppl|matrix} FILE [FILE ...]
#   FILE is the exact GEO file name, e.g. GSE21257_series_matrix.txt.gz
set -euo pipefail
[[ $# -ge 3 ]] || { sed -n '2,9p' "$0" >&2; exit 2; }
gse="$1"; kind="$2"; shift 2
[[ "$gse" =~ ^GSE[0-9]{4,}$ ]] || { echo "bad accession: $gse" >&2; exit 2; }
[[ "$kind" == suppl || "$kind" == matrix ]] || { echo "kind must be suppl|matrix" >&2; exit 2; }
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
raw="$repo/data/raw/$gse"
base="https://ftp.ncbi.nlm.nih.gov/geo/series/${gse:0:${#gse}-3}nnn/$gse/$kind"

check() {  # integrity by type; non-zero exit rejects the download
  case "$2" in
    *.tar.gz|*.tgz) tar -tzf "$1" >/dev/null ;;
    *.tar)          tar -tf  "$1" >/dev/null ;;
    *.gz)           gzip -t "$1" ;;
    *.h5)           [[ "$(head -c 8 "$1" | od -An -tx1 | tr -d ' \n')" == 894844460d0a1a0a ]] ;;
    *)              [[ -s "$1" ]] ;;
  esac
}

mkdir -p "$raw"
touch "$raw/SHA256SUMS" "$raw/ACCESS_LOG.txt"
for f in "$@"; do
  [[ "$f" == */* ]] && { echo "file name must not contain /: $f" >&2; exit 2; }
  if [[ -f "$raw/$f" ]]; then
    grep -q "  $f\$" "$raw/SHA256SUMS" || { echo "staged but no checksum recorded: $f" >&2; exit 1; }
    continue
  fi
  tmp="$(mktemp "$raw/.partial.XXXXXX")"
  trap 'rm -f "$tmp"' EXIT
  curl -fsSL --retry 3 --retry-delay 10 --max-time 3600 -o "$tmp" "$base/$f"
  check "$tmp" "$f" || { echo "integrity check failed: $f" >&2; exit 1; }
  mv "$tmp" "$raw/$f"; trap - EXIT
  chmod 0444 "$raw/$f"
  chmod u+w "$raw/SHA256SUMS"
  (cd "$raw" && sha256sum "$f" >> SHA256SUMS)
  chmod a-w "$raw/SHA256SUMS"
  printf '%s\t%s\t%s\n' "$(date -Iseconds)" "$base/$f" "$f" >> "$raw/ACCESS_LOG.txt"
  echo "fetched $f"
done
(cd "$raw" && sha256sum -c --quiet SHA256SUMS) && echo "$gse: all $(wc -l < "$raw/SHA256SUMS") staged files verify"
