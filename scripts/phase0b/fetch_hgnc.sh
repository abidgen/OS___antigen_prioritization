#!/usr/bin/env bash
# Stage the HGNC complete set into data/raw/hgnc/<YYYY-MM-DD>/ (immutable, dated: HGNC
# renames symbols between releases). Reruns on the same day re-verify, never overwrite.
# Usage: scripts/phase0b/fetch_hgnc.sh [YYYY-MM-DD]   (default: today; pass an existing
#        date to re-verify a previous snapshot without network)
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
day="${1:-$(date +%F)}"
dir="$repo/data/raw/hgnc/$day"
url="https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
f=hgnc_complete_set.txt
mkdir -p "$dir"
if [[ ! -f "$dir/$f" ]]; then
  tmp="$(mktemp "$dir/.partial.XXXXXX")"
  curl -fsSL -o "$tmp" "$url"
  head -1 "$tmp" | grep -q $'^hgnc_id\tsymbol\t' || { echo "unexpected header" >&2; rm -f "$tmp"; exit 1; }
  mv "$tmp" "$dir/$f"; chmod 0444 "$dir/$f"
  printf '%s\t%s\t%s\n' "$(date -Iseconds)" "$url" "$f" >> "$dir/ACCESS_LOG.txt"
  (cd "$dir" && sha256sum "$f" > SHA256SUMS && chmod 0444 SHA256SUMS)
fi
(cd "$dir" && sha256sum -c SHA256SUMS)
echo "$dir/$f"
