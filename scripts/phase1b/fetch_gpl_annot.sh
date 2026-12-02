#!/usr/bin/env bash
# Fetch a GEO PLATFORM annotation into immutable data/raw/<GPL>/ with a sha256 and access line.
# Same conventions as scripts/phase0b/fetch_geo.sh: rerun-safe, never overwrites, integrity
# checked before the file is kept. GEO publishes no checksums, so gzip -t is the check.
#
# Usage: scripts/phase1b/fetch_gpl_annot.sh GPLnnnnn
set -euo pipefail
[[ $# -eq 1 ]] || { sed -n '2,7p' "$0" >&2; exit 2; }
gpl="$1"
[[ "$gpl" =~ ^GPL[0-9]{3,}$ ]] || { echo "bad platform accession: $gpl" >&2; exit 2; }
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
raw="$repo/data/raw/$gpl"
mkdir -p "$raw"; touch "$raw/SHA256SUMS" "$raw/ACCESS_LOG.txt"

stem="${gpl:0:${#gpl}-3}nnn"
# GEO only generates the curated .annot.gz for some platforms (GPL10295 has none: FTP 404).
# Fallback is the platform's own SOFT table from the accession CGI, which is the authoritative
# submitter-provided annotation. Whichever succeeds is staged, and which one was used is
# recorded in ACCESS_LOG.txt so the provenance is unambiguous.
f="$gpl.annot.gz"
url="https://ftp.ncbi.nlm.nih.gov/geo/platforms/$stem/$gpl/annot/$f"
alt_f="$gpl.soft.gz"
alt_url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=$gpl&targ=self&form=text&view=full"

for staged in "$f" "$alt_f"; do
  if [[ -f "$raw/$staged" ]]; then
    echo "already staged: $staged"
    (cd "$raw" && sha256sum -c --ignore-missing SHA256SUMS); exit 0
  fi
done

tmp="$(mktemp "$raw/.partial.XXXXXX")"; trap 'rm -f "$tmp"' EXIT
echo "GET $url"
if curl -fsSL --retry 3 --retry-delay 10 --max-time 1800 -o "$tmp" "$url" && gzip -t "$tmp"; then
  src="$url"
else
  echo "  curated annot unavailable; falling back to the platform SOFT table"
  echo "GET $alt_url"
  curl -fsSL --retry 3 --retry-delay 10 --max-time 1800 -o "$tmp.soft" "$alt_url"
  [[ -s "$tmp.soft" ]] || { echo "empty SOFT response" >&2; exit 1; }
  grep -q '^!platform_table_begin' "$tmp.soft" || {
    echo "response has no platform table; refusing to stage" >&2; exit 1; }
  gzip -c "$tmp.soft" > "$tmp"; rm -f "$tmp.soft"
  gzip -t "$tmp" || { echo "gzip failed" >&2; exit 1; }
  f="$alt_f"; src="$alt_url"
fi
mv "$tmp" "$raw/$f"; trap - EXIT
(cd "$raw" && sha256sum "$f" >> SHA256SUMS)
printf '%s\t%s\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$f" "$src" >> "$raw/ACCESS_LOG.txt"
echo "staged $raw/$f"; grep "  $f\$" "$raw/SHA256SUMS"
