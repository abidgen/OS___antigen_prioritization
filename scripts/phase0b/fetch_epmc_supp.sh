#!/usr/bin/env bash
# Stage a paper's supplementary bundle from the Europe PMC REST API into immutable
# data/raw/<dest>/<YYYY-MM-DD>/, extract the named members, and record sha256 + access lines.
# Safe to rerun: re-verifies, never overwrites.
#
# The endpoint is unreliable (an HTTP 200 with a truncated body and HTTP 500 have both been
# seen), so the bundle is integrity-tested and must contain every named member before anything
# is kept. --from-zip stages a bundle already downloaded from the same URL; ACCESS_LOG records
# that it was a local copy.
#
# Usage: scripts/phase0b/fetch_epmc_supp.sh [--from-zip PATH] PMCID DEST MEMBER [MEMBER ...] [-- DAY]
#   e.g. fetch_epmc_supp.sh PMC7730477 GSE152048_paper 41467_2020_20059_MOESM1_ESM.pdf
set -euo pipefail
from_zip=""
if [[ "${1:-}" == "--from-zip" ]]; then from_zip="$(realpath "$2")"; shift 2; fi
[[ $# -ge 3 ]] || { sed -n '2,13p' "$0" >&2; exit 2; }
pmc="$1"; dest="$2"; shift 2
[[ "$pmc" =~ ^PMC[0-9]+$ ]] || { echo "bad PMCID: $pmc" >&2; exit 2; }
[[ "$dest" =~ ^[A-Za-z0-9_.-]+$ ]] || { echo "bad DEST: $dest" >&2; exit 2; }
members=(); day="$(date +%F)"
while [[ $# -gt 0 ]]; do
  if [[ "$1" == "--" ]]; then day="$2"; break; fi
  members+=("$1"); shift
done
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
dir="$repo/data/raw/$dest/$day"
url="https://www.ebi.ac.uk/europepmc/webservices/rest/$pmc/supplementaryFiles"
zipf="${pmc}_supp.zip"
py="${OSARC_PY:-$HOME/miniforge3/envs/osarc-cart/bin/python}"
mkdir -p "$dir"
if [[ ! -f "$dir/$zipf" ]]; then
  tmp="$(mktemp "$dir/.partial.XXXXXX")"; trap 'rm -f "$tmp" "$dir"/.x.*' EXIT
  if [[ -n "$from_zip" ]]; then cp "$from_zip" "$tmp"; src="$url (local copy: $from_zip)"
  else curl -fsSL --max-time 900 -o "$tmp" "$url"; src="$url"; fi
  "$py" -I - "$tmp" "${members[@]}" <<'PY'
import sys, zipfile
z = zipfile.ZipFile(sys.argv[1])
bad = z.testzip()
if bad: sys.exit(f"corrupt member in bundle: {bad}")
missing = [m for m in sys.argv[2:] if m not in z.namelist()]
if missing: sys.exit(f"missing from bundle: {missing}")
PY
  for m in "${members[@]}"; do
    "$py" -I -c "import sys,zipfile,shutil; shutil.copyfileobj(zipfile.ZipFile(sys.argv[1]).open(sys.argv[2]), open(sys.argv[3],'wb'))" "$tmp" "$m" "$dir/.x.$m"
  done
  mv "$tmp" "$dir/$zipf"
  for m in "${members[@]}"; do mv "$dir/.x.$m" "$dir/$m"; done
  chmod 0444 "$dir/$zipf" "${members[@]/#/$dir/}"
  printf '%s\t%s\t%s\n' "$(date -Iseconds)" "$src" "$zipf -> ${members[*]}" >> "$dir/ACCESS_LOG.txt"
  (cd "$dir" && sha256sum "$zipf" "${members[@]}" > SHA256SUMS && chmod 0444 SHA256SUMS)
  trap - EXIT
fi
(cd "$dir" && sha256sum -c SHA256SUMS)
