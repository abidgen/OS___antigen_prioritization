#!/usr/bin/env bash
# Stage the Bausch-Fluck 2018 in silico surfaceome (PNAS, PMC6243280, Dataset S1) into
# data/raw/surfaceome/<YYYY-MM-DD>/ (immutable, dated). Reruns re-verify, never overwrite.
#
# Why the zip bundle: wlab.ethz.ch is dead, PNAS and Europe PMC per-file links return 403, and
# NCBI PMC serves a bot challenge. The Europe PMC REST supplementaryFiles bundle is the only
# scriptable path. It does NOT support byte ranges, and a stalled transfer has been observed to
# return HTTP 200 with a truncated body (564 K of ~46 MB), so the archive is integrity-tested and
# must contain the expected member before anything is kept.
#
# Usage: scripts/phase0b/fetch_surfaceome.sh [--from-zip PATH] [YYYY-MM-DD]
#   --from-zip  stage a bundle already downloaded from $url (the endpoint intermittently
#               returns 500); it gets the same integrity checks, and ACCESS_LOG records the
#               local source path so the provenance is not misstated as a live fetch.
set -euo pipefail
from_zip=""
if [[ "${1:-}" == "--from-zip" ]]; then from_zip="$(realpath "$2")"; shift 2; fi
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
day="${1:-$(date +%F)}"
dir="$repo/data/raw/surfaceome/$day"
url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6243280/supplementaryFiles"
zipf=PMC6243280_supp.zip
member=pnas.1808790115.sd01.xls
py="${OSARC_PY:-python3}"
mkdir -p "$dir"
if [[ ! -f "$dir/$member" ]]; then
  tmp="$(mktemp "$dir/.partial.XXXXXX")"
  trap 'rm -f "$tmp" "$dir/.x.$member"' EXIT
  if [[ -n "$from_zip" ]]; then cp "$from_zip" "$tmp"; src="$url (local copy: $from_zip)"
  else curl -fsSL --max-time 900 -o "$tmp" "$url"; src="$url"; fi
  "$py" -I - "$tmp" "$member" <<'PY'
import sys, zipfile
z = zipfile.ZipFile(sys.argv[1])
bad = z.testzip()
if bad: sys.exit(f"corrupt member in bundle: {bad}")
if sys.argv[2] not in z.namelist(): sys.exit(f"{sys.argv[2]} missing from bundle")
PY
  "$py" -I -c "import sys,zipfile,shutil; z=zipfile.ZipFile(sys.argv[1]); shutil.copyfileobj(z.open(sys.argv[2]), open(sys.argv[3],'wb'))" \
    "$tmp" "$member" "$dir/.x.$member"
  mv "$tmp" "$dir/$zipf"; mv "$dir/.x.$member" "$dir/$member"
  chmod 0444 "$dir/$zipf" "$dir/$member"
  printf '%s\t%s\t%s\n' "$(date -Iseconds)" "$src" "$zipf -> $member" >> "$dir/ACCESS_LOG.txt"
  (cd "$dir" && sha256sum "$zipf" "$member" > SHA256SUMS && chmod 0444 SHA256SUMS)
  trap - EXIT
fi
(cd "$dir" && sha256sum -c SHA256SUMS)
echo "$dir/$member"
