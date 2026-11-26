#!/usr/bin/env bash
# Stage files that could only be downloaded by hand (no scriptable source) into immutable
# data/raw/<dest>/<YYYY-MM-DD>/, with sha256 and an ACCESS_LOG line that says so explicitly.
# Use ONLY when no fetch_*.sh can reach the source; record why in --why.
# Safe to rerun: re-verifies, never overwrites.
#
# Usage: scripts/phase0b/stage_local_copy.sh DEST "WHY" "ORIGIN" FILE [FILE ...] [-- DAY]
#   DEST    data/raw subdirectory name, e.g. GSE253355_paper
#   WHY     why it could not be scripted, e.g. "Europe PMC: not open access"
#   ORIGIN  where the owner downloaded it from (publisher page / DOI), and when
set -euo pipefail
[[ $# -ge 4 ]] || { sed -n '2,11p' "$0" >&2; exit 2; }
dest="$1"; why="$2"; origin="$3"; shift 3
[[ "$dest" =~ ^[A-Za-z0-9_.-]+$ ]] || { echo "bad DEST: $dest" >&2; exit 2; }
files=(); day="$(date +%F)"
while [[ $# -gt 0 ]]; do
  if [[ "$1" == "--" ]]; then day="$2"; break; fi
  files+=("$(realpath "$1")"); shift
done
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
dir="$repo/data/raw/$dest/$day"
mkdir -p "$dir"; touch "$dir/SHA256SUMS" "$dir/ACCESS_LOG.txt"
for src in "${files[@]}"; do
  f="$(basename "$src")"
  if [[ -f "$dir/$f" ]]; then
    cmp -s "$src" "$dir/$f" || { echo "staged $f differs from $src — not overwriting" >&2; exit 1; }
    continue
  fi
  cp "$src" "$dir/.x.$f" && mv "$dir/.x.$f" "$dir/$f" && chmod 0444 "$dir/$f"
  chmod u+w "$dir/SHA256SUMS"; (cd "$dir" && sha256sum "$f" >> SHA256SUMS); chmod a-w "$dir/SHA256SUMS"
  printf '%s\tMANUAL DOWNLOAD (not scriptable: %s)\torigin: %s\tlocal mtime %s\t%s\n' \
    "$(date -Iseconds)" "$why" "$origin" "$(date -r "$src" -Iseconds)" "$f" >> "$dir/ACCESS_LOG.txt"
  echo "staged $f"
done
(cd "$dir" && sha256sum -c --quiet SHA256SUMS) && echo "$dest/$day: all files verify"
