#!/usr/bin/env bash
# Stage a Zenodo record into an immutable raw directory, verifying integrity before
# publishing a manifest.
#
# Usage:
#   fetch_zenodo.sh --record <id> --dest <dir> [--work <dir>] [--expect-files <n>]
#
# Example (the pediatric bone marrow atlas used by this project):
#   fetch_zenodo.sh --record 18632238 --dest data/raw/zenodo_18632238 --expect-files 5
#
# Design rules, each one fixing a defect found in the first version of this script
# (plan review, 2026-11-23):
#   1. No hardcoded workstation paths and no session scratchpad. All paths are arguments;
#      working files default to a directory beside the destination, not /tmp.
#   2. Fetches the VERSIONED record id, not the concept DOI. The concept DOI resolves to
#      "latest", so labelling a concept-DOI download with a version number is a false
#      provenance claim. The concept DOI is recorded as context only.
#   3. An empty or unparseable file list is a FATAL error, never success.
#   4. Downloads are staged to a work directory and verified there. The destination is
#      only written after every file passes md5, then made read-only. A rerun against an
#      already-published read-only destination does not try to write into it.
#   5. The manifest is published only after successful staging and verification.
set -euo pipefail

RECORD=""
DEST=""
WORK=""
EXPECT_FILES=""
CONCEPT_DOI="${CONCEPT_DOI:-}"

die() { printf 'FATAL: %s\n' "$1" >&2; exit 1; }
log() { printf '[%s] %s\n' "$(date -Is)" "$1"; }

while [ $# -gt 0 ]; do
  case "$1" in
    --record)       RECORD="${2:-}"; shift 2 ;;
    --dest)         DEST="${2:-}"; shift 2 ;;
    --work)         WORK="${2:-}"; shift 2 ;;
    --expect-files) EXPECT_FILES="${2:-}"; shift 2 ;;
    --concept-doi)  CONCEPT_DOI="${2:-}"; shift 2 ;;
    -h|--help)      sed -n '2,30p' "$0"; exit 0 ;;
    *)              die "unknown argument: $1" ;;
  esac
done

[ -n "$RECORD" ] || die "--record is required (a VERSIONED Zenodo record id, not a concept DOI)"
[ -n "$DEST" ]   || die "--dest is required"
command -v curl    >/dev/null || die "curl not found"
command -v md5sum  >/dev/null || die "md5sum not found"
command -v python3 >/dev/null || die "python3 not found"

# Work directory sits beside the destination so staging never depends on /tmp surviving.
[ -n "$WORK" ] || WORK="${DEST%/}.staging"

if [ -e "$DEST" ] && [ ! -w "$DEST" ]; then
  die "destination '$DEST' exists and is not writable - it looks already published.
       Refusing to modify an immutable raw directory (data/raw/ is write-once).
       Remove it deliberately, or pass a different --dest, to re-stage."
fi

mkdir -p "$WORK"
REC="$WORK/zenodo_record.json"
TSV="$WORK/zenodo_files.tsv"
MAN="$WORK/MANIFEST.txt"

log "fetching metadata for VERSIONED record $RECORD"
curl -fsSL -m 120 "https://zenodo.org/api/records/${RECORD}" -o "$REC" \
  || die "could not fetch record metadata for $RECORD"

python3 -I -c '
import json, sys
path, record = sys.argv[1], sys.argv[2]
with open(path) as fh:
    d = json.load(fh)
got = str(d.get("id", ""))
if got != record:
    sys.exit(f"record id mismatch: asked for {record}, API returned {got}. "
             "A concept DOI redirects to the latest version; pass the versioned id.")
files = d.get("files") or []
if not files:
    sys.exit("record contains no files - refusing to treat an empty list as success")
rows = []
for f in files:
    ck = (f.get("checksum") or "").split(":", 1)
    md5 = ck[1] if len(ck) == 2 else ""
    if not md5:
        sys.exit(f"file {f.get(\"key\")!r} has no md5 checksum; cannot verify integrity")
    rows.append("\t".join([f["key"], md5, str(f.get("size", 0)), f["links"]["self"]]))
print("\n".join(rows))
' "$REC" "$RECORD" > "$TSV" || die "could not parse record $RECORD"

N_FILES=$(grep -c . "$TSV" || true)
[ "${N_FILES:-0}" -gt 0 ] || die "parsed file list is empty"
if [ -n "$EXPECT_FILES" ] && [ "$N_FILES" -ne "$EXPECT_FILES" ]; then
  die "expected $EXPECT_FILES files, record lists $N_FILES - refusing to proceed.
       Re-run with --expect-files $N_FILES if the record legitimately changed."
fi
log "record lists $N_FILES file(s)"
cut -f1,3 "$TSV"

# --- stage and verify -------------------------------------------------------------
FAIL=0
while IFS=$'\t' read -r key md5 size url; do
  [ -n "$key" ] || continue
  out="$WORK/$key"
  mkdir -p "$(dirname "$out")"
  if [ -f "$out" ] && [ "$(md5sum "$out" | awk '{print $1}')" = "$md5" ]; then
    log "already staged and verified: $key"
    continue
  fi
  log "--> $key ($size bytes)"
  if ! curl -fsSL --retry 5 --retry-delay 10 --retry-all-errors -C - -o "$out" "$url"; then
    log "DOWNLOAD FAILED: $key"; FAIL=1; continue
  fi
  got=$(md5sum "$out" | awk '{print $1}')
  if [ "$got" != "$md5" ]; then
    log "CHECKSUM MISMATCH: $key expected=$md5 got=$got"; FAIL=1
  else
    log "ok $key md5=$got"
  fi
done < "$TSV"

[ "$FAIL" -eq 0 ] || die "one or more files failed to download or verify. Destination
       '$DEST' was NOT written and no manifest was published. Re-run to resume."

# --- all files verified: write the manifest, then publish ------------------------
{
  echo "# Zenodo versioned record $RECORD"
  [ -n "$CONCEPT_DOI" ] && echo "# concept DOI (context only, resolves to latest): $CONCEPT_DOI"
  echo "# Staged and md5-verified: $(date -Is)"
  echo "# All $N_FILES file(s) verified against Zenodo checksums before publication."
  printf '# key\texpected_md5\tsize_bytes\tmd5_verified\n'
  while IFS=$'\t' read -r key md5 size _; do
    [ -n "$key" ] || continue
    printf '%s\t%s\t%s\tOK\n' "$key" "$md5" "$size"
  done < "$TSV"
} > "$MAN"

log "publishing to $DEST"
mkdir -p "$(dirname "$DEST")"
mkdir -p "$DEST"
while IFS=$'\t' read -r key _ _ _; do
  [ -n "$key" ] || continue
  mkdir -p "$(dirname "$DEST/$key")"
  mv -f "$WORK/$key" "$DEST/$key"
done < "$TSV"
mv -f "$MAN" "$DEST/MANIFEST.txt"

# Immutable raw tree: data/raw/ is write-once; derived outputs go elsewhere.
chmod -R a-w "$DEST"
log "DONE - $N_FILES file(s) verified and published read-only"
du -sh "$DEST"
rmdir "$WORK" 2>/dev/null || log "note: work dir '$WORK' not empty, left in place"
