#!/usr/bin/env bash
# Stage GTEx v10 bulk expression + annotations into immutable data/raw/gtex_v10/, verified
# against the md5 that the public GCS bucket (gs://adult-gtex) publishes for each object.
# Safe to rerun: staged files are re-verified (sha256), never overwritten.
#
# Usage: scripts/phase0b/fetch_gtex.sh          (env override: OSARC_PY)
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
raw="$repo/data/raw/gtex_v10"
py="${OSARC_PY:-$HOME/miniforge3/envs/osarc-cart/bin/python}"
bucket="adult-gtex"
objects=(
  bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_tpm.gct.gz
  bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz
  bulk-gex/v10/rna-seq/description.tsv
  annotations/v10/metadata-files/GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt
  annotations/v10/metadata-files/GTEx_Analysis_v10_Annotations_SampleAttributesDD.xlsx
  annotations/v10/metadata-files/GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt
  annotations/v10/metadata-files/GTEx_Analysis_v10_Annotations_SubjectPhenotypesDD.xlsx
  annotations/v10/metadata-files/GTEx_Analysis_v10_Sample_Tissue_Changes_From_v8.txt
)
mkdir -p "$raw"; touch "$raw/SHA256SUMS" "$raw/ACCESS_LOG.txt"
for o in "${objects[@]}"; do
  f="$(basename "$o")"
  if [[ -f "$raw/$f" ]]; then
    grep -q "  $f\$" "$raw/SHA256SUMS" || { echo "staged but no checksum: $f" >&2; exit 1; }
    continue
  fi
  enc="${o//\//%2F}"
  meta="$(curl -fsS --max-time 60 "https://storage.googleapis.com/storage/v1/b/$bucket/o/$enc?fields=md5Hash,size,generation,updated")"
  want="$("$py" -I -c 'import sys,json,base64;print(base64.b64decode(json.loads(sys.argv[1])["md5Hash"]).hex())' "$meta")"
  gen="$("$py" -I -c 'import sys,json;m=json.loads(sys.argv[1]);print(m["generation"], m["updated"])' "$meta")"
  tmp="$(mktemp "$raw/.partial.XXXXXX")"; trap 'rm -f "$tmp"' EXIT
  curl -fsSL --retry 3 --retry-delay 10 --max-time 7200 -o "$tmp" "https://storage.googleapis.com/$bucket/$o"
  got="$(md5sum "$tmp" | cut -d' ' -f1)"
  [[ "$got" == "$want" ]] || { echo "md5 mismatch for $f: got $got want $want" >&2; exit 1; }
  mv "$tmp" "$raw/$f"; trap - EXIT; chmod 0444 "$raw/$f"
  chmod u+w "$raw/SHA256SUMS"; (cd "$raw" && sha256sum "$f" >> SHA256SUMS); chmod a-w "$raw/SHA256SUMS"
  printf '%s\tgs://%s/%s\tgeneration=%s\tmd5=%s(verified)\n' "$(date -Iseconds)" "$bucket" "$o" "$gen" "$want" >> "$raw/ACCESS_LOG.txt"
  echo "fetched $f (md5 ok)"
done
(cd "$raw" && sha256sum -c --quiet SHA256SUMS) && echo "gtex_v10: all $(wc -l < "$raw/SHA256SUMS") staged files verify"
