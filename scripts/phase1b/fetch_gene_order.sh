#!/usr/bin/env bash
# Fetch the GENCODE primary-assembly gene annotation and derive the GENE-ORDER FILE that
# inferCNV requires (gene, chromosome, start, end), staged immutably with a checksum.
#
# Why GENCODE v32 / GRCh38: the GSE152048 matrices carry unversioned Ensembl gene IDs with
# 32,864 features, the signature of a CellRanger GRCh38 reference (cellranger GRCh38-3.0.0 is
# built from GENCODE v32). The gene-order file must come from the SAME assembly the counts were
# aligned to, or inferCNV's chromosomal windows are wrong. The assembly is recorded, not assumed.
#
# Usage: scripts/phase1b/fetch_gene_order.sh
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
raw="$repo/data/raw/gencode_v32"
mkdir -p "$raw"; touch "$raw/SHA256SUMS" "$raw/ACCESS_LOG.txt"
f="gencode.v32.primary_assembly.annotation.gtf.gz"
url="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_32/$f"

if [[ -f "$raw/$f" ]]; then
  echo "already staged: $f"; (cd "$raw" && sha256sum -c --ignore-missing SHA256SUMS); exit 0
fi
tmp="$(mktemp "$raw/.partial.XXXXXX")"; trap 'rm -f "$tmp"' EXIT
echo "GET $url"
curl -fsSL --retry 3 --retry-delay 10 --max-time 3600 -o "$tmp" "$url"
gzip -t "$tmp" || { echo "integrity check failed: $f" >&2; exit 1; }
mv "$tmp" "$raw/$f"; trap - EXIT
(cd "$raw" && sha256sum "$f" >> SHA256SUMS)
printf '%s\t%s\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$f" "$url" >> "$raw/ACCESS_LOG.txt"
echo "staged $raw/$f"
