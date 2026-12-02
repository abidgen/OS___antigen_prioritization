#!/usr/bin/env python3
"""Derive inferCNV's gene-order file from the staged GENCODE v32 GTF.

    python3 -I make_gene_order.py <repo> <out_tsv>

inferCNV needs (gene, chr, start, end) in genomic order. The identifiers must match the
expression matrix's row names, which for GSE152048 are gene SYMBOLS (features.tsv column 2),
with unversioned Ensembl IDs in column 1. Both are emitted so either can be used, and the
Ensembl join is the primary key because symbols are not stable.

Only the primary assembly's canonical chromosomes are kept (chr1..22, X, Y): scaffolds and the
mitochondrial contig have no meaningful chromosomal neighbourhood, and MT genes would otherwise
form a spurious one-gene "chromosome" in the CNV profile.
"""
import gzip, re, sys
from pathlib import Path
import pandas as pd

KEEP = [f"chr{c}" for c in list(range(1, 23)) + ["X", "Y"]]
ATTR = re.compile(r'(\S+) "([^"]*)"')

def main():
    repo, out = Path(sys.argv[1]), Path(sys.argv[2])
    gtf = repo / "data/raw/gencode_v32/gencode.v32.primary_assembly.annotation.gtf.gz"
    rows = []
    with gzip.open(gtf, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if p[2] != "gene" or p[0] not in KEEP:
                continue
            a = dict(ATTR.findall(p[8]))
            rows.append((a.get("gene_name"), a.get("gene_id", "").split(".")[0],
                         p[0], int(p[3]), int(p[4]), a.get("gene_type")))
    g = pd.DataFrame(rows, columns=["symbol", "ensembl_gene_id", "chr", "start", "end",
                                    "gene_type"])
    g["chr_num"] = g["chr"].str.replace("chr", "", regex=False).replace({"X": "23", "Y": "24"})
    g = (g.astype({"chr_num": int}).sort_values(["chr_num", "start", "end"])
          .drop(columns="chr_num"))
    out.parent.mkdir(parents=True, exist_ok=True)
    g.to_csv(out, sep="\t", index=False)
    print(f"genes on canonical chromosomes: {len(g):,}")
    print(f"unique symbols {g.symbol.nunique():,} | unique ensembl {g.ensembl_gene_id.nunique():,}")
    print(f"duplicate symbols (same name, >1 locus): {int(g.symbol.duplicated().sum()):,}")
    print(g.groupby('chr', sort=False).size().head(5).to_string())
    print(f"wrote {out}")

if __name__ == "__main__":
    main()
