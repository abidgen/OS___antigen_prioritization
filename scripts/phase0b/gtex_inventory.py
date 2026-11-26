#!/usr/bin/env python3
"""GTEx v10 sample/donor inventory per tissue, from annotations + the TPM matrix HEADER only.

Usage:
    python3 -I gtex_inventory.py <data/raw/gtex_v10> <out_tsv>

No expression values are read: the gene_tpm GCT is opened only for its sample-ID header line,
so the inventory reflects exactly the samples that carry expression. Reports, per tissue
(SMTSD), the number of RNA-seq samples, distinct donors, and donor age-bracket counts.
GTEx v10 public subject ages are 10-year brackets (20-29 ... 70-79); GTEx has no donors under
20, which is itself a limit for a pediatric/AYA indication.
"""
import gzip
import sys

import pandas as pd


def main() -> None:
    raw, out = sys.argv[1], sys.argv[2]
    with gzip.open(f"{raw}/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_tpm.gct.gz", "rt") as f:
        version = f.readline().strip()
        dims = f.readline().split()
        header = f.readline().rstrip("\n").split("\t")
    samples = header[2:]
    print(f"gene_tpm: {version}; {dims[0]} genes x {dims[1]} samples (header: {len(samples)})")
    sa = pd.read_csv(f"{raw}/GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt", sep="\t",
                     usecols=["SAMPID", "SMTS", "SMTSD"], dtype=str)
    sp = pd.read_csv(f"{raw}/GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt", sep="\t",
                     dtype=str)
    s = sa[sa["SAMPID"].isin(samples)].copy()
    missing = set(samples) - set(s["SAMPID"])
    if missing:
        raise SystemExit(f"{len(missing)} expression samples lack annotation, e.g. {sorted(missing)[:3]}")
    s["SUBJID"] = s["SAMPID"].str.split("-").str[:2].str.join("-")
    s = s.merge(sp[["SUBJID", "AGE"]], on="SUBJID", how="left")
    inv = (s.groupby(["SMTS", "SMTSD"])
             .agg(samples=("SAMPID", "size"), donors=("SUBJID", "nunique"))
             .reset_index())
    ages = s.drop_duplicates(["SMTSD", "SUBJID"]).pivot_table(
        index="SMTSD", columns="AGE", values="SUBJID", aggfunc="count", fill_value=0)
    inv = inv.merge(ages.add_prefix("donors_age_").reset_index(), on="SMTSD", how="left")
    inv = inv.sort_values(["SMTS", "SMTSD"])
    inv.to_csv(out, sep="\t", index=False)
    print(inv[["SMTS", "SMTSD", "samples", "donors"]].to_string(index=False))
    print(f"\ntissues: {inv['SMTSD'].nunique()}; samples: {len(s):,}; donors: {s['SUBJID'].nunique():,}")


if __name__ == "__main__":
    main()
