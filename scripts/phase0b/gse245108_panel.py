#!/usr/bin/env python3
"""Extract the GSE245108 CITE-seq antibody panel into the adt_panel TSV format that
adt_gene_map.py reads (one `adt_feature` per row).

Usage:
    python3 -I gse245108_panel.py <GSE245108_titrated_mix_human.csv.gz> <out_tsv>

Keeps feature_type == "Antibody Capture" only (hashtags/HTOs are not antigens). The
`name` column is the antibody target as Zhang et al. label it (e.g. "CD230", "Hu.C5L2").
"""
import sys

import pandas as pd


def main() -> None:
    src, out = sys.argv[1], sys.argv[2]
    p = pd.read_csv(src)
    types = p["feature_type"].value_counts().to_dict()
    ab = p[p["feature_type"] == "Antibody Capture"]
    pd.DataFrame({"adt_feature": ab["name"].str.strip(), "panel_id": ab["id"]}).to_csv(
        out, sep="\t", index=False)
    print(f"{len(p)} features {types}; wrote {len(ab)} antibodies to {out}")


if __name__ == "__main__":
    main()
