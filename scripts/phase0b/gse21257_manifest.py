#!/usr/bin/env python3
"""GSE21257 sample manifest from the series matrix header (no expression values read).

Usage:
    python3 -I gse21257_manifest.py <GSE21257_series_matrix.txt.gz> <out_tsv>

One row per GSM with every `!Sample_characteristics_ch1` field split into `key: value`
columns, plus platform. Fails if the GSM count is not 53 (the count verified on GEO).
"""
import csv
import gzip
import sys

import pandas as pd

EXPECTED = 53


def main() -> None:
    src, out = sys.argv[1], sys.argv[2]
    rows: dict[str, list] = {}
    with gzip.open(src, "rt") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith("!Sample_"):
                key, *vals = next(csv.reader([line.rstrip("\n")], delimiter="\t"))
                rows.setdefault(key, []).append(vals)
    gsm = rows["!Sample_geo_accession"][0]
    t = pd.DataFrame({"gsm": gsm, "title": rows["!Sample_title"][0],
                      "platform": rows["!Sample_platform_id"][0]})
    for vals in rows.get("!Sample_characteristics_ch1", []):
        keys = {v.split(":", 1)[0].strip() for v in vals if ":" in v}
        if len(keys) != 1:
            raise SystemExit(f"mixed characteristic keys in one row: {sorted(keys)[:5]}")
        k = keys.pop()
        t[k] = [v.split(":", 1)[1].strip() if ":" in v else "" for v in vals]
    if len(t) != EXPECTED:
        raise SystemExit(f"expected {EXPECTED} GSMs, found {len(t)}")
    t.to_csv(out, sep="\t", index=False)
    print(f"{len(t)} GSMs, platform(s) {sorted(t['platform'].unique())}")
    for c in t.columns[3:]:
        vc = t[c].value_counts()
        print(f"- {c}: {len(vc)} distinct" + (f" {vc.to_dict()}" if len(vc) <= 8 else ""))


if __name__ == "__main__":
    main()
