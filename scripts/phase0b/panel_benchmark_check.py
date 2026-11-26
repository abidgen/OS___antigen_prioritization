#!/usr/bin/env python3
"""Which benchmark / control / GD2-proxy genes can each ADT panel measure as protein?

Usage:
    python3 -I panel_benchmark_check.py <benchmarks.yaml> <out_tsv> NAME=<adt_gene_map.tsv> [...]

PANEL MEMBERSHIP ONLY. No expression is read, so this is safe to run before benchmarks.yaml is
frozen: it reveals what an assay can measure, never what it measured.

Per gene and panel: `exact` if an exact-mapping antibody exists, `ambiguous:<status>` if the gene
appears only in a multi_gene / isoform_specific / glycan_epitope / complex mapping, else `absent`.
"""
import sys

import pandas as pd
import yaml


def genes_from(cfg: dict) -> list[tuple[str, str]]:
    out = [(b["gene"], "benchmark") for b in cfg.get("benchmarks", [])]
    for group, body in (cfg.get("controls") or {}).items():
        for g in (body or {}).get("genes", []):
            out.append((g["gene"], f"control:{group}"))
    for g in (cfg.get("gd2_proxy") or {}).get("genes", []):
        out.append((g, "gd2_proxy"))
    return out


def main() -> None:
    bench, out, *panels = sys.argv[1:]
    cfg = yaml.safe_load(open(bench))
    rows = genes_from(cfg)
    if not rows:
        raise SystemExit("no genes found in benchmarks.yaml")
    res = pd.DataFrame(rows, columns=["gene", "role"])
    for spec in panels:
        name, path = spec.split("=", 1)
        m = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        m = m.assign(g=m["hgnc_symbols"].str.split("|")).explode("g")
        exact = set(m.loc[m["mapping_status"] == "exact", "g"])
        amb = m[m["mapping_status"].isin(["multi_gene", "isoform_specific", "glycan_epitope",
                                          "complex"])].groupby("g")["mapping_status"].first()

        def call(g):
            if g in exact:
                return "exact"
            return f"ambiguous:{amb[g]}" if g in amb.index else "absent"
        res[name] = res["gene"].map(call)
    res.to_csv(out, sep="\t", index=False)
    print(res.to_string(index=False))


if __name__ == "__main__":
    main()
