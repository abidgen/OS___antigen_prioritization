#!/usr/bin/env python3
"""Pediatric atlas (Zenodo 18632238) HSC donors, and the evidence behind its independence note.

Usage:
    python3 -I atlas_hsc_donors.py <cite_annotated_metadata.tsv> <Figure_scripts.zip> <out_prefix>
        [--min-cells 20]

Cell METADATA only — no expression is read. Two outputs:

1. <out_prefix>_hsc_by_donor.tsv: HSC cells (ann_l3 == "HSC") per donor, with age and whether
   the donor qualifies at --min-cells. This backs the "9 donors, 4,826 HSCs, min 124" figures.

2. <out_prefix>_independence.tsv: what the atlas object contains, to support the statement
   that its dependence on GSE253355 / DISCO / Stuart is label transfer, not shared cells:
     - the set of donors and libraries the 90,710 cells come from
     - the fraction of cells carrying each predicted.* label-transfer column
     - which external accessions are named in Figure_scripts, and with which operations
       (label transfer vs merge), line by line
"""
import argparse
import re
import zipfile

import pandas as pd

EXTERNAL = r"GSE253355|GSE128639|GSE189161|GSE245108|disco|bandy|stuart"
OPS = r"TransferData|FindTransferAnchors|MapQuery|merge\(|IntegrateData|FindIntegrationAnchors"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("meta")
    ap.add_argument("figure_scripts_zip")
    ap.add_argument("out_prefix")
    ap.add_argument("--min-cells", type=int, default=20)
    a = ap.parse_args()

    cols = ["donor", "age", "orig.ident", "ann_l3", "predicted.disco", "predicted.bandy",
            "predicted.Stuart"]
    d = pd.read_csv(a.meta, sep="\t", usecols=cols, dtype={"donor": str, "orig.ident": str})

    h = (d[d["ann_l3"] == "HSC"].groupby(["donor", "age"]).size().rename("hsc_cells")
         .reset_index().sort_values("age"))
    h["qualified"] = h["hsc_cells"] >= a.min_cells
    h.to_csv(f"{a.out_prefix}_hsc_by_donor.tsv", sep="\t", index=False)
    print(h.to_string(index=False))
    print(f"donors: {len(h)}; qualified at >= {a.min_cells}: {int(h['qualified'].sum())}; "
          f"HSC cells: {int(h['hsc_cells'].sum()):,}; min per donor: {int(h['hsc_cells'].min())}")

    rows = [{"check": "total_cells", "value": len(d)},
            {"check": "donors", "value": ",".join(sorted(d["donor"].unique()))},
            {"check": "n_libraries", "value": d["orig.ident"].nunique()},
            {"check": "libraries", "value": ",".join(sorted(d["orig.ident"].unique()))}]
    for c in ("predicted.disco", "predicted.bandy", "predicted.Stuart"):
        rows.append({"check": f"fraction_cells_with_{c}", "value": round(d[c].notna().mean(), 5)})

    with zipfile.ZipFile(a.figure_scripts_zip) as z:
        for n in sorted(z.namelist()):
            if not n.endswith((".R", ".Rmd", ".py", ".ipynb")):
                continue
            for i, line in enumerate(z.read(n).decode("utf-8", "replace").splitlines(), 1):
                ext, op = re.search(EXTERNAL, line, re.I), re.search(OPS, line)
                if ext or op:
                    rows.append({"check": "figure_script_line",
                                 "value": f"{n}:{i}\t{'op=' + op.group(0) if op else ''}\t"
                                          f"{line.strip()[:160]}"})
    ind = pd.DataFrame(rows)
    ind.to_csv(f"{a.out_prefix}_independence.tsv", sep="\t", index=False)
    print(ind[ind["check"] != "figure_script_line"].to_string(index=False))
    print(f"figure-script lines naming an external set or an integration op: "
          f"{int((ind['check'] == 'figure_script_line').sum())} (see the tsv)")


if __name__ == "__main__":
    main()
