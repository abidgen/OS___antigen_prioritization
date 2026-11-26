#!/usr/bin/env python3
"""Per sub-label x assay coverage of every Census compartment (metadata only).

For each compartment in liability_tiers.yaml with census_labels, and each label and each
suspension_type (cell AND nucleus, whether or not the compartment accepts it), reports cells,
persons and qualified persons under the same rules as tier_coverage.py (normal, primary,
prenatal excluded, persons = floors.person_count, qualified = >= min_cells_per_person).

Used for the configuration review: it shows when a pooled compartment's floor is met by one
sub-label only (dilution risk for an antigen restricted to the other), and what admitting
snRNA would add.

Usage: python -I compartment_sublabel_coverage.py <liability_tiers.yaml> <phase0b_dir> <out_tsv>
"""
import re
import sys

import pandas as pd
import yaml

PRENATAL = re.compile(r"post-fertilization|LMP month|Carnegie|embryonic|fetal", re.IGNORECASE)


def main() -> None:
    cfg_path, d, out = sys.argv[1:4]
    cfg = yaml.safe_load(open(cfg_path))
    fl = cfg["floors"]
    cells = pd.read_parquet(f"{d}/census_cells.parquet",
                            columns=["organ_query", "suspension_type", "dataset_id", "donor_id",
                                     "cell_type", "disease"])
    cells = cells[cells["disease"] == "normal"]
    g = (cells.groupby(["organ_query", "suspension_type", "dataset_id", "donor_id", "cell_type"],
                       observed=True).size().rename("n").reset_index())
    del cells
    for c in ("organ_query", "suspension_type", "dataset_id", "donor_id", "cell_type"):
        g[c] = g[c].astype(str)
    p = pd.read_csv(f"{d}/census_donor_persons.tsv", sep="\t", dtype=str, keep_default_na=False)
    p["prenatal"] = p["stages"].str.split(";").map(lambda st: any(PRENATAL.search(s) for s in st))
    g = g.merge(p[["dataset_id", "donor_id", fl["person_count"], "prenatal"]],
                on=["dataset_id", "donor_id"], how="left", validate="many_to_one")
    g = g.rename(columns={fl["person_count"]: "person"})
    if fl["exclude_prenatal_donors"]:
        g = g[~g["prenatal"]]
    rows = []
    for c in cfg["compartments"]:
        if "census_labels" not in c:
            continue
        sub = g[(g["organ_query"] == c["organ"]) & g["cell_type"].isin(c["census_labels"])]
        for susp in ("cell", "nucleus"):
            s = sub[sub["suspension_type"] == susp]
            for lab in c["census_labels"] + ["__ALL_LABELS__"]:
                t = s if lab == "__ALL_LABELS__" else s[s["cell_type"] == lab]
                per = t.groupby("person")["n"].sum()
                rows.append({"compartment": c["id"], "role": c["role"],
                             "accepted_assays": ",".join(c["accepted_assays"]),
                             "suspension_type": susp, "assay_accepted": susp in c["accepted_assays"],
                             "label": lab, "n_cells": int(t["n"].sum()), "n_persons": len(per),
                             "n_persons_qualified": int((per >= fl["min_cells_per_person"]).sum()),
                             "n_datasets": t["dataset_id"].nunique()})
    t = pd.DataFrame(rows)
    t.to_csv(out, sep="\t", index=False)
    print(t[t["n_cells"] > 0].to_string(index=False))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
