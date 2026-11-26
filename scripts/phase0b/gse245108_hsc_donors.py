#!/usr/bin/env python3
"""Qualified healthy HSC donors in GSE245108 (Zhang et al. 2024), from cell METADATA only.

Usage:
    python3 -I gse245108_hsc_donors.py <data/raw/GSE245108> <out_prefix> [--min-cells 20]

No expression is read. This answers one question before the production HSC rule is finalized:
how many healthy people in GSE245108 carry enough annotated HSCs to count toward a donor floor?

Sources (both GEO supplementary, staged by fetch_geo.sh):
  Level3M-titrated-cell-annotation   multimodal (RNA+ADT) labels; donor encoded in the UID for
                                     the four "titrated" donors (BF21, BM27, WF26, WM34)
  Level3R-Titrated-Titration-Annot.  RNA labels for ALL libraries, including the titration
                                     libraries CD34-1..4 / CD271-1..4 / TNC-*
HSC = cluster label HSC-1 or HSC-2 (Zhang Level 3). This is the source's own label; the mapping
to the atlas `ann_l3 == "HSC"` label is a separate, written decision (not made here).

Library -> donor for the titration libraries:
  CD34-3 / CD271-3 -> BF32   (GEO `adt:` field: CD34_3 / CD271_3_antibody_features.csv)
  CD34-4 / CD271-4 -> BM32   (GEO `adt:` field: CD34_4 / CD271_4_antibody_features.csv)
  CD34-1 / CD271-1 -> WM22   INFERRED from GSM order only (no file link in GEO)
  CD34-2 / CD271-2 -> WF32   INFERRED from GSM order only
  TNC-1-2-* (WM22+WF32 pooled), TNC-3-4-* (BM32+BF32 pooled) -> UNASSIGNABLE: two donors per
  library with no per-cell donor call in the annotation; reported, never credited to a person.
1 vs 2 is a label question only: both are distinct people, so the person count does not depend
on it. Confirming it needs a sex-gene check on the h5 matrices (WM22 male, WF32 female).

AML: every library/UID containing "AML" is excluded before counting (GEO files GSE245108_AML-*,
GSM titles AML_*). Note GEO carries four AML h5 files (AML-7_2, -12_2, -13, -14) but three AML
GSM groups; the name rule covers all of them.

Writes <out_prefix>_by_library.tsv and <out_prefix>_by_donor.tsv.
"""
import argparse

import pandas as pd

HSC_LABELS = {"HSC-1", "HSC-2"}
TITRATION_DONOR = {  # library prefix -> (donor, evidence)
    "CD34-3": ("BF32", "geo_adt_field"), "CD271-3": ("BF32", "geo_adt_field"),
    "CD34-4": ("BM32", "geo_adt_field"), "CD271-4": ("BM32", "geo_adt_field"),
    "CD34-1": ("WM22", "inferred_gsm_order"), "CD271-1": ("WM22", "inferred_gsm_order"),
    "CD34-2": ("WF32", "inferred_gsm_order"), "CD271-2": ("WF32", "inferred_gsm_order"),
}
AGES = {"BF21": 21, "WM22": 22, "WF26": 26, "BM27": 27, "WF32": 32, "BF32": 32, "BM32": 32,
        "WM34": 34}


def library_of(uid: pd.Series) -> pd.Series:
    return uid.str.split(".", n=1).str[1].str.strip()


def donor_of(lib: str):
    head = lib.split("_")[0]
    if head in AGES:                       # e.g. WF26_031423_CD34
        return head, "uid_prefix"
    if lib in TITRATION_DONOR:
        return TITRATION_DONOR[lib]
    if lib.startswith("TNC-"):
        return "UNASSIGNABLE_pooled", "two_donor_pool"
    return "UNKNOWN", "unmapped"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("raw_dir")
    ap.add_argument("out_prefix")
    ap.add_argument("--min-cells", type=int, default=20)
    a = ap.parse_args()

    r = pd.read_csv(f"{a.raw_dir}/GSE245108_Level3R-Titrated-Titration-Annotation.txt.gz",
                    sep="\t")
    r.columns = [c.strip() for c in r.columns]
    r["library"] = library_of(r["UID"])
    m = pd.read_csv(f"{a.raw_dir}/GSE245108_Level3M-titrated-cell-annotation.txt.gz", sep="\t")
    m.columns = [c.strip() for c in m.columns]
    m["library"] = library_of(m["UID"])

    n_aml = int(r["library"].str.contains("AML").sum())
    r = r[~r["library"].str.contains("AML")]
    m = m[~m["library"].str.contains("AML")]
    print(f"Level3R: {len(r):,} non-AML cells ({n_aml} AML-tagged excluded); "
          f"Level3M: {len(m):,} cells")

    lib = (r.assign(hsc=r["Cluster"].isin(HSC_LABELS))
             .groupby("library").agg(cells=("UID", "size"), hsc_rna=("hsc", "sum"))
             .reset_index())
    mm = (m.assign(hsc=m["Level 3 Multimodal"].isin(HSC_LABELS))
            .groupby("library")["hsc"].sum().rename("hsc_multimodal"))
    lib = lib.merge(mm, on="library", how="left")
    lib[["donor", "donor_evidence"]] = lib["library"].apply(lambda s: pd.Series(donor_of(s)))
    lib["fraction"] = lib["library"].str.extract(r"(CD34|CD271|TNC)", expand=False)
    lib = lib.sort_values(["donor", "library"])
    lib.to_csv(f"{a.out_prefix}_by_library.tsv", sep="\t", index=False)

    per = lib[lib["donor"].isin(AGES)]
    don = (per.groupby("donor")
              .agg(hsc_rna=("hsc_rna", "sum"),
                   hsc_cd34_fraction=("hsc_rna", lambda s: int(s[per.loc[s.index, "fraction"] == "CD34"].sum())),
                   libraries=("library", lambda s: ",".join(sorted(s))),
                   donor_evidence=("donor_evidence", lambda s: ",".join(sorted(set(s)))))
              .reset_index())
    don["age"] = don["donor"].map(AGES)
    don["qualified"] = don["hsc_rna"] >= a.min_cells
    don = don.sort_values("donor")
    don.to_csv(f"{a.out_prefix}_by_donor.tsv", sep="\t", index=False)

    unassigned = int(lib.loc[~lib["donor"].isin(AGES), "hsc_rna"].sum())
    print(lib.to_string(index=False))
    print()
    print(don.to_string(index=False))
    print(f"\nqualified healthy donors (>= {a.min_cells} HSCs, RNA labels): "
          f"{int(don['qualified'].sum())} / {len(AGES)}; "
          f"HSCs in pooled/unassignable libraries (not credited): {unassigned}")
    missing = sorted(set(AGES) - set(don["donor"]))
    if missing:
        print(f"donors with no assignable library: {missing}")


if __name__ == "__main__":
    main()
