#!/usr/bin/env python3
"""Cross-dataset donor overlap check for the CELLxGENE Census Tier A inventory.

Metadata only. Turns (dataset_id, donor_id) RECORDS into estimated PERSONS, so that donor
floors in the Tier A gate count people rather than deposits.

Usage:
    python3 -I census_donor_overlap.py <out_prefix> [--census-version 2025-11-08]
    python3 -I census_donor_overlap.py <out_prefix> --from-cache   # offline re-run

Reads  <out_prefix>_cells.parquet            (from census_inventory.py)
Caches <out_prefix>_datasets.parquet         (dataset -> collection, title, DOI)
       <out_prefix>_donor_attributes.parquet (one row per dataset x donor x attributes)
Writes <out_prefix>_donor_label_overlap.tsv  audit: every bare label seen in >1 dataset
       <out_prefix>_donor_persons.tsv        record -> person-cluster keys (both rules)
       <out_prefix>_compartment_donors.tsv   organ x suspension x cell_type, normal only
       <out_prefix>_organ_donors.tsv         organ x suspension, normal only

Rules (each is a design decision, stated so a reader can disagree):
  R1  Same bare label, same COLLECTION, attributes consistent -> same person. A collection
      is one study's deposit; Allen-style collections split one donor across many regional
      datasets, which is the main source of record inflation.
  R2  Attributes conflict -> different people (label collision), in any collection.
      Conflict = sex differs where both are known, OR the age intervals parsed from
      development_stage are more than 1 year apart. Parsed: 'N-year-old' -> [N, N+1];
      'N year-old and over' -> [N, inf); 'N-month-old' / 'newborn' -> [0, 2]; any prenatal
      stage (post-fertilization, LMP month, Carnegie, embryonic, fetal) -> [-1, 0], so
      fetal vs adult always conflicts. Unparsed coarse stages ('adult', 'prime adult',
      'fifth decade') never conflict - their bounds are not relied on here.
  R3  Same DISTINCTIVE label across collections, attributes consistent -> possibly the same
      person. Merged only under the conservative rule.
  R4  Same GENERIC label (e.g. 'donor1', 'P3', '7') across collections -> kept separate
      under both rules; reuse of such labels across studies is coincidence, not identity.

Two estimates:
  n_persons_liberal      R1 + R2 only (cross-collection labels never merged).
  n_persons_conservative R1 + R2 + R3 (distinctive labels merged across collections).
Donor floors should use n_persons_conservative.

What neither estimate can detect: one person deposited under DIFFERENT labels in different
collections. Metadata cannot see that, so n_persons_conservative is not a strict lower
bound on people. It is the most-merged estimate this metadata supports.
"""
import argparse
import re

import pandas as pd

PINNED_CENSUS_VERSION = "2025-11-08"
ORGANS = ["lung", "heart", "brain", "kidney", "liver"]
ATTR_COLS = ["dataset_id", "donor_id", "sex", "development_stage", "self_reported_ethnicity"]

GENERIC = re.compile(
    r"^(donor|patient|subject|sample|individual|indiv|case|ctrl|control|healthy|hd|"
    r"d|p|s|pt|h|n|c)?[\s_\-.#]?0*\d{1,3}[a-z]?$",
    re.IGNORECASE,
)
YEARS = re.compile(r"^(\d+)-year-old stage")
YEARS_AND_OVER = re.compile(r"^(\d+) year-old and over")
INFANT = re.compile(r"^(\d+-month-old|newborn|neonatal|infant)", re.IGNORECASE)
PRENATAL = re.compile(r"post-fertilization|LMP month|Carnegie|embryonic|fetal", re.IGNORECASE)
NUMERIC = re.compile(r"^\d{1,4}$")
UNKNOWN_SEX = {"unknown", "na", ""}


def fetch(prefix: str, version: str) -> None:
    import cellxgene_census

    with cellxgene_census.open_soma(census_version=version) as census:
        ds = census["census_info"]["datasets"].read().concat().to_pandas()
        ds = ds[["dataset_id", "collection_id", "collection_name", "collection_doi",
                 "dataset_title", "citation"]]
        ds.to_parquet(f"{prefix}_datasets.parquet", index=False)
        print(f"datasets table: {len(ds):,} rows")

        obs = census["census_data"]["homo_sapiens"].obs
        parts = []
        for organ in ORGANS:
            df = obs.read(
                value_filter=f"tissue_general == '{organ}' and is_primary_data == True",
                column_names=ATTR_COLS,
            ).concat().to_pandas()
            # dedupe per organ so 41M cells never sit in memory at once
            df = df.drop_duplicates().astype(str)
            print(f"  {organ}: {len(df):,} distinct dataset x donor x attribute rows")
            parts.append(df)
    attrs = pd.concat(parts, ignore_index=True).drop_duplicates()
    attrs.to_parquet(f"{prefix}_donor_attributes.parquet", index=False)
    print(f"donor attributes: {len(attrs):,} rows (census_version={version})")


def age_interval(stage: str):
    """development_stage -> (lo, hi) in years, or None when too coarse to rely on."""
    if m := YEARS.match(stage):
        n = int(m.group(1))
        return (n, n + 1)
    if m := YEARS_AND_OVER.match(stage):
        return (int(m.group(1)), float("inf"))
    if PRENATAL.search(stage):
        return (-1, 0)
    if INFANT.match(stage):
        return (0, 2)
    return None


def conflicts(a: pd.Series, b: pd.Series) -> bool:
    """a, b: rows with 'sexes' and 'ages' sets. True if they cannot be the same person."""
    sa, sb = a["sexes"] - UNKNOWN_SEX, b["sexes"] - UNKNOWN_SEX
    if sa and sb and not (sa & sb):
        return True
    if a["ages"] and b["ages"]:
        # conflict only if NO pair of intervals is within 1 year of overlapping
        if not any(x[0] <= y[1] + 1 and y[0] <= x[1] + 1
                   for x in a["ages"] for y in b["ages"]):
            return True
    return False


def cluster_label(recs: pd.DataFrame) -> list[int]:
    """Greedy attribute-compatible clustering of one label's records. Returns cluster ids."""
    reps: list[pd.Series] = []
    out = []
    for _, r in recs.iterrows():
        for i, rep in enumerate(reps):
            if not conflicts(r, rep):
                reps[i] = pd.Series({"sexes": rep["sexes"] | r["sexes"],
                                     "ages": rep["ages"] | r["ages"]})
                out.append(i)
                break
        else:
            reps.append(r[["sexes", "ages"]])
            out.append(len(reps) - 1)
    return out


def analyse(prefix: str) -> None:
    ds = pd.read_parquet(f"{prefix}_datasets.parquet")
    attrs = pd.read_parquet(f"{prefix}_donor_attributes.parquet")

    # one row per scoped record, attributes as sets (a donor may carry >1 stage value)
    rec = (attrs.groupby(["dataset_id", "donor_id"])
           .agg(sexes=("sex", lambda s: frozenset(s)),
                stages=("development_stage", lambda s: frozenset(s)),
                ethnicities=("self_reported_ethnicity", lambda s: frozenset(s)))
           .reset_index())
    rec["ages"] = rec["stages"].map(lambda st: frozenset(i for i in map(age_interval, st) if i is not None))
    rec = rec.merge(ds[["dataset_id", "collection_id", "collection_name"]],
                    on="dataset_id", how="left", validate="many_to_one")
    missing = rec["collection_id"].isna().sum()
    if missing:
        raise SystemExit(f"{missing} records have no collection in the datasets table")
    rec["generic_label"] = rec["donor_id"].map(
        lambda d: bool(GENERIC.match(d.strip()) or NUMERIC.match(d.strip())))

    # R2: split each bare label into attribute-compatible clusters
    rec["attr_cluster"] = 0
    multi = rec["donor_id"].duplicated(keep=False)
    for label, idx in rec[multi].groupby("donor_id").groups.items():
        rec.loc[idx, "attr_cluster"] = cluster_label(rec.loc[idx])

    lab = rec["donor_id"] + "#" + rec["attr_cluster"].astype(str)
    # liberal: R1 + R2 -> merge within collection only
    rec["person_liberal"] = rec["collection_id"] + "|" + lab
    # conservative: R1 + R2 + R3 -> distinctive labels merged across collections;
    # generic labels (R4) stay collection-scoped
    rec["person_conservative"] = rec["person_liberal"].where(rec["generic_label"], "*|" + lab)

    # audit table: every bare label in >1 dataset, with its classification
    rows = []
    for label, g in rec[multi].groupby("donor_id"):
        n_coll = g["collection_id"].nunique()
        n_attr = g["attr_cluster"].nunique()
        if n_attr > 1:
            cls = "label_collision"            # R2
        elif n_coll == 1:
            cls = "within_collection_reuse"    # R1
        elif g["generic_label"].iloc[0]:
            cls = "generic_cross_collection"   # R4
        else:
            cls = "cross_collection_candidate"  # R3
        rows.append({
            "donor_label": label,
            "class": cls,
            "n_datasets": g["dataset_id"].nunique(),
            "n_collections": n_coll,
            "n_attribute_clusters": n_attr,
            "sexes": ";".join(sorted(set().union(*g["sexes"]))),
            "stages": ";".join(sorted(set().union(*g["stages"]))),
            "collections": " || ".join(sorted(g["collection_name"].unique())),
        })
    audit = pd.DataFrame(rows).sort_values(["class", "n_datasets"], ascending=[True, False])
    audit.to_csv(f"{prefix}_donor_label_overlap.tsv", sep="\t", index=False)
    print("\n== bare labels appearing in >1 dataset, by class ==")
    print(audit["class"].value_counts().to_string())

    keep = ["dataset_id", "donor_id", "collection_id", "generic_label", "attr_cluster",
            "person_liberal", "person_conservative"]
    out = rec[keep].copy()
    for c in ("sexes", "stages"):
        out[c] = rec[c].map(lambda s: ";".join(sorted(s)))
    out.to_csv(f"{prefix}_donor_persons.tsv", sep="\t", index=False)

    # join person keys onto normal cells, aggregating to (organ, susp, dataset, donor, cell_type)
    cells = pd.read_parquet(
        f"{prefix}_cells.parquet",
        columns=["organ_query", "suspension_type", "dataset_id", "donor_id",
                 "cell_type", "disease"],
    )
    cells = cells[cells["disease"] == "normal"]
    by_ct = (cells.groupby(["organ_query", "suspension_type", "dataset_id", "donor_id",
                            "cell_type"], observed=True)
             .size().rename("n_cells").reset_index())
    del cells
    for c in ("organ_query", "suspension_type", "dataset_id", "donor_id", "cell_type"):
        by_ct[c] = by_ct[c].astype(str)
    by_ct = by_ct.merge(rec[["dataset_id", "donor_id", "collection_id",
                             "person_liberal", "person_conservative"]],
                        on=["dataset_id", "donor_id"], how="left", validate="many_to_one")
    unjoined = by_ct["person_liberal"].isna().sum()
    if unjoined:
        raise SystemExit(f"{unjoined} cell groups have no donor attribute record; "
                         "cells parquet and attribute cache are from different releases?")

    # by_ct is aggregated (far fewer rows than cells), so string keys are cheap here
    by_ct["record_key"] = by_ct["dataset_id"] + "|" + by_ct["donor_id"]

    def summarise(keys):
        return (by_ct.groupby(keys)
                .agg(n_cells=("n_cells", "sum"),
                     n_datasets=("dataset_id", "nunique"),
                     n_collections=("collection_id", "nunique"),
                     n_donor_records=("record_key", "nunique"),
                     n_persons_liberal=("person_liberal", "nunique"),
                     n_persons_conservative=("person_conservative", "nunique"))
                .reset_index())

    organ = summarise(["organ_query", "suspension_type"])
    organ.to_csv(f"{prefix}_organ_donors.tsv", sep="\t", index=False)
    print("\n== disease == 'normal', primary only: records vs estimated persons ==")
    print(organ.to_string(index=False))

    comp = summarise(["organ_query", "suspension_type", "cell_type"]).sort_values(
        ["organ_query", "suspension_type", "n_persons_conservative"],
        ascending=[True, True, False])
    comp.to_csv(f"{prefix}_compartment_donors.tsv", sep="\t", index=False)
    print(f"\nwrote compartment table: {len(comp):,} rows")
    print("\nNOTE: one person deposited under different labels in different collections is "
          "invisible to metadata; n_persons_conservative is the most-merged estimate this "
          "metadata supports, not a strict lower bound.")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("out_prefix")
    ap.add_argument("--census-version", default=PINNED_CENSUS_VERSION)
    ap.add_argument("--from-cache", action="store_true",
                    help="skip the Census query; use cached _datasets / _donor_attributes")
    args = ap.parse_args()
    if not args.from_cache:
        if args.census_version == "stable":
            print("WARNING: 'stable' is a moving alias; results are not reproducible.")
        fetch(args.out_prefix, args.census_version)
    analyse(args.out_prefix)


if __name__ == "__main__":
    main()
