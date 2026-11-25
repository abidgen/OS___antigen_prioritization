#!/usr/bin/env python3
"""Metadata-only CELLxGENE Census inventory for the Tier A organs.

No expression matrix is read. Outputs a dataset x compartment coverage table with
SOURCE-SCOPED donor identifiers.

Usage:
    python3 -I census_inventory.py <out_prefix> [--census-version 2025-11-08]
    python3 -I census_inventory.py <out_prefix> --from-parquet   # re-tabulate only

Provenance rules enforced here:
  * The Census release is PINNED by default to the string recorded in INVENTORY.md.
    The "stable" alias is deliberately NOT the default: it moves, which would silently
    change results between runs. Pass --census-version to override explicitly.
  * is_primary_data == True, so re-deposits cannot be counted as independent sources.
  * Donor identifiers are scoped as (dataset_id, donor_id). A BARE donor_id is NOT a
    person: the same label is reused across datasets (e.g. Allen brain donor H17.06.013
    appears in 24 Census datasets), and different studies reuse generic labels. Scoped
    pairs are therefore reported as RECORDS pending overlap checks, and the bare count
    is reported as a LOWER BOUND. Neither is the number of independent people.
"""
import argparse
import json

import cellxgene_census
import pandas as pd

# Pinned release. Recorded in data/interim/phase0b/INVENTORY.md section 6.
PINNED_CENSUS_VERSION = "2025-11-08"

ORGANS = ["lung", "heart", "brain", "kidney", "liver"]

COLS = [
    "dataset_id", "assay", "tissue_general", "tissue", "cell_type",
    "is_primary_data", "donor_id", "suspension_type", "disease",
]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("out_prefix")
    ap.add_argument("--census-version", default=PINNED_CENSUS_VERSION,
                    help=f"Census release string (default: pinned {PINNED_CENSUS_VERSION}). "
                         "Passing 'stable' is allowed but NOT reproducible.")
    ap.add_argument("--from-parquet", action="store_true",
                    help="Skip the Census query; re-tabulate from <out_prefix>_cells.parquet "
                         "written by an earlier run of this script.")
    args = ap.parse_args()

    if args.from_parquet:
        all_obs = pd.read_parquet(f"{args.out_prefix}_cells.parquet")
        # organ_query was saved as plain strings; keep everything categorical in memory.
        all_obs["organ_query"] = all_obs["organ_query"].astype("category")
        print(f"loaded {len(all_obs):,} cells from {args.out_prefix}_cells.parquet "
              "(no Census query; release is whatever the parquet was built from)")
        write_tables(all_obs, args.out_prefix)
        return

    if args.census_version == "stable":
        print("WARNING: census_version='stable' is a moving alias. Results are not "
              "reproducible. Record the resolved build date below in data_provenance.md.")

    print(f"cellxgene_census {cellxgene_census.__version__}")
    print(f"requested census_version = {args.census_version!r}")

    directory = cellxgene_census.get_census_version_directory()
    if args.census_version in directory:
        print("release record:",
              json.dumps(directory[args.census_version], indent=2, default=str))

    with cellxgene_census.open_soma(census_version=args.census_version) as census:
        summary = census["census_info"]["summary"].read().concat().to_pandas()
        print("\n== census summary ==")
        print(summary.to_string(index=False))
        build_date = summary.loc[summary["label"] == "census_build_date", "value"]
        resolved = build_date.iloc[0] if len(build_date) else "unknown"
        print(f"\nresolved census_build_date = {resolved}")

        obs = census["census_data"]["homo_sapiens"].obs
        frames = []
        for organ in ORGANS:
            df = obs.read(
                value_filter=(
                    f"tissue_general == '{organ}' and is_primary_data == True"
                ),
                column_names=COLS,
            ).concat().to_pandas()
            df["organ_query"] = organ
            frames.append(df)
            print(f"  {organ}: {len(df):,} primary cells")
        all_obs = pd.concat(frames, ignore_index=True)

    all_obs.to_parquet(f"{args.out_prefix}_cells.parquet", index=False)
    all_obs["organ_query"] = all_obs["organ_query"].astype("category")
    write_tables(all_obs, args.out_prefix)


def write_tables(all_obs: pd.DataFrame, out_prefix: str) -> None:
    def tabulate(frame: pd.DataFrame) -> pd.DataFrame:
        """Per-organ x suspension_type counts, including SOURCE-SCOPED donor records.

        MEMORY NOTE - do not 'simplify' this back to a string key.
        An earlier version built a scoped key with
            frame['dataset_id'].astype(str) + '::' + frame['donor_id'].astype(str)
        Census returns these columns as pandas categoricals (int codes + a small
        dictionary). `.astype(str)` materializes one Python string object per row - 41.3M
        of them per column, with 36-char UUID dataset ids - and the concatenation adds a
        third such array on top of pandas' intermediate copies. That reached 28.2 GB RSS
        and was OOM-killed by the kernel on this 30 GB workstation (2026-11-24).

        Counting the distinct (dataset_id, donor_id) pairs with `ngroups` on the
        categorical columns gives the identical number and stays in int-code space.
        """
        rows = []
        for (organ, susp), g in frame.groupby(
            ["organ_query", "suspension_type"], observed=True
        ):
            rows.append({
                "organ_query": organ,
                "suspension_type": susp,
                "n_cells": len(g),
                # distinct (dataset_id, donor_id) pairs, no string materialization
                "n_donor_records": g.groupby(
                    ["dataset_id", "donor_id"], observed=True
                ).ngroups,
                "n_donor_labels_lower_bound": g["donor_id"].nunique(),
                "n_datasets": g["dataset_id"].nunique(),
                "n_cell_types": g["cell_type"].nunique(),
            })
        return pd.DataFrame(rows)

    summary_all = tabulate(all_obs)
    summary_all.to_csv(f"{out_prefix}_summary.tsv", sep="\t", index=False)
    print("\n== per-organ x suspension_type (ALL disease states) ==")
    print(summary_all.to_string(index=False))

    norm = all_obs[all_obs["disease"] == "normal"]
    summary_norm = tabulate(norm)
    summary_norm.to_csv(f"{out_prefix}_normal_summary.tsv", sep="\t", index=False)
    print("\n== disease == 'normal' only ==")
    print(summary_norm.to_string(index=False))
    print("\nNOTE: n_donor_records counts (dataset_id, donor_id) pairs - RECORDS, pending "
          "overlap checks. n_donor_labels_lower_bound counts bare labels and is a LOWER "
          "BOUND. Neither is the number of independent people.")

    # dataset x compartment coverage, the artifact the gate actually needs.
    # Within one dataset_id group, nunique(donor_id) IS the scoped-pair count.
    cov = (norm.groupby(["organ_query", "suspension_type", "dataset_id", "cell_type"],
                        observed=True)
           .agg(n_cells=("donor_id", "size"),
                n_donor_records=("donor_id", "nunique"))
           .reset_index()
           .sort_values(["organ_query", "suspension_type", "cell_type", "n_cells"],
                        ascending=[True, True, True, False]))
    cov.to_csv(f"{out_prefix}_dataset_by_compartment.tsv", sep="\t", index=False)
    print(f"\nwrote dataset x compartment coverage: {len(cov):,} rows")

    print(f"\nwrote {out_prefix}_summary.tsv / _normal_summary.tsv / "
          f"_dataset_by_compartment.tsv")


if __name__ == "__main__":
    main()
