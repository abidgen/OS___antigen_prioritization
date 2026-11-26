#!/usr/bin/env python3
"""Observed coverage of every compartment in config/liability_tiers.yaml.

Usage:
    python3 -I tier_coverage.py <liability_tiers.yaml> <phase0b_dir> <out_tsv>

Reads (all in <phase0b_dir>, produced by the other Phase 0b scripts):
    census_cells.parquet, census_donor_persons.tsv, cite_annotated_metadata.tsv

For each compartment and each accepted assay, counts QUALIFIED persons: persons with
>= floors.min_cells_per_person cells of that compartment (summed over its labels).
Persons are the person key named in floors.person_count. Prenatal donors are excluded
when floors.exclude_prenatal_donors is true, and the excluded count is reported.

Assays are reported separately AND as a union. The floor is checked PER ASSAY (best accepted
assay), never on persons summed or unioned across assays (decision_contract.yaml
coverage_adequacy); the union is reported for information.

Fails loudly on any census label that does not exist for that organ: a typo in the YAML
must not read as "zero coverage".
"""
import re
import sys

from pathlib import Path

import pandas as pd
import yaml

# Same pattern as census_donor_overlap.py (duplicated: python -I does not put the script
# directory on sys.path, so the two cannot import each other).
PRENATAL = re.compile(r"post-fertilization|LMP month|Carnegie|embryonic|fetal", re.IGNORECASE)


def census_groups(d: str, person_col: str) -> pd.DataFrame:
    cells = pd.read_parquet(
        f"{d}/census_cells.parquet",
        columns=["organ_query", "suspension_type", "dataset_id", "donor_id",
                 "cell_type", "disease"],
    )
    cells = cells[cells["disease"] == "normal"]
    g = (cells.groupby(["organ_query", "suspension_type", "dataset_id", "donor_id",
                        "cell_type"], observed=True)
         .size().rename("n_cells").reset_index())
    del cells
    for c in ("organ_query", "suspension_type", "dataset_id", "donor_id", "cell_type"):
        g[c] = g[c].astype(str)
    persons = pd.read_csv(f"{d}/census_donor_persons.tsv", sep="\t", dtype=str,
                          keep_default_na=False)
    persons["prenatal"] = persons["stages"].str.split(";").map(
        lambda st: any(PRENATAL.search(s) for s in st))
    g = g.merge(persons[["dataset_id", "donor_id", person_col, "prenatal"]],
                on=["dataset_id", "donor_id"], how="left", validate="many_to_one")
    if g[person_col].isna().any():
        raise SystemExit("census cells without a person key: rerun census_donor_overlap")
    return g.rename(columns={person_col: "person"})


def qualified(df: pd.DataFrame, min_cells: int) -> set:
    per = df.groupby("person")["n_cells"].sum()
    return set(per[per >= min_cells].index)


def main() -> None:
    cfg_path, d, out = sys.argv[1:4]
    cfg = yaml.safe_load(open(cfg_path))
    fl = cfg["floors"]
    min_cells, floor, sens = (fl["min_cells_per_person"], fl["pilot_min_persons"],
                              fl["sensitivity_min_persons"])
    excl_pre = fl["exclude_prenatal_donors"]

    cg = census_groups(d, fl["person_count"])
    atlas = pd.read_csv(f"{d}/cite_annotated_metadata.tsv", sep="\t",
                        usecols=[cfg["sources"]["pediatric_atlas"]["label_column"],
                                 cfg["sources"]["pediatric_atlas"]["donor_column"]])
    atlas.columns = ["label", "person"]

    rows = []
    for c in cfg["compartments"]:
        r = {k: c.get(k, "") for k in ("id", "organ", "tier", "role", "label", "cl_id")}
        r["accepted_assays"] = ",".join(c["accepted_assays"])
        union: set = set()
        best = 0
        if "census_labels" in c:
            sub = cg[cg["organ_query"] == c["organ"]]
            known = set(sub["cell_type"])
            bad = [l for l in c["census_labels"] if l not in known]
            if bad:
                raise SystemExit(f"{c['id']}: labels not in Census {c['organ']}: {bad}")
            sub = sub[sub["cell_type"].isin(c["census_labels"])]
            pre = sub[sub["prenatal"]]
            r["prenatal_persons_excluded"] = pre["person"].nunique() if excl_pre else 0
            if excl_pre:
                sub = sub[~sub["prenatal"]]
            for assay in ("cell", "nucleus"):
                s = sub[sub["suspension_type"] == assay]
                q = qualified(s, min_cells)
                r[f"persons_any_{assay}"] = s["person"].nunique()
                r[f"persons_qualified_{assay}"] = len(q)
                if assay in c["accepted_assays"]:
                    union |= q
                    best = max(best, len(q))
            acc = sub[sub["suspension_type"].isin(c["accepted_assays"])]
            r["n_cells_accepted"] = int(acc["n_cells"].sum())
            r["n_datasets_accepted"] = acc["dataset_id"].nunique()
            r["source"] = f"census {cfg['sources']['census']['release']}"
        elif "pediatric_atlas_labels" in c:
            s = atlas[atlas["label"].isin(c["pediatric_atlas_labels"])]
            if s.empty:
                raise SystemExit(f"{c['id']}: no atlas cells for {c['pediatric_atlas_labels']}")
            per = s.groupby("person").size()
            union = set(per[per >= min_cells].index)
            best = len(union)
            r["persons_qualified_atlas"] = len(union)
            r["n_cells_accepted"] = len(s)
            r["source"] = "pediatric_atlas"
            if "gse245108" in c.get("source", []):
                g = cfg["sources"]["gse245108"]
                r["gse245108_declared_healthy_donors"] = len(g["healthy_donors"])
                gp = Path(d) / "gse245108_hsc_by_donor.tsv"   # gse245108_hsc_donors.py
                if gp.exists():
                    gd = pd.read_csv(gp, sep="\t")
                    gq = gd[gd["hsc_rna"] >= min_cells]
                    r["gse245108_persons_qualified"] = len(gq)
                    r["gse245108_hsc_cells"] = int(gd["hsc_rna"].sum())
                    r["gse245108_min_hsc_per_donor"] = int(gd["hsc_rna"].min())
                else:
                    r["gse245108_persons_qualified"] = "not_inventoried"
                r["gse245108_in_pilot"] = bool(g.get("in_pilot", False))
                r["independence"] = g["independence_with_pediatric_atlas"]
        r["persons_qualified_accepted"] = len(union)          # union over accepted assays (info)
        r["persons_qualified_best_assay"] = best              # what the floor is checked on
        r[f"meets_pilot_floor_{floor}"] = best >= floor
        r[f"meets_sensitivity_floor_{sens}"] = best >= sens
        # A per-compartment pilot override must carry its own status and justification; it is
        # reported beside the default floor, never in place of it.
        ov = c.get("pilot_floor_override")
        if ov is not None:
            for k in ("value", "status", "justification"):
                if k not in ov:
                    raise SystemExit(f"{c['id']}: pilot_floor_override lacks {k!r}")
        applied = ov["value"] if ov else floor
        r["pilot_floor_applied"] = applied
        r["pilot_floor_source"] = "override" if ov else "default"
        r["meets_applied_pilot_floor"] = best >= applied
        r["decision_status"] = ov["status"] if ov else "standard"
        r["floor_decision"] = c.get("floor_decision", "")
        rows.append(r)

    t = pd.DataFrame(rows)
    t.to_csv(out, sep="\t", index=False)
    show = [c for c in ["id", "role", "accepted_assays", "persons_qualified_cell",
                        "persons_qualified_nucleus", "persons_qualified_atlas",
                        "prenatal_persons_excluded", "persons_qualified_accepted",
                        "persons_qualified_best_assay",
                        f"meets_pilot_floor_{floor}", "pilot_floor_applied",
                        "meets_applied_pilot_floor", f"meets_sensitivity_floor_{sens}"]
            if c in t.columns]
    print(f"min_cells_per_person={min_cells}  pilot_floor={floor}  sensitivity={sens}  "
          f"exclude_prenatal={excl_pre}\n")
    print(t[show].to_string(index=False))
    req = t[t["role"] == "required"]
    fail = req[~req["meets_applied_pilot_floor"]]
    dflt = req[~req[f"meets_pilot_floor_{floor}"]]
    print(f"\nrequired compartments below the APPLIED pilot floor: {len(fail)} / {len(req)}"
          + (f" -> {list(fail['id'])}" if len(fail) else ""))
    print(f"required compartments below the default floor {floor}: {len(dflt)} / {len(req)}"
          + (f" -> {list(dflt['id'])}" if len(dflt) else ""))
    prov = t[t["decision_status"] != "standard"]
    for _, x in prov.iterrows():
        print(f"NOTE {x['id']}: floor {x['pilot_floor_applied']} by override, "
              f"status={x['decision_status']}")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
