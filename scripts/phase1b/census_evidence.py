#!/usr/bin/env python3
"""Phase 1b Step 8: donor-level and compartment-level liability evidence from the Census extract.

    python3 -I census_evidence.py <repo> <out_dir> [--compartments a,b,...]

Resumable: a compartment whose outputs already exist is skipped, so a long run can be
restarted. One compartment is held in memory at a time.

Outputs in <out_dir>:
  census_donor_evidence.parquet       per (gene, compartment, person, assay, dataset-set)
  census_compartment_evidence.tsv     per (gene, compartment): the contract's state
  census_assay_evidence.tsv           per (gene, compartment, assay): state + adequacy
  per-compartment/<compartment>.parquet   intermediate, for resumability

Rules (all from config/, enforced in src/scoring):
  * feature presence is applied BEFORE aggregation; a dataset that did not measure a gene
    contributes no unit, so its stored zeros can never read as absence
  * persons are the conservative identity, counted per assay, never pooled across assays
  * the donor floor governs CLEARANCE only: one qualified unit above tau is a positive, and
    single-unit positives are labelled rather than discarded
"""
import sys
from pathlib import Path

import pandas as pd


def main() -> None:
    repo = Path(sys.argv[1]).resolve()
    out = Path(sys.argv[2])
    only = None
    if "--compartments" in sys.argv:
        only = sys.argv[sys.argv.index("--compartments") + 1].split(",")
    sys.path.insert(0, str(repo / "src"))
    from scoring import contract as K
    from scoring.evidence import assay_evidence, compartment_evidence
    from scoring.ingest_census import compartment_units, list_compartments, merge_person_units

    C = K.load()
    cand = pd.read_csv(repo / "data/interim/phase1b/candidate_universe.tsv", sep="\t",
                       comment="#")
    genes = sorted(cand.loc[cand.candidate.astype(str).isin(["True", "true"]), "gene"])
    print(f"candidates: {len(genes):,}")

    man = list_compartments(repo, C)
    if only:
        man = man[man.compartment.isin(only)]
    out.mkdir(parents=True, exist_ok=True)
    per_dir = out / "per-compartment"
    per_dir.mkdir(exist_ok=True)

    tier_a = set(C.compartment_ids(tier="A"))
    all_rows = []
    for _, row in man.sort_values("n_cells").iterrows():
        comp = row.compartment
        cache = per_dir / f"{comp}.parquet"
        if cache.exists():
            print(f"  {comp:<30} cached")
            all_rows.append(pd.read_parquet(cache))
            continue
        print(f"  {comp:<30} {row.n_cells:>9,} cells ...", end="", flush=True)
        units, tbl = compartment_units(repo, C, comp, genes=genes)
        merged = merge_person_units(units)
        tbl["compartment"] = comp
        tbl.to_parquet(cache, index=False)
        all_rows.append(tbl)
        print(f" {len(merged):,} units, {tbl.person.nunique()} persons")

    donor = pd.concat(all_rows, ignore_index=True)
    donor["detection_fraction"] = (donor.n_detected / donor.n_cells).where(donor.gene_measured)
    donor.to_parquet(out / "census_donor_evidence.parquet", index=False)
    print(f"\ndonor-level rows: {len(donor):,} -> census_donor_evidence.parquet")

    # ---- compartment and assay level, through the engine ---------------------------------
    from scoring.ingest_census import SUSPENSION_TO_ASSAY
    from scoring.evidence import Unit
    assay_rows, comp_rows = [], []
    for comp, g_comp in donor.groupby("compartment"):
        if comp not in tier_a and comp not in set(C.compartment_ids(tier="B")):
            continue
        spec = C.compartment(comp)
        accepted = set(spec["accepted_assays"])
        floor = C.floor_for(comp)
        for gene, g in g_comp.groupby("gene"):
            assays = []
            for susp, gg in g.groupby("suspension_type"):
                assay = SUSPENSION_TO_ASSAY.get(susp)
                if assay is None or assay not in accepted:
                    continue          # assay not accepted for this compartment by config
                units = merge_person_units([
                    Unit(gene=gene, compartment=comp, source="census", assay=assay,
                         person=r.person, n_cells=int(r.n_cells), n_detected=int(r.n_detected),
                         gene_measured=True, dataset=r.dataset_id)
                    for r in gg[gg.gene_measured].itertuples()])
                a = assay_evidence(units, C, gene=gene, compartment=comp, source="census",
                                   assay=assay, floor=floor)
                assays.append(a)
                assay_rows.append(dict(
                    gene=gene, compartment=comp, assay=assay, state=a.state,
                    n_qualified_persons=a.n_qualified, n_positive_units=a.n_positive_units,
                    adequacy=a.adequacy, floor=floor, tau=a.tau,
                    max_detection_fraction=a.max_detection_fraction,
                    single_unit_positive=a.single_unit_positive,
                    n_persons_seen=int(gg.person.nunique()),
                    n_persons_unmeasured=int(gg[~gg.gene_measured].person.nunique()),
                    positive_persons=";".join(a.positive_persons)))
            ce = compartment_evidence(assays, C, gene=gene, compartment=comp, source="census")
            comp_rows.append(dict(gene=gene, compartment=comp, source="census", state=ce.state,
                                  role=ce.role, tier=spec["tier"],
                                  organ=spec["organ"], evidence_basis=ce.evidence_basis,
                                  reason=ce.reason,
                                  single_unit_positive=ce.single_unit_positive,
                                  assays_evaluated=";".join(a.assay for a in assays)))
    pd.DataFrame(assay_rows).to_csv(out / "census_assay_evidence.tsv", sep="\t", index=False)
    comp_df = pd.DataFrame(comp_rows)
    comp_df.to_csv(out / "census_compartment_evidence.tsv", sep="\t", index=False)
    print(f"assay-level rows: {len(assay_rows):,} -> census_assay_evidence.tsv")
    print(f"compartment-level rows: {len(comp_df):,} -> census_compartment_evidence.tsv")
    print("\nstate counts per compartment:")
    print(comp_df.pivot_table(index="compartment", columns="state", values="gene",
                              aggfunc="count", fill_value=0).to_string())


if __name__ == "__main__":
    main()
