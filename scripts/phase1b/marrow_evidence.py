#!/usr/bin/env python3
"""Phase 1b Step 7: pediatric-atlas marrow liability evidence (HSC, progenitors, MSC).

    python3 -I marrow_evidence.py <repo> <out_dir>

Consumes the R export (atlas_evidence.tsv, atlas_features.tsv, atlas_join_check.tsv) and runs
it through the tested engine. The join check is re-read and asserted here too, so this script
refuses to produce evidence from an export whose counts were not verified against metadata.

Decisions this script does NOT make, and where they come from:
  donor floor         9 for marrow_HSC (pilot_floor_override), 10 elsewhere; both reported
  thresholds          cite_seq_rna detection fraction from the contract
  HSC decision        hsc.pilot table, single source, always provisional_pilot_hsc_bound
  Tier B (bone_MSC)   penalty component; NA when coverage is inadequate, never 0

Enriched and unenriched marrow strata are preserved as separate rows and ALSO combined per
person, because the contract's unit is (person x compartment x assay x source): a donor's
cells are one unit regardless of which sorting stratum they came from. Both views are written.

THE PILOT GATE IS RNA-ONLY. The atlas ADT panel measures 0 of the 2,801 candidates
(atlas_features.tsv), so there is no protein evidence to report for any candidate from this
source, let alone to gate on. That is recorded explicitly rather than left implicit.
"""
import sys
from pathlib import Path

import pandas as pd


def main() -> None:
    repo = Path(sys.argv[1]).resolve()
    out = Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(repo / "src"))
    from scoring import contract as K
    from scoring.evidence import Unit, assay_evidence, compartment_evidence
    from scoring.gate import tier_b_component
    from scoring.hsc import donor_count_sensitivity, leave_one_donor_out, pilot_decision

    C = K.load()
    ip = repo / "data" / "interim" / "phase1b"

    # ---- 0. refuse to proceed on an unverified join --------------------------------------
    jc = pd.read_csv(ip / "atlas_join_check.tsv", sep="\t")
    assert jc.colnames_identical_to_meta_rownames.astype(str).str.upper().eq("TRUE").all(), \
        "atlas counts/metadata join was not verified; refusing to build evidence"
    print("join check: counts columns identical to meta.data rownames for "
          f"{', '.join(jc.assay)} -- OK")

    feats = pd.read_csv(ip / "atlas_features.tsv", sep="\t")
    feats["measured"] = feats.measured.astype(str).str.upper().eq("TRUE")
    measured_rna = set(feats.loc[(feats.assay == "RNA") & feats.measured, "gene"])
    measured_adt = set(feats.loc[(feats.assay == "ADT") & feats.measured, "gene"])
    cand = pd.read_csv(ip / "candidate_universe.tsv", sep="\t", comment="#")
    genes = sorted(cand.loc[cand.candidate.astype(str).isin(["True", "true"]), "gene"])
    print(f"candidates {len(genes):,} | measured in atlas RNA {len(measured_rna):,} | "
          f"measured in atlas ADT {len(measured_adt):,}")
    print(f"  -> pilot evidence tier for this source: "
          f"{'rna_only' if not measured_adt else 'rna+adt'}")

    ev = pd.read_csv(ip / "atlas_evidence.tsv", sep="\t")
    print(f"export rows {len(ev):,} | compartments {sorted(ev.compartment.unique())}")

    # ---- 1. donor-level rows, strata preserved and combined ------------------------------
    by_person = (ev.groupby(["gene", "compartment", "donor"], as_index=False)
                   .agg(n_cells=("n_cells", "sum"), n_detected=("n_detected", "sum"),
                        strata=("enrichment", lambda s: ";".join(sorted(set(s))))))
    by_person["detection_fraction"] = by_person.n_detected / by_person.n_cells
    by_person["assay"] = "cite_seq_rna"
    by_person["source"] = "pediatric_atlas"
    ev.to_csv(out / "marrow_donor_evidence_by_stratum.tsv", sep="\t", index=False)
    by_person.to_csv(out / "marrow_donor_evidence.tsv", sep="\t", index=False)
    print(f"donor-level rows: {len(by_person):,} (strata combined per person) -> "
          f"marrow_donor_evidence.tsv")

    # ---- 2. compartment states + the HSC pilot decision ---------------------------------
    comp_rows, hsc_rows, stab_rows = [], [], []
    for comp, g_comp in by_person.groupby("compartment"):
        spec = C.compartment(comp)
        floor = C.floor_for(comp)
        for gene in genes:
            g = g_comp[g_comp.gene == gene]
            units = [Unit(gene=gene, compartment=comp, source="pediatric_atlas",
                          assay="cite_seq_rna", person=r.donor, n_cells=int(r.n_cells),
                          n_detected=int(r.n_detected),
                          gene_measured=gene in measured_rna)
                     for r in g.itertuples()]
            if gene not in measured_rna and not units:
                # no row at all AND not in the feature space: unmeasured, not zero
                units = [Unit(gene=gene, compartment=comp, source="pediatric_atlas",
                              assay="cite_seq_rna", person="NA", n_cells=0, n_detected=0,
                              gene_measured=False)]
            a = assay_evidence(units, C, gene=gene, compartment=comp, source="pediatric_atlas",
                               assay="cite_seq_rna", floor=floor)
            ce = compartment_evidence([a], C, gene=gene, compartment=comp,
                                      source="pediatric_atlas")
            row = dict(gene=gene, compartment=comp, source="pediatric_atlas", state=ce.state,
                       role=ce.role, tier=spec["tier"], organ=spec["organ"],
                       expression_state=a.state, n_qualified_persons=a.n_qualified,
                       floor_applied=floor, floor_default=C.floor_default_for(comp),
                       floor_status=C.floor_status_for(comp),
                       n_positive_units=a.n_positive_units,
                       single_unit_positive=a.single_unit_positive, adequacy=a.adequacy,
                       max_detection_fraction=a.max_detection_fraction,
                       positive_persons=";".join(a.positive_persons),
                       protein_evidence="rna_only", reason=ce.reason)
            if spec["tier"] == "B":
                tb = tier_b_component(ce)
                row.update(tier_b_label=tb.label, tier_b_value=tb.value,
                           growth_plate_coverage=tb.growth_plate_coverage)
            comp_rows.append(row)

            if comp == "marrow_HSC":
                d = pilot_decision(C, gene=gene, atlas_state=ce.state, adt_state=None,
                                   adt_qualified=False)
                hsc_rows.append(dict(gene=gene, hsc_decision=d.decision,
                                     atlas_state=ce.state, floor_applied=d.floor_applied,
                                     floor_default=d.floor_default,
                                     decision_status=d.status, adt_note=d.adt_note,
                                     n_qualified_persons=a.n_qualified,
                                     n_positive_units=a.n_positive_units))
                if a.state == "above_threshold" or a.n_qualified >= 5:
                    l = leave_one_donor_out(units, C, gene=gene, compartment=comp,
                                            source="pediatric_atlas", assay="cite_seq_rna")
                    s = donor_count_sensitivity(units, C, gene=gene, compartment=comp,
                                                source="pediatric_atlas",
                                                assay="cite_seq_rna", n_min=5)
                    stab_rows.append(dict(
                        gene=gene, loo_label=l.label, floor_applied_in_loo=l.floor_applied,
                        states_without_each_donor=";".join(f"{k}={v}" for k, v in
                                                           sorted(l.states.items())),
                        **{f"frac_above_at_n{n}": v for n, v in s.fractions.items()},
                        coverage_limited=s.coverage_limited))

    comp_df = pd.DataFrame(comp_rows)
    comp_df.to_csv(out / "marrow_compartment_evidence.tsv", sep="\t", index=False)
    pd.DataFrame(hsc_rows).to_csv(out / "marrow_hsc_decisions.tsv", sep="\t", index=False)
    pd.DataFrame(stab_rows).to_csv(out / "marrow_hsc_stability.tsv", sep="\t", index=False)
    print(f"compartment-level rows: {len(comp_df):,} -> marrow_compartment_evidence.tsv")
    print("\nstate counts per compartment:")
    print(comp_df.pivot_table(index="compartment", columns="state", values="gene",
                              aggfunc="count", fill_value=0).to_string())
    hd = pd.DataFrame(hsc_rows)
    print("\nHSC pilot decisions (all provisional_pilot_hsc_bound):")
    print(hd.hsc_decision.value_counts().to_string())
    print(f"\nHSC stability rows: {len(stab_rows):,} -> marrow_hsc_stability.tsv")
    if stab_rows:
        print(pd.DataFrame(stab_rows).loo_label.value_counts().to_string())
    tb = comp_df[comp_df.tier == "B"]
    if len(tb):
        print("\nTier B (bone_MSC) component labels:")
        print(tb.tier_b_label.value_counts().to_string())


if __name__ == "__main__":
    main()
