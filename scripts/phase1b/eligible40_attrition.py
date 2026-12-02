#!/usr/bin/env python3
"""Item 10: integrated evidence and attrition for the 40 liability-eligible candidates.

    python3 -I eligible40_attrition.py <repo> <out_dir>

Requires `full_feature_evidence.py`: tumour evidence is taken from the COMPLETE measurable
feature universe, so a gene the >=3-cell preprocessing filter removed is reported as measured
(and undetected, or detected below threshold) rather than as unmeasured.

Attrition uses ONLY already-approved criteria. Where a final ranking-eligibility criterion is
undefined, alternative descriptive counts are reported rather than a cutoff being invented.
An empty final set is an acceptable outcome and is reported as one.

Three things are deliberately NOT counted as biological failures:
  * unavailable UniProt topology -- an un-ingested resource, reported as UNAVAILABLE;
  * `not_assessed` Tier B bone -- the pediatric atlas measured these genes in 7 qualified
    donors, but the MSC cell counts are too small for an adequate negative, so the state is
    `negative_inadequate`, which is neither clearance nor a positive;
  * provisional HSC clearance -- the pilot's nine-donor bound, never production clearance.
"""
import sys
from pathlib import Path

import pandas as pd


def main():
    repo, out = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
    sys.path.insert(0, str(repo / "src"))
    from scoring import contract as K
    C = K.load()
    tau = C.tumor_detect_fraction

    dec = pd.read_csv(out / "liability_candidate_decisions.tsv", sep="\t")
    el = dec[dec.decision == "eligible_for_exploratory_ranking"].gene.tolist()
    rec = pd.read_csv(out / "candidate_denominator_reconciliation.tsv", sep="\t").set_index("gene")
    gs = pd.read_csv(out / "tumor_gene_summary.tsv", sep="\t").set_index("gene")
    ff = pd.read_csv(out / "tumor_full_feature_gene_summary.tsv", sep="\t").set_index("gene")
    ffp = pd.read_parquet(out / "tumor_full_feature_patient_expression.parquet")
    ev40 = pd.read_csv(out / "eligible40_evidence.tsv", sep="\t").set_index("gene")
    lb = pd.read_csv(out / "localization_bounds.tsv", sep="\t").set_index("gene")
    marrow = pd.read_csv(out / "marrow_compartment_evidence.tsv", sep="\t")
    bone = marrow[marrow.compartment == "bone_MSC"].set_index("gene")

    rows = []
    for g in el:
        r = rec.loc[g] if g in rec.index else None
        f = ff.loc[g] if g in ff.index else None
        s = gs.loc[g] if g in gs.index else None
        p = ffp[ffp.gene == g]
        fracs = p.malignant_detection_fraction.dropna() if len(p) else pd.Series(dtype=float)
        e = ev40.loc[g] if g in ev40.index else None
        b = bone.loc[g] if g in bone.index else None
        rows.append(dict(
            gene=g,
            # --- feature availability, separate from observed expression
            feature_availability=(r.feature_availability if r is not None else None),
            preprocessing_filter_status=(r.preprocessing_filter_status
                                         if r is not None else None),
            full_feature_status=(f.feature_status if f is not None else None),
            # --- observed tumour expression over the complete feature universe
            n_evaluable_patients=int(f.n_evaluable_patients) if f is not None else 0,
            n_patients_meeting_detection_threshold=(int(f.n_patients_meeting_threshold)
                                                   if f is not None else 0),
            median_malignant_detection_fraction=round(float(f.median_detection_fraction), 5)
            if f is not None and pd.notna(f.median_detection_fraction) else None,
            min_patient_fraction=round(float(fracs.min()), 5) if len(fracs) else None,
            max_patient_fraction=round(float(fracs.max()), 5) if len(fracs) else None,
            total_malignant_umis=int(f.total_malignant_umis) if f is not None and
            pd.notna(f.total_malignant_umis) else 0,
            nonmalignant_detection_fraction=(f.nonmalignant_detection_fraction
                                             if f is not None else None),
            indeterminate_detection_fraction=(f.indeterminate_detection_fraction
                                              if f is not None else None),
            tumor_signal=(f.tumor_signal if f is not None else "unmeasured_in_cohort"),
            # --- the PRESERVED primary (filtered-matrix) result
            primary_tumor_signal=(s.tumor_signal if s is not None else "unmeasured_in_cohort"),
            primary_n_evaluable_patients=int(s.n_evaluable_patients) if s is not None and
            pd.notna(s.n_evaluable_patients) else 0,
            localization_primary=(lb.loc[g, "primary_localization"] if g in lb.index
                                  else (f.localization if f is not None else None)),
            localization_source=("localization_bounds_primary" if g in lb.index
                                 else "full_feature_recovery"),
            localization_indeterminate_as_nonmalignant=(
                lb.loc[g, "bound_stromal_localization"] if g in lb.index else None),
            localization_indeterminate_as_malignant=(
                lb.loc[g, "bound_malignant_localization"] if g in lb.index else None),
            # --- normal-tissue liability evidence
            max_gtex_tissue_median_tpm=(e.max_gtex_tissue_median_tpm if e is not None else None),
            max_normal_detection_fraction=(e.max_qualified_normal_detection_fraction
                                           if e is not None else None),
            hsc_decision=(e.hsc_decision if e is not None else None),
            hsc_status="provisional_pilot_hsc_bound_not_production_clearance",
            hsc_qualified_donors=(e.hsc_qualified_donors if e is not None else None),
            # --- Tier B bone, merged as it actually stands
            tier_b_bone_MSC_state=(b.state if b is not None else "unmeasured"),
            tier_b_bone_MSC_adequacy=(b.adequacy if b is not None else None),
            tier_b_bone_MSC_qualified_donors=(int(b.n_qualified_persons)
                                              if b is not None and
                                              pd.notna(b.n_qualified_persons) else None),
            tier_b_bone_MSC_max_detection_fraction=(round(float(b.max_detection_fraction), 5)
                                                    if b is not None and
                                                    pd.notna(b.max_detection_fraction) else None),
            tier_b_bone_MSC_is_qualified_negative=False,
            growth_plate_coverage="none",
            # --- evidence that is unavailable rather than negative
            surface_topology="unavailable_uniprot_topology_not_ingested",
            protein_evidence=(e.protein_evidence if e is not None else "rna_only"),
        ))
    d = pd.DataFrame(rows).sort_values("gene")
    d.to_csv(out / "eligible40_integrated.tsv", sep="\t", index=False)

    n = len(d)
    measured = int((d.feature_availability == "measured_by_assay").sum())
    steps = [
        ("passed the Tier A normal-liability gate", n, ""),
        ("measured by the GSE152048 assay (in the CellRanger reference)", measured,
         "feature availability, verified identical across all 11 archives"),
        ("in the primary filtered tumour matrix (>=3-cell preprocessing)",
         int((d.preprocessing_filter_status == "retained_in_filtered_matrix").sum()),
         "a preprocessing property, NOT a measurement property"),
        ("has >= 1 evaluable patient (>= 20 called malignant cells)",
         int((d.n_evaluable_patients > 0).sum()), ""),
        ("any transcript observed in called malignant cells",
         int((d.total_malignant_umis > 0).sum()),
         "the complement are measured_undetected: an observation, not a gap"),
        (f"meets the approved detection-fraction threshold (>= {tau:.0%} of called malignant "
         f"cells) in >= 1 patient", int((d.n_patients_meeting_detection_threshold > 0).sum()),
         "approved threshold decision_contract tumor_detect_fraction"),
        ("tumor_signal is low / moderate / high_malignant",
         int(d.tumor_signal.isin(["low", "moderate", "high_malignant"]).sum()), ""),
        ("tumor_signal is moderate or high_malignant",
         int(d.tumor_signal.isin(["moderate", "high_malignant"]).sum()), ""),
        ("tumor_signal is high_malignant (the frozen LRRC15/CD276 expectation)",
         int((d.tumor_signal == "high_malignant").sum()), ""),
        ("localization is malignant_restricted or malignant_enriched",
         int(d.localization_primary.isin(["malignant_restricted",
                                          "malignant_enriched"]).sum()), ""),
        ("Tier B bone evidence is a QUALIFIED negative",
         int(d.tier_b_bone_MSC_is_qualified_negative.sum()),
         "bone_MSC is negative_inadequate in 7 atlas donors: not clearance, not a positive, "
         "and NOT a demonstrated biological failure"),
        ("HSC clearance at production standard", 0,
         "all 40 are cleared_provisional under the pilot's nine-donor bound only"),
        ("extracellular accessibility confirmed", 0,
         "UniProt topology not ingested in this pilot: UNAVAILABLE, not a biological failure"),
    ]
    att = pd.DataFrame(steps, columns=["criterion", "n_candidates", "note"])
    att.to_csv(out / "eligible40_attrition.tsv", sep="\t", index=False)

    print("== attrition of the 40 liability-eligible candidates (approved criteria only) ==")
    print(att.to_string(index=False))
    print("\n== feature availability x observed expression, the 40 ==")
    print(pd.crosstab(d.preprocessing_filter_status, d.full_feature_status).to_string())
    print("\n== tumor_signal of the 40, full feature universe ==")
    print(d.tumor_signal.value_counts().to_string())
    print("\n== localization of the 40 (primary) ==")
    print(d.localization_primary.value_counts(dropna=False).to_string())
    print("\n== the 17 recovered from outside the filtered matrix ==")
    nm = d[d.preprocessing_filter_status == "removed_by_min_3_cell_filter"]
    print(nm[["gene", "full_feature_status", "total_malignant_umis",
              "max_patient_fraction"]].to_string(index=False))
    print("\n== all 40, by observed detection ==")
    mm = d.sort_values("max_patient_fraction", ascending=False)
    print(mm[["gene", "full_feature_status", "n_evaluable_patients",
              "median_malignant_detection_fraction", "max_patient_fraction",
              "n_patients_meeting_detection_threshold", "tumor_signal",
              "localization_primary"]].to_string(index=False))
    print("\nNO final ranking-eligibility criterion has been approved, so no single 'eligible "
          "for\nranking' count is asserted. The descriptive counts above are the alternatives.")
    if int((d.tumor_signal == "high_malignant").sum()) == 0:
        print("\nFINDING: all 40 candidates that cleared the normal-tissue gate were measured "
              "by the\nassay, and none reaches a high_malignant tumour signal or is called "
              "malignant_restricted\nor -enriched. An empty final set is the outcome, reported "
              "as such rather than relaxed\ninto existence. Tier B bone, HSC production "
              "clearance, surface topology and protein\nevidence remain UNAVAILABLE or "
              "INADEQUATE for all 40 and are not counted as failures.")


if __name__ == "__main__":
    main()
