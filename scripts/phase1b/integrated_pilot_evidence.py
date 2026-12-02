#!/usr/bin/env python3
"""Item 10: the complete integrated pilot evidence table, one row per surfaceome candidate.

    python3 -I integrated_pilot_evidence.py <repo> <out_dir>

EXACTLY 2,801 rows -- the surfaceome candidate universe, asserted. The GD2 proxy enzymes and
the benchmark / stromal-control / liability-control genes that are not surfaceome members get
their OWN file and are never merged into the candidate table or ranked against it.

Every state distinction the owner asked for is a separate, explicit value rather than an
absence:

  tumour feature availability   unmeasured_absent_from_reference | measured_by_assay
  tumour observed expression    measured_undetected | measured_detected_below_threshold |
                                meets_detection_threshold_in_at_least_one_patient |
                                unmeasured_absent_from_reference
  evaluable patients            the actual count, and which patients were non-evaluable
  protein evidence              rna_only | measured_ADT_unqualified | ... (never "negative")
  extracellular topology        unavailable_uniprot_topology_not_ingested (NOT a failure)
  Tier B bone                   the compartment state and its adequacy, with an explicit
                                `is_qualified_negative` flag that is False throughout
  HSC                           provisional pilot clearance, distinct from production clearance

No composite score and no ranking is computed: no eligibility definition or weighting has been
approved, and the candidate set that would be ranked is empty.
"""
import sys
from pathlib import Path

import pandas as pd


def main() -> None:
    repo, out = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
    sys.path.insert(0, str(repo / "src"))
    from scoring import contract as K
    from scoring.benchmarks import control_genes, gd2_proxy_genes

    C = K.load()
    tau = C.tumor_detect_fraction
    cand = pd.read_csv(out / "candidate_universe.tsv", sep="\t", comment="#")
    surf = cand[cand.candidate.astype(str).isin(["True", "true"])].copy()
    assert len(surf) == 2801, f"expected 2,801 surfaceome candidates, got {len(surf)}"

    dec = pd.read_csv(out / "liability_candidate_decisions.tsv", sep="\t").set_index("gene")
    prot = pd.read_csv(out / "candidate_protein_evidence.tsv", sep="\t").set_index("gene")
    rec = pd.read_csv(out / "candidate_denominator_reconciliation.tsv",
                      sep="\t").set_index("gene")
    ff = pd.read_csv(out / "tumor_full_feature_gene_summary.tsv", sep="\t").set_index("gene")
    gs = pd.read_csv(out / "tumor_gene_summary.tsv", sep="\t").set_index("gene")
    marrow = pd.read_csv(out / "marrow_compartment_evidence.tsv", sep="\t")
    bone = marrow[marrow.compartment == "bone_MSC"].set_index("gene")
    hsc = marrow[marrow.compartment == "marrow_HSC"].set_index("gene")
    gtex = pd.read_csv(out / "gtex_organ_evidence.tsv", sep="\t")
    bulk21 = pd.read_csv(out / "gse21257_bulk_expression.tsv", sep="\t").set_index("gene")
    lb = pd.read_csv(out / "localization_bounds.tsv", sep="\t").set_index("gene")
    ev = pd.read_csv(out / "malignancy_evaluability.tsv", sep="\t")
    nonevaluable = ";".join(ev.loc[~ev.evaluable, "patient"].astype(str)) or "none"
    n_eval_total = int(ev.evaluable.sum())

    gcol = "max_median_tpm" if "max_median_tpm" in gtex.columns else None
    if gcol is None:
        gcol = next((c for c in gtex.columns if "tpm" in c.lower()), None)
    gmax = (gtex.groupby("gene")[gcol].max() if gcol else pd.Series(dtype=float))

    base = surf.set_index("gene")
    rows = []
    for g in base.index:
        u = base.loc[g]
        d = dec.loc[g] if g in dec.index else None
        p = prot.loc[g] if g in prot.index else None
        r = rec.loc[g] if g in rec.index else None
        f = ff.loc[g] if g in ff.index else None
        s = gs.loc[g] if g in gs.index else None
        b = bone.loc[g] if g in bone.index else None
        h = hsc.loc[g] if g in hsc.index else None
        k = bulk21.loc[g] if g in bulk21.index else None
        l = lb.loc[g] if g in lb.index else None
        rows.append(dict(
            gene=g,
            ensembl_gene_id=u.ensembl_gene_id,
            uniprot=u.uniprot, n_surfaceome_proteins=int(u.n_proteins),
            ambiguous_mapping=bool(u.ambiguous_mapping),
            symbol_shared_by_multiple_proteins=bool(u.symbol_shared_by_multiple_proteins),
            is_benchmark=bool(u.benchmark), is_stromal_control=bool(u.control_stromal),
            is_liability_control=bool(u.control_liability),
            # ---- Tier A gate
            liability_decision=(d.decision if d is not None else None),
            n_triggering_compartments=(int(d.n_triggering) if d is not None else None),
            triggering_compartments=(d.triggering_compartments if d is not None else None),
            triggering_organs=(d.triggering_organs if d is not None else None),
            blocking_compartments=(d.blocking_compartments if d is not None else None),
            blocking_organs=(d.blocking_organs if d is not None else None),
            gate_notes=(d.notes if d is not None else None),
            max_gtex_organ_median_tpm=(round(float(gmax[g]), 4) if g in gmax.index
                                       and pd.notna(gmax.get(g)) else None),
            in_census_extract=bool(u.in_census_extract),
            census_max_qualified_persons=(int(u.census_max_qualified_persons)
                                          if pd.notna(u.census_max_qualified_persons) else None),
            # ---- HSC, provisional vs production
            hsc_decision=(d.hsc_decision if d is not None else None),
            hsc_status="provisional_pilot_nine_donor_bound_not_production_clearance",
            hsc_qualified_donors=(int(h.n_qualified_persons) if h is not None and
                                  pd.notna(h.n_qualified_persons) else None),
            # ---- Tier B bone, merged as it stands
            tier_b_bone_MSC_state=(b.state if b is not None else "unmeasured"),
            tier_b_bone_MSC_adequacy=(b.adequacy if b is not None else None),
            tier_b_bone_MSC_qualified_donors=(int(b.n_qualified_persons) if b is not None and
                                              pd.notna(b.n_qualified_persons) else None),
            tier_b_bone_MSC_max_detection_fraction=(round(float(b.max_detection_fraction), 5)
                                                    if b is not None and
                                                    pd.notna(b.max_detection_fraction) else None),
            tier_b_bone_MSC_is_qualified_negative=False,
            tier_b_osteoblast=(d.tier_b_osteoblast if d is not None
                               else "not_assessed_no_accepted_assay"),
            growth_plate_coverage="none",
            # ---- tumour: availability separate from expression
            tumour_feature_availability=(r.feature_availability if r is not None
                                         else "unmeasured_absent_from_reference"),
            tumour_preprocessing_filter_status=(r.preprocessing_filter_status
                                                if r is not None else None),
            tumour_observed_state=(f.feature_status if f is not None
                                   else "unmeasured_absent_from_reference"),
            tumour_n_evaluable_patients=(int(f.n_evaluable_patients) if f is not None else 0),
            tumour_nonevaluable_patients=nonevaluable,
            tumour_n_patients_meeting_threshold=(int(f.n_patients_meeting_threshold)
                                                 if f is not None else 0),
            tumour_median_malignant_detection_fraction=(f.median_detection_fraction
                                                        if f is not None else None),
            tumour_max_patient_detection_fraction=(f.max_patient_detection_fraction
                                                   if f is not None else None),
            tumour_total_malignant_umis=(f.total_malignant_umis if f is not None else None),
            tumour_signal=(f.tumor_signal if f is not None else "unmeasured_in_cohort"),
            tumour_localization=(f.localization if f is not None else "not_assessable"),
            tumour_nonmalignant_detection_fraction=(f.nonmalignant_detection_fraction
                                                    if f is not None else None),
            tumour_indeterminate_detection_fraction=(f.indeterminate_detection_fraction
                                                     if f is not None else None),
            # preserved primary (filtered-matrix) result
            primary_filtered_matrix_tumour_signal=(s.tumor_signal if s is not None
                                                   else "unmeasured_in_cohort"),
            primary_filtered_matrix_localization=(s.localization if s is not None
                                                  else "not_assessable"),
            localization_scenario_as_nonmalignant=(l.bound_stromal_localization
                                                   if l is not None else None),
            localization_scenario_as_malignant=(l.bound_malignant_localization
                                                if l is not None else None),
            enrichment_ratio_primary=(l.enrichment_ratio_primary if l is not None else None),
            enrichment_ratio_scenario_as_nonmalignant=(
                l.enrichment_ratio_scenario_as_nonmalignant if l is not None else None),
            # ---- bulk, a separate estimand
            gse21257_bulk_state=(k.bulk_state if k is not None else "unmapped_on_gpl10295"),
            gse21257_n_samples=(int(k.n_samples) if k is not None and
                                pd.notna(k.n_samples) else 0),
            gse21257_prevalence=(k.prevalence if k is not None else None),
            gse21257_majority_detected=(bool(k.majority_detected) if k is not None and
                                        pd.notna(k.majority_detected) else None),
            # ---- protein / topology: unavailable, never negative
            protein_evidence=(p.protein_evidence if p is not None else "rna_only"),
            on_any_adt_panel=(bool(p.on_any_adt_panel) if p is not None else False),
            adt_qualified=(bool(p.adt_qualified) if p is not None else False),
            adt_qc=(p.adt_qc if p is not None else "not_on_panel"),
            extracellular_topology="unavailable_uniprot_topology_not_ingested",
            extracellular_topology_is_biological_failure=False,
        ))
    T = pd.DataFrame(rows)
    assert len(T) == 2801, len(T)
    T.to_csv(out / "integrated_pilot_candidate_evidence.tsv.gz", sep="\t", index=False)
    T.to_parquet(out / "integrated_pilot_candidate_evidence.parquet", index=False)

    # ---- separate records for proxies and non-surfaceome controls ------------------------
    ctl = control_genes(C)
    # GD2 proxies are NOT surfaceome members and have no row in the candidate table. The
    # benchmarks and controls ARE candidates, so they already have one; they are repeated here
    # as separate control records so the control set can be read on its own, and the
    # `in_surfaceome_candidate_table` flag says which of the two situations each gene is in.
    extra = sorted(set(gd2_proxy_genes(C)) | set(ctl["stromal_signal"])
                   | set(ctl["normal_tissue_liability"])
                   | {bb["gene"] for bb in C.benchmarks["benchmarks"]})
    erows = []
    for g in extra:
        f = ff.loc[g] if g in ff.index else None
        k = bulk21.loc[g] if g in bulk21.index else None
        l = lb.loc[g] if g in lb.index else None
        erows.append(dict(
            gene=g,
            record_type=("gd2_proxy_enzyme" if g in set(gd2_proxy_genes(C))
                         else "benchmark_or_control"),
            in_surfaceome_candidate_table=g in set(T.gene),
            never_ranked_against_protein_candidates=g in set(gd2_proxy_genes(C)),
            liability_decision=(dec.loc[g, "decision"] if g in dec.index else None),
            is_stromal_control=g in set(ctl["stromal_signal"]),
            is_liability_control=g in set(ctl["normal_tissue_liability"]),
            is_benchmark=g in {bb["gene"] for bb in C.benchmarks["benchmarks"]},
            tumour_observed_state=(f.feature_status if f is not None else None),
            tumour_signal=(f.tumor_signal if f is not None else None),
            tumour_localization=(f.localization if f is not None else None),
            tumour_median_malignant_detection_fraction=(f.median_detection_fraction
                                                        if f is not None else None),
            enrichment_ratio_primary=(l.enrichment_ratio_primary if l is not None else None),
            gse21257_prevalence=(k.prevalence if k is not None else None),
            note=("synthesis enzyme, NOT the GD2 antigen: enzyme transcript level does not "
                  "establish surface ganglioside density"
                  if g in set(gd2_proxy_genes(C)) else "control gene")))
    E = pd.DataFrame(erows)
    E.to_csv(out / "integrated_pilot_proxy_and_control_evidence.tsv", sep="\t", index=False)

    # ---- coverage census over every distinction -----------------------------------------
    cen = []
    for col in ("liability_decision", "tumour_feature_availability",
                "tumour_preprocessing_filter_status", "tumour_observed_state",
                "tumour_signal", "tumour_localization", "protein_evidence", "adt_qc",
                "tier_b_bone_MSC_state", "tier_b_bone_MSC_adequacy", "hsc_decision",
                "gse21257_bulk_state", "extracellular_topology"):
        vc = T[col].astype(str).value_counts(dropna=False)
        for k2, v in vc.items():
            cen.append(dict(field=col, value=k2, n_candidates=int(v),
                            pct_of_2801=round(100 * v / len(T), 2)))
    cendf = pd.DataFrame(cen)
    cendf.to_csv(out / "integrated_pilot_coverage_census.tsv", sep="\t", index=False)

    print(f"== integrated pilot candidate evidence: {len(T):,} rows x {T.shape[1]} fields ==")
    for col in ("liability_decision", "tumour_feature_availability", "tumour_observed_state",
                "tumour_signal", "tumour_localization", "protein_evidence",
                "tier_b_bone_MSC_state", "hsc_decision", "gse21257_bulk_state"):
        print(f"\n  {col}:")
        for k2, v in T[col].astype(str).value_counts().items():
            print(f"    {k2:<52} {v:>6,}  {100 * v / len(T):>5.1f}%")
    print(f"\n  evaluable patients in the tumour cohort: {n_eval_total} of {len(ev)}; "
          f"non-evaluable: {nonevaluable}")
    print(f"\n  extracellular topology: UNAVAILABLE for all {len(T):,} candidates, and NOT "
          f"counted as a\n  biological failure "
          f"(extracellular_topology_is_biological_failure = False throughout)")
    print(f"\n  Tier B bone_MSC is a qualified negative for "
          f"{int(T.tier_b_bone_MSC_is_qualified_negative.sum())} of {len(T):,} candidates")
    print(f"\n== separate proxy / control records: {len(E)} genes ==")
    print(E[["gene", "record_type", "in_surfaceome_candidate_table", "liability_decision",
             "tumour_observed_state", "tumour_signal", "tumour_localization",
             "enrichment_ratio_primary", "gse21257_prevalence"]].to_string(index=False))
    print(f"\nwrote {out / 'integrated_pilot_candidate_evidence.tsv.gz'}, "
          f"{out / 'integrated_pilot_candidate_evidence.parquet'}, "
          f"{out / 'integrated_pilot_proxy_and_control_evidence.tsv'} and "
          f"{out / 'integrated_pilot_coverage_census.tsv'}")
    print("\nNo composite score and no ranking: no eligibility definition or weighting is "
          "approved,\nand the set that would be ranked is empty.")


if __name__ == "__main__":
    main()
