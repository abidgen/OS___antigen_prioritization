#!/usr/bin/env python3
"""Item 2: reconcile the candidate denominator across every stage of the pilot.

    python3 -I denominator_reconciliation.py <repo> <out_dir>

Requires `full_feature_evidence.py` to have run: the corrected semantics below come from it.

The arithmetic that needed explaining: the normal-tissue liability analysis has 2,801
surfaceome candidates, while the tumour threshold summary reported 2,237 genes.

    2,801  surfaceome candidates (the liability and census denominator)
   +    2  GD2 proxy enzymes (B4GALNT1, ST8SIA1 -- NOT surfaceome members, analysed separately
           and never ranked against protein candidates)
   =2,803  genes requested from the tumour matrix
   -  566  absent from the FILTERED tumour matrix
   =2,237  genes in the filtered matrix (2,235 surfaceome candidates + the 2 proxies)

CORRECTED SEMANTICS (owner review, 2026-11-27). The 566 are not one thing, and only one of
the two groups is unmeasured:

    114  absent from the CellRanger reference  -> UNMEASURED. Never measurable in this cohort.
    452  present in the 32,832-symbol feature universe, removed by
         `sc.pp.filter_genes(min_cells=3)` on the merged object -> MEASURED. A computational
         preprocessing step, not an assay limitation.

Gene measurement availability and observed expression are therefore recorded as separate
fields. Evidence for all 452 is recovered in `full_feature_evidence.py` from the per-patient
QC caches, which hold the complete feature space for exactly the retained cells; a gene with
no transcript in qualifying malignant cells is `measured_undetected`, which is an observation.
Feature availability was verified to be identical across all 11 patient archives, so it is a
cohort-level property here and not a per-patient one.

A gene absent from the reference still carries MISSING tumour evidence, never zero expression.
"""
import io
import sys
import tarfile
from pathlib import Path

import pandas as pd


def main() -> None:
    repo = Path(sys.argv[1]).resolve()
    out = Path(sys.argv[2])
    sys.path.insert(0, str(repo / "src"))
    import anndata as ad
    from scoring import contract as K
    from scoring.benchmarks import control_genes, gd2_proxy_genes

    C = K.load()
    cand = pd.read_csv(out / "candidate_universe.tsv", sep="\t", comment="#")
    surf = cand[cand.candidate.astype(str).isin(["True", "true"])].copy()

    # the complete CellRanger feature space, before any filtering
    tar = sorted((repo / "data/raw/GSE152048").glob("GSE152048_BC2.matrix.tar.gz"))[0]
    with tarfile.open(tar) as tf:
        fname = [m for m in tf.getnames() if Path(m).name == "features.tsv.gz"
                 and not Path(m).name.startswith("._")][0]
        feats = pd.read_csv(io.BytesIO(tf.extractfile(fname).read()), sep="\t", header=None,
                            compression="gzip")
    raw_features = set(feats[1].astype(str))
    print(f"CellRanger feature space: {len(feats):,} rows, {len(raw_features):,} unique symbols")
    avail_f = out / "tumor_feature_availability_per_patient.tsv"
    if avail_f.exists():
        av = pd.read_csv(avail_f, sep="\t")
        print(f"verified identical across all {len(av)} patient archives: "
              f"{bool(av.identical_to_BC10.all())}")

    adata = ad.read_h5ad(out / "tumor_classified.h5ad", backed="r")
    retained = set(adata.var_names)
    ev = pd.read_csv(out / "malignancy_evaluability.tsv", sep="\t")
    n_eval_patients = int(ev.evaluable.sum())
    print(f"filtered tumour matrix (>=3-cell filter): {len(retained):,} genes")

    gs = pd.read_csv(out / "tumor_gene_summary.tsv", sep="\t").set_index("gene")
    ff = pd.read_csv(out / "tumor_full_feature_gene_summary.tsv", sep="\t").set_index("gene")
    proxy = set(gd2_proxy_genes(C))
    ctl = control_genes(C)

    rows = []
    for g in sorted(set(surf.gene) | proxy):
        in_surf = g in set(surf.gene)
        r = surf[surf.gene == g]
        in_raw = g in raw_features
        in_matrix = g in retained
        if not in_raw:
            avail = "unmeasured_absent_from_reference"
            filt = "absent_from_cellranger_reference"
            status = "unmeasured_in_cohort"
        else:
            avail = "measured_by_assay"
            filt = ("retained_in_filtered_matrix" if in_matrix
                    else "removed_by_min_3_cell_filter")
            status = ("evaluable_in_filtered_matrix" if in_matrix
                      else "evaluable_from_full_feature_recovery")
        f = ff.loc[g] if g in ff.index else None
        rows.append(dict(
            gene=g,
            in_surfaceome_candidate_universe=in_surf,
            is_gd2_proxy=g in proxy,
            is_benchmark=g in {b["gene"] for b in C.benchmarks["benchmarks"]},
            is_stromal_control=g in set(ctl["stromal_signal"]),
            is_liability_control=g in set(ctl["normal_tissue_liability"]),
            ensembl_gene_id=(r.ensembl_gene_id.iloc[0] if len(r) else ""),
            n_surfaceome_proteins=(int(r.n_proteins.iloc[0]) if len(r) else 0),
            ambiguous_mapping=(bool(r.ambiguous_mapping.iloc[0]) if len(r) else False),
            symbol_shared_by_multiple_proteins=(
                bool(r.symbol_shared_by_multiple_proteins.iloc[0]) if len(r) else False),
            in_cellranger_reference=in_raw,
            in_filtered_tumour_matrix=in_matrix,
            in_census_extract=(bool(r.in_census_extract.iloc[0]) if len(r) else False),
            feature_availability=avail,
            preprocessing_filter_status=filt,
            tumour_assessment_status=status,
            # observed expression, from the complete measurable feature universe
            full_feature_status=(f.feature_status if f is not None
                                 else "unmeasured_absent_from_reference"),
            n_patients_meeting_threshold=(int(f.n_patients_meeting_threshold)
                                         if f is not None else 0),
            max_patient_detection_fraction=(f.max_patient_detection_fraction
                                            if f is not None else None),
            total_malignant_umis=(f.total_malignant_umis if f is not None else None),
            full_feature_tumor_signal=(f.tumor_signal if f is not None
                                       else "unmeasured_in_cohort"),
            full_feature_localization=(f.localization if f is not None else "not_assessable"),
            # the PRESERVED primary (filtered-matrix) result
            primary_n_evaluable_patients=(int(gs.loc[g, "n_evaluable_patients"])
                                          if g in gs.index and pd.notna(
                                              gs.loc[g, "n_evaluable_patients"]) else 0),
            primary_tumor_signal=(gs.loc[g, "tumor_signal"] if g in gs.index else None),
            primary_localization=(gs.loc[g, "localization"] if g in gs.index else None)))
    rec = pd.DataFrame(rows)
    rec.to_csv(out / "candidate_denominator_reconciliation.tsv", sep="\t", index=False)

    n_surf = int(rec.in_surfaceome_candidate_universe.sum())
    n_proxy = int(rec.is_gd2_proxy.sum())
    n_filt = int(rec.in_filtered_tumour_matrix.sum())
    n_unmeas = int((rec.feature_availability == "unmeasured_absent_from_reference").sum())
    n_recov = int((rec.preprocessing_filter_status == "removed_by_min_3_cell_filter").sum())
    print("\n== denominator reconciliation ==")
    print(f"  surfaceome candidate universe           {n_surf:>6,}   <- liability/census denominator")
    print(f"+ GD2 proxy enzymes (not surfaceome)      {n_proxy:>6,}")
    print(f"= genes requested from the tumour matrix  {n_surf + n_proxy:>6,}")
    print(f"- absent from the FILTERED matrix         {n_unmeas + n_recov:>6,}")
    print(f"= genes in the filtered matrix            {n_filt:>6,}   <- the 'tumour analysis' number")
    print("\n== corrected semantics of the absent genes ==")
    print(f"  UNMEASURED, absent from the CellRanger reference   {n_unmeas:>6,}")
    print(f"  MEASURED, removed by the >=3-cell preprocessing    {n_recov:>6,}"
          f"   <- recovered, not unmeasured")
    print("\n== feature availability x observed expression ==")
    print(pd.crosstab(rec.feature_availability, rec.full_feature_status).to_string())
    print("\nsurfaceome candidates only:")
    s = rec[rec.in_surfaceome_candidate_universe]
    print(f"  in filtered matrix {int(s.in_filtered_tumour_matrix.sum()):,}"
          f" | recovered {int((s.preprocessing_filter_status == 'removed_by_min_3_cell_filter').sum()):,}"
          f" | unmeasured {int((s.feature_availability == 'unmeasured_absent_from_reference').sum()):,}"
          f" | total {len(s):,}")
    print(f"  measured by the assay: "
          f"{int((s.feature_availability == 'measured_by_assay').sum()):,} of {len(s):,}")
    print(f"\nevaluable patients (>= {C.min_cells_per_person} malignant cells): "
          f"{n_eval_patients} of {len(ev)}")
    print("\nmapping quality within the candidate universe:")
    print(f"  symbols shared by >1 surfaceome protein : "
          f"{int(s.symbol_shared_by_multiple_proteins.sum())}")
    print(f"  ambiguous (multi_hgnc) mappings          : {int(s.ambiguous_mapping.sum())}")
    print(f"  without an Ensembl ID                    : {int((s.ensembl_gene_id == '').sum())}")
    print("\nbenchmark / control / proxy status:")
    for col, label in (("is_benchmark", "benchmarks"), ("is_stromal_control", "stromal controls"),
                       ("is_liability_control", "liability controls"),
                       ("is_gd2_proxy", "GD2 proxies")):
        sub = rec[rec[col]]
        print(f"  {label:<20} {len(sub):>2} | measured by the assay "
              f"{int((sub.feature_availability == 'measured_by_assay').sum()):>2}")
    print(f"\nwrote {out / 'candidate_denominator_reconciliation.tsv'}")
    print("A gene absent from the reference carries MISSING tumour evidence, never zero "
          "expression.\nA gene removed by the >=3-cell filter was measured, and its evidence "
          "is recovered.")


if __name__ == "__main__":
    main()
