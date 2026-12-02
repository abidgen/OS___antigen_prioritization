#!/usr/bin/env python3
"""Item 1: tumour expression evidence over the COMPLETE measurable feature universe.

    python3 -I full_feature_evidence.py <repo> <out_dir>

IMPLEMENTATION CORRECTION, not a biological threshold revision.

The primary tumour analysis read `tumor_classified.h5ad`, whose 26,322 genes are what survived
`sc.pp.filter_genes(min_cells=3)` on the merged object. That filter exists to keep the
dimensionality-reduction path well behaved; it is a computational preprocessing step, and a
gene it removed was still MEASURED by the assay. Describing those genes as "unmeasured"
conflates two different things:

  * 114 candidate genes are **absent from the CellRanger reference**. They were never
    measurable in this cohort. `unmeasured` is correct for them.
  * 452 candidate genes **were in the feature universe** and were removed by the >=3-cell
    filter. They are measured. Where no transcript was seen in qualifying malignant cells they
    are `measured_undetected` -- an observation, not a gap.

This script recovers the second group's evidence from the per-patient QC caches, which hold the
complete 32,864-gene feature space for exactly the retained cells. Nothing is re-run: QC,
clustering, doublet removal and inferCNV outputs are consumed as they stand, cell identifiers
are asserted identical to the classified object, and the malignancy labels are the primary
ones. Per-patient feature availability is verified against all 11 tarballs rather than assumed.

The filtered-matrix results stay where they are. Outputs here are separately named
(`tumor_full_feature_*`) and the primary files are never rewritten.

The detection fraction is unaffected by this correction's one normalization difference:
`sc.pp.normalize_total` ran on the filtered matrix, so a log-normalized value recomputed over
the full universe would not match the primary object bit-for-bit. Detection fractions and
raw-count pseudobulk CPM are computed from integer counts and are therefore identical in both
bases; mean log-normalized expression is reported on the full-universe library size and
labelled as such.
"""
import gzip
import io
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

NONMALIGNANT_CLASSES = ("T_NK", "myeloid", "B_plasma", "endothelial", "osteoclast",
                        "fibroblast")
MESENCHYMAL_NAMED = ("fibroblast", "myocyte_pericyte", "osteoblastic", "chondroblastic")
MESENCHYMAL_UNCERTAIN = ("uncertain", "proliferating")


def is_mac_junk(name: str) -> bool:
    base = Path(name).name
    return base.startswith("._") or base == ".DS_Store" or name.startswith("__MACOSX")


def reference_features(raw: Path) -> tuple[set, pd.DataFrame]:
    """The CellRanger feature universe, verified identical across all 11 patient archives."""
    per_patient, base = {}, None
    for tar_path in sorted(raw.glob("GSE152048_BC*.matrix.tar.gz")):
        patient = tar_path.name.split("_")[1].split(".")[0]
        with tarfile.open(tar_path) as tf:
            real = [m for m in tf.getnames() if not is_mac_junk(m)]
            hits = [m for m in real if Path(m).name == "features.tsv.gz"]
            assert len(hits) == 1, f"{patient}: {hits}"
            feats = pd.read_csv(io.BytesIO(tf.extractfile(hits[0]).read()), sep="\t",
                                header=None, compression="gzip")
        per_patient[patient] = feats
        base = feats if base is None else base
    rows = []
    for patient, feats in sorted(per_patient.items()):
        rows.append(dict(patient=patient, n_feature_rows=len(feats),
                         n_unique_symbols=int(feats[1].nunique()),
                         identical_to_BC10=bool(feats.equals(per_patient["BC10"]))))
    avail = pd.DataFrame(rows)
    assert avail.identical_to_BC10.all(), "patient feature universes differ: handle per patient"
    return set(base[1].astype(str)), avail


def main() -> None:
    repo = Path(sys.argv[1]).resolve()
    out = Path(sys.argv[2])
    sys.path.insert(0, str(repo / "src"))
    import anndata as ad
    from scoring import contract as K
    from scoring.benchmarks import control_genes, gd2_proxy_genes
    from scoring.malignancy import INDETERMINATE, MALIGNANT
    from scoring.tumor import PatientTumor, localization, tumor_signal

    C = K.load()
    tau = C.tumor_detect_fraction
    min_cells = C.min_cells_per_person

    ref_symbols, availability = reference_features(repo / "data" / "raw" / "GSE152048")
    availability.to_csv(out / "tumor_feature_availability_per_patient.tsv", sep="\t",
                        index=False)
    print("== per-patient feature availability ==")
    print(availability.to_string(index=False))
    print(f"\nCellRanger reference: {len(ref_symbols):,} unique symbols, identical in all 11 "
          f"archives,\nso feature availability is a cohort-level property here, not a "
          f"per-patient one.")

    cand = pd.read_csv(out / "candidate_universe.tsv", sep="\t", comment="#")
    surf = set(cand[cand.candidate.astype(str).isin(["True", "true"])].gene)
    ctl = control_genes(C)
    bench = {b["gene"] for b in C.benchmarks["benchmarks"]}
    proxy = set(gd2_proxy_genes(C))
    wanted = sorted(surf | bench | set(ctl["stromal_signal"])
                    | set(ctl["normal_tissue_liability"]) | proxy)

    classified = ad.read_h5ad(out / "tumor_classified.h5ad", backed="r")
    cls = classified.obs.cell_class.astype(str)
    lineage = classified.obs.lineage.astype(str)
    filtered_genes = set(classified.var_names)
    patients = sorted(classified.obs.patient.astype(str).unique())
    print(f"\nprimary filtered matrix: {classified.shape[0]:,} cells x "
          f"{classified.shape[1]:,} genes")

    rows = []
    for patient in patients:
        cache = out / "tumor_cache" / f"{patient}_qc.h5ad"
        a = ad.read_h5ad(cache)
        keep = classified.obs_names[classified.obs.patient.astype(str) == patient]
        assert set(a.obs_names) == set(keep), (
            f"{patient}: cache cell identifiers differ from the classified object")
        a = a[keep].copy()                       # exact order of the primary labels
        present = [g for g in wanted if g in a.var_names]
        a = a[:, present].copy()
        X = a.layers["counts"] if "counts" in a.layers else a.X
        X = X.tocsc() if sp.issparse(X) else sp.csc_matrix(X)
        lib = np.asarray(a.obs["total_counts"].to_numpy(), dtype=float)

        pc = cls.reindex(keep).to_numpy()
        pl = lineage.reindex(keep).to_numpy()
        mal = pc == MALIGNANT
        indet = pc == INDETERMINATE
        n_mal = int(mal.sum())
        groups = {}
        for lin in NONMALIGNANT_CLASSES:
            m = (~mal) & (~indet) & (pl == lin)
            if m.sum():
                groups[lin] = m
        indet_named = indet & np.isin(pl, MESENCHYMAL_NAMED)
        indet_unc = indet & np.isin(pl, MESENCHYMAL_UNCERTAIN)
        nonmal_all = (~mal) & (~indet)
        lib_mal = lib[mal].sum()
        print(f"  {patient:<6} {a.n_obs:>6,} cells | malignant {n_mal:>6,} | "
              f"genes recovered {len(present):>5,}")

        for j, gene in enumerate(present):
            d = np.asarray(X[:, j].todense()).ravel()
            det = d > 0
            n_det = int(det[mal].sum()) if n_mal else 0
            rows.append(dict(
                gene=gene, patient=patient,
                in_filtered_matrix=gene in filtered_genes,
                n_malignant=n_mal, n_malignant_detected=n_det,
                malignant_detection_fraction=(n_det / n_mal) if n_mal else None,
                raw_umis_malignant=int(d[mal].sum()) if n_mal else 0,
                raw_umis_all_cells=int(d.sum()),
                pseudobulk_cpm_malignant=(float(d[mal].sum() / lib_mal * 1e6)
                                          if n_mal and lib_mal else None),
                mean_lognorm_malignant_fullsize=(
                    float(np.log1p(d[mal] / np.maximum(lib[mal], 1) * 1e4).mean())
                    if n_mal else None),
                n_nonmalignant=int(nonmal_all.sum()),
                n_nonmalignant_detected=int(det[nonmal_all].sum()),
                n_indeterminate=int(indet.sum()),
                n_indeterminate_detected=int(det[indet].sum()),
                n_indeterminate_named_mesenchymal=int(indet_named.sum()),
                n_indeterminate_named_mesenchymal_detected=int(det[indet_named].sum()),
                n_indeterminate_uncertain_proliferating=int(indet_unc.sum()),
                n_indeterminate_uncertain_proliferating_detected=int(det[indet_unc].sum()),
                **{f"nonmal_{lin}_cells": int(m.sum()) for lin, m in groups.items()},
                **{f"nonmal_{lin}_detected": int(det[m].sum())
                   for lin, m in groups.items()}))
        del a, X
    pp = pd.DataFrame(rows)
    pp.to_parquet(out / "tumor_full_feature_patient_expression.parquet", index=False)
    print(f"\nper-patient rows over the full universe: {len(pp):,}")

    # ---- cohort-level summary through the same tested engine ----------------------------
    summary = []
    for gene, g in pp.groupby("gene"):
        pts = []
        for r in g.itertuples():
            nonmal = {}
            for lin in NONMALIGNANT_CLASSES:
                nc = getattr(r, f"nonmal_{lin}_cells", None)
                if nc is None or pd.isna(nc) or int(nc) == 0:
                    continue        # this patient has no cell of that class: MISSING, not 0
                nd = getattr(r, f"nonmal_{lin}_detected", 0)
                nonmal[lin] = (int(nc), 0 if pd.isna(nd) else int(nd))
            pts.append(PatientTumor(gene=gene, patient=r.patient,
                                    n_malignant=int(r.n_malignant),
                                    n_malignant_detected=int(r.n_malignant_detected),
                                    gene_measured=True, nonmalignant=nonmal,
                                    n_indeterminate=int(r.n_indeterminate)))
        ts = tumor_signal(pts, C, gene=gene)
        loc = localization(pts, C, gene=gene)
        fracs = g.malignant_detection_fraction.dropna()
        n_meet = int((fracs >= tau).sum())
        total_umi = int(g.raw_umis_malignant.sum())
        if ts.n_evaluable == 0:
            status = "measured_no_evaluable_patient"
        elif n_meet > 0:
            status = "meets_detection_threshold_in_at_least_one_patient"
        elif total_umi > 0:
            status = "measured_detected_below_threshold"
        else:
            status = "measured_undetected"
        summary.append(dict(
            gene=gene,
            feature_status=status,
            in_cellranger_reference=True,
            in_filtered_matrix=bool(g.in_filtered_matrix.iloc[0]),
            filter_status=("retained_in_filtered_matrix" if g.in_filtered_matrix.iloc[0]
                           else "removed_by_min_3_cell_filter"),
            tumor_signal=ts.label, median_detection_fraction=ts.median_f,
            n_evaluable_patients=ts.n_evaluable,
            n_detected_patients=ts.n_detected_patients,
            n_patients_meeting_threshold=n_meet,
            majority_detected=ts.majority_detected,
            max_patient_detection_fraction=float(fracs.max()) if len(fracs) else None,
            min_patient_detection_fraction=float(fracs.min()) if len(fracs) else None,
            total_malignant_umis=total_umi,
            total_umis_all_cells=int(g.raw_umis_all_cells.sum()),
            mean_pseudobulk_cpm_malignant=float(g.pseudobulk_cpm_malignant.mean()),
            localization=loc.cohort_call, n_assessable_patients=loc.n_assessable,
            per_patient_localization=";".join(f"{k}={v}" for k, v in
                                              sorted(loc.per_patient.items())),
            nonmalignant_detection_fraction=(
                float(g.n_nonmalignant_detected.sum() / g.n_nonmalignant.sum())
                if g.n_nonmalignant.sum() else None),
            indeterminate_detection_fraction=(
                float(g.n_indeterminate_detected.sum() / g.n_indeterminate.sum())
                if g.n_indeterminate.sum() else None)))
    for gene in sorted(set(wanted) - set(pp.gene.unique())):
        summary.append(dict(gene=gene, feature_status="unmeasured_absent_from_reference",
                            in_cellranger_reference=False, in_filtered_matrix=False,
                            filter_status="absent_from_cellranger_reference",
                            tumor_signal="unmeasured_in_cohort",
                            localization="not_assessable", n_evaluable_patients=0,
                            n_patients_meeting_threshold=0))
    gs = pd.DataFrame(summary).sort_values("gene")
    gs["is_surfaceome_candidate"] = gs.gene.isin(surf)
    gs["is_benchmark"] = gs.gene.isin(bench)
    gs["is_gd2_proxy"] = gs.gene.isin(proxy)
    gs["is_stromal_control"] = gs.gene.isin(set(ctl["stromal_signal"]))
    gs["is_liability_control"] = gs.gene.isin(set(ctl["normal_tissue_liability"]))
    gs.to_csv(out / "tumor_full_feature_gene_summary.tsv", sep="\t", index=False)

    # ---- the corrected semantics, stated in counts --------------------------------------
    s = gs[gs.is_surfaceome_candidate]
    print("\n== corrected feature-availability semantics, surfaceome candidates ==")
    print(s.feature_status.value_counts().to_string())
    print("\n           ... of which, by preprocessing filter:")
    print(pd.crosstab(s.filter_status, s.feature_status).to_string())
    rec = s[s.filter_status == "removed_by_min_3_cell_filter"]
    print(f"\nthe {len(rec)} genes removed by the >=3-cell filter, now recovered:")
    print(rec.feature_status.value_counts().to_string())
    gained = rec[rec.feature_status == "meets_detection_threshold_in_at_least_one_patient"]
    print(f"\ngenes that reach the {tau:.0%} patient-level threshold despite having been "
          f"filtered out: {len(gained)}")
    if len(gained):
        print(gained[["gene", "n_patients_meeting_threshold", "max_patient_detection_fraction",
                      "tumor_signal", "localization"]].to_string(index=False))
    print("\n== full candidate accounting ==")
    print(f"  surfaceome candidates                          {len(s):>6,}")
    print(f"  unmeasured (absent from CellRanger reference)  "
          f"{int((s.feature_status == 'unmeasured_absent_from_reference').sum()):>6,}")
    print(f"  measured, in the filtered matrix               "
          f"{int((s.filter_status == 'retained_in_filtered_matrix').sum()):>6,}")
    print(f"  measured, recovered from the full universe     {len(rec):>6,}")
    print(f"  measured and undetected in malignant cells     "
          f"{int((s.feature_status == 'measured_undetected').sum()):>6,}")
    print(f"  measured, detected below threshold             "
          f"{int((s.feature_status == 'measured_detected_below_threshold').sum()):>6,}")
    print(f"  meets the threshold in >= 1 patient            "
          f"{int((s.feature_status == 'meets_detection_threshold_in_at_least_one_patient').sum()):>6,}")
    print("\nThe primary filtered-matrix results in tumor_gene_summary.tsv are unchanged; "
          "these\noutputs are additional and separately named.")
    print(f"\nwrote {out / 'tumor_full_feature_gene_summary.tsv'}, "
          f"{out / 'tumor_full_feature_patient_expression.parquet'} and "
          f"{out / 'tumor_feature_availability_per_patient.tsv'}")


if __name__ == "__main__":
    main()
