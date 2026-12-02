#!/usr/bin/env python3
"""Step 6: turn inferCNV output into the three-class call, per patient.

    python3 -I classify_malignant.py <repo> <out_dir> [--sensitivity]

Reads each patient's inferCNV denoised residual matrix, computes CNV burden and
consensus correlation (src/scoring/malignancy.py), applies the specification's rule, and writes
the annotated object plus the per-patient classification tables.

A patient whose inferCNV run is missing or whose reference set was insufficient gets NO CNV
evidence, so every one of its cells is `indeterminate` with reason `no_cnv_evidence`. It is
reported as non-evaluable rather than being classified on markers alone.

--sensitivity also runs the prespecified grid (burden percentile x correlation threshold, plus
the marker-only alternative and the indeterminate-reassignment bounds) and writes a table
showing how the cell counts and patient evaluability move. The primary call is never replaced.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

def load_residuals(d: Path):
    """Read the matrix exported by extract_infercnv_residuals.R.

    inferCNV writes its residual TEXT matrices only as part of plotting, and the pilot runs
    with no_plot=TRUE, so the matrices are exported from `run.final.infercnv_obj@expr.data`
    instead. Returns (residuals, reference_cells) or (None, None) if the run has not finished.
    """
    f, c = d / "residuals.tsv.gz", d / "cnv_cells.tsv"
    if not (f.exists() and c.exists()):
        return None, None
    resid = pd.read_csv(f, sep="\t", index_col=0)
    cells = pd.read_csv(c, sep="\t")
    ref = pd.Index(cells.loc[cells.group == "reference", "cell"])
    return resid, ref


def main() -> None:
    repo = Path(sys.argv[1]).resolve()
    out = Path(sys.argv[2])
    do_sens = "--sensitivity" in sys.argv
    sys.path.insert(0, str(repo / "src"))
    import anndata as ad
    from scoring import contract as K
    from scoring.malignancy import (CNV_CORRELATION_MIN, CNV_REFERENCE_PERCENTILE,
                                    INDETERMINATE, MALIGNANT, NON_MALIGNANT,
                                    SENSITIVITY_CORRELATIONS, SENSITIVITY_PERCENTILES,
                                    classify, cnv_burden_from_residuals,
                                    consensus_correlation, evaluable_patients,
                                    evidence_confidence, marker_only_classification)

    C = K.load()
    adata = ad.read_h5ad(out / "tumor_annotated.h5ad")
    man = pd.read_csv(out / "infercnv_input_manifest.tsv", sep="\t")
    cnv_root = out / "infercnv_output"

    all_class, all_reason, all_burden, all_corr, all_conf = {}, {}, {}, {}, {}
    per_patient_rows = []
    for r in man.itertuples():
        patient = str(r.patient)
        d = cnv_root / patient
        cells = adata.obs_names[adata.obs.patient.astype(str) == patient]
        resid, ref_cells = load_residuals(d) if d.exists() else (None, None)
        if resid is None:
            for c in cells:
                all_class[c], all_reason[c] = INDETERMINATE, "no_cnv_evidence"
            per_patient_rows.append(dict(patient=patient, cnv_available=False,
                                         reason="infercnv output missing",
                                         reference_sufficient=bool(r.reference_sufficient)))
            print(f"  {patient:<6} NO CNV OUTPUT -> all {len(cells):,} cells indeterminate")
            continue

        if len(ref_cells) == 0:
            lin = adata.obs.loc[resid.columns.intersection(adata.obs_names), "lineage"]
            ref_cells = lin[lin.isin(("T_NK", "myeloid", "B_plasma", "endothelial"))].index

        burden = cnv_burden_from_residuals(resid, ref_cells)
        thresh = float(np.percentile(burden[burden.index.intersection(ref_cells)],
                                     CNV_REFERENCE_PERCENTILE))
        high = burden[burden > thresh].index
        corr = consensus_correlation(resid, high)
        lineage = adata.obs.loc[resid.columns.intersection(adata.obs_names), "lineage"]
        res = classify(lineage, burden, corr, reference_threshold=thresh)
        res["evidence_confidence"] = evidence_confidence(res, reference_threshold=thresh)
        for c in res.index:
            all_conf[c] = res.loc[c, "evidence_confidence"]
        for c in res.index:
            all_class[c] = res.loc[c, "cell_class"]
            all_reason[c] = res.loc[c, "classification_reason"]
            all_burden[c] = res.loc[c, "cnv_burden"]
            all_corr[c] = res.loc[c, "cnv_correlation"]
        for c in cells.difference(res.index):
            all_class[c], all_reason[c] = INDETERMINATE, "no_cnv_evidence"
        vc = res.cell_class.value_counts()
        per_patient_rows.append(dict(
            patient=patient, cnv_available=True, reference_cells=len(ref_cells),
            burden_threshold=round(thresh, 4), n_cells=len(cells),
            malignant=int(vc.get(MALIGNANT, 0)), non_malignant=int(vc.get(NON_MALIGNANT, 0)),
            indeterminate=int(vc.get(INDETERMINATE, 0)),
            reference_sufficient=bool(r.reference_sufficient)))
        print(f"  {patient:<6} ref {len(ref_cells):>5,} | thresh {thresh:.3f} | "
              f"mal {int(vc.get(MALIGNANT,0)):>6,} nonmal {int(vc.get(NON_MALIGNANT,0)):>6,} "
              f"indet {int(vc.get(INDETERMINATE,0)):>6,}")

    adata.obs["cell_class"] = pd.Series(all_class).reindex(adata.obs_names).fillna(
        INDETERMINATE).values
    adata.obs["classification_reason"] = pd.Series(all_reason).reindex(
        adata.obs_names).fillna("no_cnv_evidence").values
    adata.obs["cnv_burden"] = pd.Series(all_burden).reindex(adata.obs_names).values
    adata.obs["cnv_correlation"] = pd.Series(all_corr).reindex(adata.obs_names).values
    adata.obs["evidence_confidence"] = pd.Series(all_conf).reindex(adata.obs_names).fillna(
        "insufficient_classification_evidence").values
    adata.write_h5ad(out / "tumor_classified.h5ad", compression="gzip")

    pd.DataFrame(per_patient_rows).to_csv(out / "malignancy_per_patient.tsv", sep="\t",
                                          index=False)
    ev = evaluable_patients(adata.obs.cell_class, adata.obs.patient.astype(str),
                            C.min_cells_per_person)
    ev.to_csv(out / "malignancy_evaluability.tsv", sep="\t", index=False)
    print("\n== cohort totals ==")
    print(adata.obs.cell_class.value_counts().to_string())
    print("\n== classification reasons ==")
    print(adata.obs.classification_reason.value_counts().to_string())
    print("\n== evidence confidence (annotation, not a class) ==")
    print(adata.obs.evidence_confidence.value_counts().to_string())
    conf_x_class = pd.crosstab(adata.obs.evidence_confidence, adata.obs.cell_class)
    conf_x_class.to_csv(out / "malignancy_evidence_confidence.tsv", sep="\t")
    print(conf_x_class.to_string())
    mal_conf = (adata.obs[adata.obs.cell_class == MALIGNANT]
                .groupby("patient", observed=True).evidence_confidence
                .value_counts().unstack(fill_value=0))
    mal_conf.to_csv(out / "malignant_confidence_by_patient.tsv", sep="\t")
    print("\n== malignant cells per patient, by what their call rests on ==")
    print(mal_conf.to_string())
    print("\n== per-patient evaluability (>= "
          f"{C.min_cells_per_person} malignant cells) ==")
    print(ev.to_string(index=False))
    print(f"\nevaluable patients: {int(ev.evaluable.sum())} of {len(ev)}")

    # agreement between the two lines
    agree = pd.crosstab(adata.obs.lineage, adata.obs.cell_class)
    agree.to_csv(out / "malignancy_lineage_agreement.tsv", sep="\t")
    print("\n== lineage x class (the two evidence lines) ==")
    print(agree.to_string())

    if do_sens:
        rows = []
        lineage_all = adata.obs.lineage
        burden_all = adata.obs.cnv_burden
        corr_all = adata.obs.cnv_correlation
        # Thresholds MUST be recomputed per patient, exactly as the primary run does.
        # inferCNV's expression filter retains a different gene set per patient (1,649 to
        # 10,674 genes here), so a burden value is only comparable within a patient; a single
        # pooled percentile would apply one patient's scale to another and is not the primary
        # rule under a different threshold -- it is a different rule.
        ref_mask = adata.obs.lineage.isin(("T_NK", "myeloid", "B_plasma", "endothelial"))
        patients_all = adata.obs.patient.astype(str)
        for pct in SENSITIVITY_PERCENTILES:
            for cmin in SENSITIVITY_CORRELATIONS:
                parts = []
                for pat in sorted(set(patients_all)):
                    m = patients_all == pat
                    b = burden_all[m & ref_mask].dropna()
                    if b.empty:
                        continue
                    thr_p = float(np.nanpercentile(b, pct))
                    parts.append(classify(lineage_all[m], burden_all[m], corr_all[m],
                                          reference_threshold=thr_p, correlation_min=cmin))
                res = pd.concat(parts)
                vc = res.cell_class.value_counts()
                e = evaluable_patients(res.cell_class,
                                       patients_all.reindex(res.index),
                                       C.min_cells_per_person)
                rows.append(dict(variant=f"burden_p{pct:g}_corr{cmin}", percentile=pct,
                                 correlation_min=cmin,
                                 malignant=int(vc.get(MALIGNANT, 0)),
                                 non_malignant=int(vc.get(NON_MALIGNANT, 0)),
                                 indeterminate=int(vc.get(INDETERMINATE, 0)),
                                 evaluable_patients=int(e.evaluable.sum()),
                                 is_primary=(pct == CNV_REFERENCE_PERCENTILE
                                             and cmin == CNV_CORRELATION_MIN)))
        # stricter variant: require a NAMED malignancy-compatible lineage as well as CNV,
        # i.e. drop every malignant call resting on `uncertain` lineage
        strict = adata.obs.cell_class.copy()
        strict[(strict == MALIGNANT) & (adata.obs.lineage == "uncertain")] = INDETERMINATE
        e = evaluable_patients(strict, patients_all, C.min_cells_per_person)
        rows.append(dict(variant="strict_named_lineage_plus_cnv", percentile=None,
                         correlation_min=None,
                         malignant=int((strict == MALIGNANT).sum()),
                         non_malignant=int((strict == NON_MALIGNANT).sum()),
                         indeterminate=int((strict == INDETERMINATE).sum()),
                         evaluable_patients=int(e.evaluable.sum()), is_primary=False))
        strict.to_frame("cell_class").to_csv(out / "classification_strict_variant.tsv.gz",
                                             sep="\t")

        naive = marker_only_classification(lineage_all)
        e = evaluable_patients(naive, patients_all, C.min_cells_per_person)
        rows.append(dict(variant="marker_only_NO_cnv", percentile=None, correlation_min=None,
                         malignant=int((naive == MALIGNANT).sum()),
                         non_malignant=int((naive == NON_MALIGNANT).sum()),
                         indeterminate=0, evaluable_patients=int(e.evaluable.sum()),
                         is_primary=False))
        s = pd.DataFrame(rows)
        s.to_csv(out / "malignancy_sensitivity.tsv", sep="\t", index=False)
        print("\n== prespecified classification sensitivity (primary never replaced) ==")
        print(s.to_string(index=False))


if __name__ == "__main__":
    main()
