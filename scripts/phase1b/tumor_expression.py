#!/usr/bin/env python3
"""Step 7-9: patient-level tumor antigen expression, localization, controls and benchmarks.

    python3 -I tumor_expression.py <repo> <out_dir>

Evaluates the COMPLETE 2,801-gene surfaceome plus the benchmark, control and GD2-proxy genes --
not just the 40 liability-eligible candidates, because the coverage census and the controls need
the full denominator.

Uses the tested engine (src/scoring/tumor.py) and the approved contract for every threshold.
Patient-level aggregation is the primary estimand: cells are never pooled across patients.
Indeterminate cells are excluded from both the numerator and the denominator, per
docs/malignant_cell_classification_spec.md.

Outputs:
  tumor_patient_expression.parquet   per (gene, patient): counts, fractions, localization
  tumor_gene_summary.tsv             per gene: cohort category, localization call, prevalence
  tumor_stromal_controls.tsv         the five frozen stromal controls, localization axis
  tumor_benchmark_axes.tsv           the five benchmarks on tumor signal + localization
  tumor_lesion_subgroups.tsv         primary / metastasis / recurrent, DESCRIPTIVE only
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

NONMALIGNANT_CLASSES = ("T_NK", "myeloid", "B_plasma", "endothelial", "osteoclast",
                        "fibroblast")


def main() -> None:
    repo = Path(sys.argv[1]).resolve()
    out = Path(sys.argv[2])
    sys.path.insert(0, str(repo / "src"))
    import anndata as ad
    from scoring import contract as K
    from scoring.benchmarks import (benchmark_outcome, control_genes, gd2_proxy_genes,
                                    stromal_control_outcome)
    from scoring.malignancy import INDETERMINATE, MALIGNANT
    from scoring.tumor import PatientTumor, localization, tumor_signal

    C = K.load()
    path = out / "tumor_classified.h5ad"
    if not path.exists():
        raise SystemExit(f"{path} not found: run the malignancy classification first")
    adata = ad.read_h5ad(path)
    print(f"classified object: {adata.shape}")
    print(adata.obs.cell_class.value_counts().to_string())

    cand = pd.read_csv(out / "candidate_universe.tsv", sep="\t", comment="#")
    cand = cand[cand.candidate.astype(str).isin(["True", "true"])]
    ctl = control_genes(C)
    wanted = sorted(set(cand.gene) | {b["gene"] for b in C.benchmarks["benchmarks"]}
                    | set(ctl["stromal_signal"]) | set(ctl["normal_tissue_liability"])
                    | set(gd2_proxy_genes(C)))
    present = [g for g in wanted if g in adata.var_names]
    absent = sorted(set(wanted) - set(present))
    print(f"\ngenes requested {len(wanted):,} | measurable in GSE152048 {len(present):,} | "
          f"NOT in the matrix {len(absent):,} (unmeasured, never zero)")

    counts = adata.layers["counts"]
    counts = counts.tocsc() if sp.issparse(counts) else sp.csc_matrix(counts)
    lognorm = adata.layers["lognorm"]
    lognorm = lognorm.tocsc() if sp.issparse(lognorm) else sp.csc_matrix(lognorm)
    gi = {g: adata.var_names.get_loc(g) for g in present}
    min_cells = C.min_cells_per_person

    patients = adata.obs.patient.astype(str).to_numpy()
    cls = adata.obs.cell_class.astype(str).to_numpy()
    lineage = adata.obs.lineage.astype(str).to_numpy()
    rows = []
    for patient in sorted(set(patients)):
        pm = patients == patient
        mal = pm & (cls == MALIGNANT)
        n_mal = int(mal.sum())
        nonmal_groups = {}
        for lin in NONMALIGNANT_CLASSES:
            m = pm & (cls != MALIGNANT) & (cls != INDETERMINATE) & (lineage == lin)
            if m.sum():
                nonmal_groups[lin] = m
        for gene in present:
            col = counts[:, gi[gene]]
            dense = np.asarray(col.todense()).ravel()
            ln = np.asarray(lognorm[:, gi[gene]].todense()).ravel()
            n_det = int((dense[mal] > 0).sum()) if n_mal else 0
            nm = {lin: (int(m.sum()), int((dense[m] > 0).sum()))
                  for lin, m in nonmal_groups.items()}
            rows.append(dict(
                gene=gene, patient=patient, gene_measured=True,
                n_malignant=n_mal, n_malignant_detected=n_det,
                malignant_detection_fraction=(n_det / n_mal) if n_mal else None,
                mean_lognorm_malignant=float(ln[mal].mean()) if n_mal else None,
                antigen_negative_fraction=(1 - n_det / n_mal) if n_mal else None,
                n_indeterminate=int((pm & (cls == INDETERMINATE)).sum()),
                **{f"nonmal_{lin}_cells": v[0] for lin, v in nm.items()},
                **{f"nonmal_{lin}_detected": v[1] for lin, v in nm.items()}))
    per_patient = pd.DataFrame(rows)
    per_patient.to_parquet(out / "tumor_patient_expression.parquet", index=False)
    print(f"\npatient-level rows: {len(per_patient):,}")

    # ---- cohort-level categories through the engine --------------------------------------
    summary = []
    for gene, g in per_patient.groupby("gene"):
        pts = []
        for r in g.itertuples():
            nonmal = {lin: (getattr(r, f"nonmal_{lin}_cells", 0) or 0,
                            getattr(r, f"nonmal_{lin}_detected", 0) or 0)
                      for lin in NONMALIGNANT_CLASSES
                      if getattr(r, f"nonmal_{lin}_cells", None)}
            pts.append(PatientTumor(gene=gene, patient=r.patient,
                                    n_malignant=int(r.n_malignant),
                                    n_malignant_detected=int(r.n_malignant_detected),
                                    gene_measured=True, nonmalignant=nonmal,
                                    n_indeterminate=int(r.n_indeterminate)))
        ts = tumor_signal(pts, C, gene=gene)
        loc = localization(pts, C, gene=gene)
        summary.append(dict(
            gene=gene, tumor_signal=ts.label, median_detection_fraction=ts.median_f,
            n_evaluable_patients=ts.n_evaluable, n_detected_patients=ts.n_detected_patients,
            majority_detected=ts.majority_detected, localization=loc.cohort_call,
            n_assessable_patients=loc.n_assessable,
            per_patient_localization=";".join(f"{k}={v}" for k, v in
                                              sorted(loc.per_patient.items())),
            mean_antigen_negative_fraction=float(np.nanmean(
                [v[0] for v in ts.antigen_negative_fraction.values()]))
            if ts.antigen_negative_fraction else None))
    for gene in absent:
        summary.append(dict(gene=gene, tumor_signal="unmeasured_in_cohort",
                            localization="not_assessable", n_evaluable_patients=0))
    gs = pd.DataFrame(summary)
    gs.to_csv(out / "tumor_gene_summary.tsv", sep="\t", index=False)
    print("\n== tumor_signal categories over the full candidate set ==")
    print(gs.tumor_signal.value_counts().to_string())
    print("\n== localization calls ==")
    print(gs.localization.value_counts().to_string())

    # ---- Step 8: the five stromal controls ----------------------------------------------
    srows = []
    for gene in ctl["stromal_signal"]:
        r = gs[gs.gene == gene]
        if r.empty:
            srows.append(dict(gene=gene, outcome="unmeasured_in_cohort"))
            continue
        r = r.iloc[0]
        o = stromal_control_outcome(C, gene=gene, cohort_localization=r.localization)
        srows.append(dict(gene=gene, localization=r.localization, label=o.label,
                          tumor_signal=r.tumor_signal,
                          median_detection_fraction=r.median_detection_fraction,
                          n_evaluable_patients=r.n_evaluable_patients,
                          n_assessable_patients=r.n_assessable_patients,
                          per_patient=r.per_patient_localization))
    sc_df = pd.DataFrame(srows)
    sc_df.to_csv(out / "tumor_stromal_controls.tsv", sep="\t", index=False)
    print("\n== Step 8: stromal controls (localization axis) ==")
    print(sc_df[["gene", "localization", "label", "n_evaluable_patients"]].to_string(index=False))
    fails = sc_df[sc_df.label == "failure"]
    if len(fails):
        print(f"\nRECORDED FAILURES: {', '.join(fails.gene)} -- a stromal control called "
              f"malignant_restricted or\nmalignant_enriched is a failure under the frozen rules. "
              f"Causes to investigate: CNV evidence,\nannotation uncertainty, doublets, ambient "
              f"RNA, reference adequacy, or genuine expression.")

    # ---- Step 9: benchmark tumor axes ----------------------------------------------------
    brows = []
    liab = pd.read_csv(out / "liability_candidate_decisions.tsv", sep="\t").set_index("gene")
    for b in C.benchmarks["benchmarks"]:
        gene = b["gene"]
        r = gs[gs.gene == gene]
        ts_label = r.tumor_signal.iloc[0] if not r.empty else None
        loc_label = r.localization.iloc[0] if not r.empty else None
        state = liab.loc[gene, "decision"] if gene in liab.index else None
        o = benchmark_outcome(C, gene=gene, tumor_signal=ts_label, localization=loc_label,
                              liability_state=state)
        brows.append(dict(
            gene=gene, target=b.get("target"),
            tumor_signal=ts_label,
            tumor_signal_label=o.axes.get("tumor_signal").label
            if "tumor_signal" in o.axes else None,
            localization=loc_label,
            localization_label=o.axes.get("localization").label
            if "localization" in o.axes else None,
            liability_state=state,
            liability_label=o.axes.get("liability_state").label
            if "liability_state" in o.axes else None,
            counts_as_recovery=o.counts_as_recovery,
            median_detection_fraction=r.median_detection_fraction.iloc[0] if not r.empty else None,
            n_evaluable_patients=r.n_evaluable_patients.iloc[0] if not r.empty else None,
            eligible_rank="descriptive_only_not_an_axis"))
    bm = pd.DataFrame(brows)
    bm.to_csv(out / "tumor_benchmark_axes.tsv", sep="\t", index=False)
    print("\n== Step 9: benchmarks on three evaluation axes ==")
    print(bm[["gene", "tumor_signal", "tumor_signal_label", "localization",
              "localization_label", "liability_state", "liability_label"]].to_string(index=False))

    # ---- lesion subgroups, descriptive only ---------------------------------------------
    clin = pd.read_csv(repo / "config" / "gse152048_clinical.tsv", sep="\t", comment="#")
    pcol = "patient" if "patient" in clin.columns else clin.columns[0]
    lcol = next((c for c in clin.columns if "lesion" in c.lower() or "site" in c.lower()
                 or "type" in c.lower()), None)
    if lcol:
        lesion = clin.set_index(pcol)[lcol].to_dict()
        pp = per_patient.copy()
        pp["lesion"] = pp.patient.map(lesion)
        sub = (pp.groupby(["gene", "lesion"], as_index=False)
                 .agg(n_patients=("patient", "nunique"),
                      mean_detection_fraction=("malignant_detection_fraction", "mean")))
        sub["descriptive_only"] = True
        sub["note"] = "subgroup n is small (7 primary / 2 metastasis / 2 recurrent); no test"
        sub.to_csv(out / "tumor_lesion_subgroups.tsv", sep="\t", index=False)
        print(f"\nlesion subgroups written (DESCRIPTIVE ONLY): "
              f"{pp.groupby('lesion').patient.nunique().to_dict()}")
    print("\nNote: a transcript-negative fraction is NOT an experimentally established "
          "surface-antigen-negative\nfraction. It is RNA detection in called malignant cells, "
          "at the contract's threshold.")


if __name__ == "__main__":
    main()
