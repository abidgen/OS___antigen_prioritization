#!/usr/bin/env python3
"""Step 4 + the inferCNV input export: lineage annotation, then per-patient CNV inputs.

    python3 -I annotate_and_export.py <repo> <out_dir>

Reads the merged QC'd object, assigns lineages at cluster level (src/scoring/annotate.py), and
writes one inferCNV input directory per patient with the reference/observation split the
specification requires.

Reference cells are that PATIENT's own immune and endothelial cells. A patient with too few
reference cells cannot have a CNV call at all, and is recorded as such rather than being given
another patient's reference (which would turn a batch effect into a copy-number change).
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

MIN_REFERENCE_CELLS = 50     # below this, a per-patient CNV reference is not defensible


def main() -> None:
    repo = Path(sys.argv[1]).resolve()
    out = Path(sys.argv[2])
    sys.path.insert(0, str(repo / "src"))
    import anndata as ad
    from scoring.annotate import REFERENCE_LINEAGES, annotate

    adata = ad.read_h5ad(out / "tumor_merged.h5ad")
    print(f"merged object: {adata.shape}")

    res = annotate(adata, cluster_key="leiden", layer="lognorm")
    for c in res.obs.columns:
        adata.obs[c] = res.obs[c].values
    res.cluster_table.to_csv(out / "tumor_cluster_annotation.tsv", sep="\t")
    res.marker_coverage.to_csv(out / "tumor_marker_coverage.tsv", sep="\t", index=False)

    print("\n== cluster-level lineage assignment ==")
    print(res.cluster_table[["assigned_lineage", "n_cells", "best_score", "margin",
                             "reference_eligible", "malignancy_candidate"]]
          .sort_values("n_cells", ascending=False).to_string())
    print("\n== cells per lineage ==")
    print(adata.obs.lineage.value_counts().to_string())
    print("\n== lineage confidence ==")
    print(adata.obs.lineage_confidence.value_counts().to_string())

    comp = pd.crosstab(adata.obs.patient, adata.obs.lineage)
    comp.to_csv(out / "tumor_patient_lineage_composition.tsv", sep="\t")
    print("\n== patient x lineage composition ==")
    print(comp.to_string())

    mc = res.marker_coverage
    missing = mc[mc.n_present < mc.n_markers]
    if len(missing):
        print("\nmarker panels with genes absent from the matrix (recorded, not substituted):")
        print(missing[["lineage", "n_markers", "n_present", "missing"]].to_string(index=False))

    # ---- per-patient inferCNV inputs ----------------------------------------------------
    cnv_dir = out / "infercnv_input"
    cnv_dir.mkdir(exist_ok=True)
    rows = []
    for patient, idx in adata.obs.groupby("patient", observed=True).groups.items():
        sub = adata[idx]
        is_ref = sub.obs.lineage.isin(REFERENCE_LINEAGES).to_numpy()
        n_ref = int(is_ref.sum())
        d = cnv_dir / str(patient)
        d.mkdir(exist_ok=True)
        counts = sub.layers["counts"]
        counts = counts.tocsr() if sp.issparse(counts) else sp.csr_matrix(counts)
        # inferCNV wants genes x cells
        scipy.io.mmwrite(d / "counts.mtx", counts.T.astype(np.int32))
        pd.Series(sub.var_names).to_csv(d / "genes.tsv", sep="\t", header=False, index=False)
        pd.Series(sub.obs_names).to_csv(d / "cells.tsv", sep="\t", header=False, index=False)
        pd.DataFrame({"cell": sub.obs_names,
                      "group": np.where(is_ref, "reference", "observation")}).to_csv(
            d / "annotations.tsv", sep="\t", header=False, index=False)
        rows.append(dict(patient=patient, n_cells=sub.n_obs, n_reference=n_ref,
                         n_observation=int(sub.n_obs - n_ref),
                         reference_sufficient=n_ref >= MIN_REFERENCE_CELLS,
                         lineages=";".join(f"{k}={v}" for k, v in
                                           sub.obs.lineage.value_counts().items())))
    man = pd.DataFrame(rows)
    man.to_csv(out / "infercnv_input_manifest.tsv", sep="\t", index=False)
    print("\n== inferCNV inputs ==")
    print(man[["patient", "n_cells", "n_reference", "n_observation",
               "reference_sufficient"]].to_string(index=False))
    insufficient = man[~man.reference_sufficient]
    if len(insufficient):
        print(f"\nWARNING: {len(insufficient)} patient(s) have fewer than {MIN_REFERENCE_CELLS} "
              f"reference cells:\n  {', '.join(insufficient.patient)}\n  These cannot get a "
              f"defensible per-patient CNV call and are recorded as such; another patient's "
              f"reference is NOT substituted.")

    adata.write_h5ad(out / "tumor_annotated.h5ad", compression="gzip")
    print(f"\nwrote {out / 'tumor_annotated.h5ad'} and {len(man)} inferCNV input directories")


if __name__ == "__main__":
    main()
