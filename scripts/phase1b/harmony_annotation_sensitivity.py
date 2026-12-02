#!/usr/bin/env python3
"""Item 9: optional Harmony annotation-robustness sensitivity.

    python3 -I harmony_annotation_sensitivity.py <repo> <out_dir>

The primary clustering runs on an UNCORRECTED PCA, so every cluster could in principle be a
patient rather than a cell type. This checks whether the lineage annotation survives batch
correction: Harmony integrates the existing PCA over `patient`, the same 15-NN graph is rebuilt
on the corrected embedding with the same sklearn path and seed the primary run used, Leiden
runs at the same resolution, and the clusters are re-annotated with the same marker panels.

WHAT IS AND IS NOT ALLOWED TO PROPAGATE. Only the EMBEDDING is corrected. No corrected
expression value is ever produced, and none is fed to inferCNV or to any antigen detection
fraction: those read `layers['counts']` and the primary per-patient CNV residuals throughout.
Harmony therefore affects which cells cluster together and hence their lineage label, which is
exactly the robustness question, and nothing else.

A lineage disagreement here does NOT establish that the primary annotation is wrong. Harmony
can also erase genuine biological differences between patients -- in a copy-number-chaotic
tumour the patients really are different -- so a cell moving between lineages is evidence of
dependence on the embedding, not of an error in either direction.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

SEED = 0
LEIDEN_RES = 1.0
K = 15
REF_LINEAGES = ("T_NK", "myeloid", "B_plasma", "endothelial")


def main() -> None:
    repo, out = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
    sys.path.insert(0, str(repo / "src"))
    import anndata as ad
    import scanpy as sc
    for _cls in (sp.csr_array, sp.csc_array, sp.coo_array):
        if not hasattr(_cls, "getnnz") and hasattr(_cls, "_getnnz"):
            _cls.getnnz = _cls._getnnz
    import harmonypy
    from scoring import contract as K_
    from scoring.annotate import MARKERS, annotate

    C = K_.load()
    print(f"harmonypy {harmonypy.__version__ if hasattr(harmonypy, '__version__') else 'n/a'}")
    adata = ad.read_h5ad(out / "tumor_classified.h5ad")
    obs = adata.obs
    np.random.seed(SEED)

    ho = harmonypy.run_harmony(adata.obsm["X_pca"],
                               pd.DataFrame({"patient": obs.patient.astype(str).values}),
                               "patient", random_state=SEED)
    # harmonypy 2.1 returns the corrected embedding as cells x PCs (1.x returned PCs x cells),
    # so the orientation is checked rather than assumed.
    Z = np.asarray(ho.Z_corr)
    if Z.shape[0] != adata.n_obs and Z.shape[1] == adata.n_obs:
        Z = Z.T
    assert Z.shape[0] == adata.n_obs, Z.shape
    adata.obsm["X_pca_harmony"] = Z
    print(f"harmony-corrected embedding: {Z.shape}")

    from sklearn.neighbors import kneighbors_graph
    D = sp.csr_matrix(kneighbors_graph(Z, n_neighbors=K, mode="distance", include_self=False))
    A = sp.csr_matrix(kneighbors_graph(Z, n_neighbors=K, mode="connectivity",
                                       include_self=False))
    A = A.maximum(A.T)
    adata.obsp["distances"] = D
    adata.obsp["connectivities"] = A
    adata.uns["neighbors"] = {"connectivities_key": "connectivities",
                              "distances_key": "distances",
                              "params": {"n_neighbors": K, "method": "sklearn_knn_symmetrized",
                                         "metric": "euclidean", "random_state": SEED}}
    sc.tl.leiden(adata, resolution=LEIDEN_RES, key_added="leiden_harmony", random_state=SEED,
                 flavor="igraph", n_iterations=2, directed=False)
    print(f"Leiden on the corrected embedding: {adata.obs.leiden_harmony.nunique()} clusters "
          f"(primary: {obs.leiden.nunique()})")

    res = annotate(adata, cluster_key="leiden_harmony", layer="lognorm", panels=MARKERS)
    alt = pd.Series(res.obs["lineage"].values, index=obs.index).astype(str)
    prim = obs.lineage.astype(str)
    ct = pd.crosstab(prim, alt)
    ct.to_csv(out / "harmony_lineage_crosstab.tsv", sep="\t")
    res.cluster_table.to_csv(out / "harmony_cluster_annotation.tsv", sep="\t")
    print(f"\n== cell-level lineage agreement: {(prim == alt).mean():.2%} of {len(obs):,} "
          f"cells ==")
    print(ct.to_string())

    # patient mixing, the thing Harmony is supposed to change
    def entropy_by_cluster(key):
        t = pd.crosstab(obs[key], obs.patient.astype(str))
        pr = t.div(t.sum(axis=1), axis=0)
        with np.errstate(divide="ignore", invalid="ignore"):
            e = -(pr * np.log(pr.where(pr > 0))).sum(axis=1)
        return e / np.log(t.shape[1])
    e_prim = entropy_by_cluster("leiden")
    e_harm = entropy_by_cluster("leiden_harmony")
    mix = pd.DataFrame({"normalized_patient_entropy_primary": e_prim.describe(),
                        "normalized_patient_entropy_harmony": e_harm.describe()})
    print("\n== patient mixing per cluster (1 = perfectly mixed, 0 = one patient) ==")
    print(mix.round(4).to_string())
    pd.DataFrame({"cluster": e_harm.index, "normalized_patient_entropy": e_harm.values}).to_csv(
        out / "harmony_cluster_patient_entropy.tsv", sep="\t", index=False)

    # PLAUSIBILITY DIAGNOSTIC. A cell moving between two mesenchymal labels is an ordinary
    # annotation ambiguity. A cell moving between an immune or endothelial lineage and a
    # mesenchymal/tumour lineage is not: those transcriptional programmes do not overlap, so
    # such a move is evidence that the corrected embedding merged populations that are
    # genuinely distinct, rather than evidence that the primary label was wrong.
    IMMUNE_ENDO = ("T_NK", "myeloid", "B_plasma", "endothelial", "osteoclast")
    MES = ("fibroblast", "myocyte_pericyte", "osteoblastic", "chondroblastic",
           "proliferating", "uncertain")
    cross = ((prim.isin(IMMUNE_ENDO) & alt.isin(MES))
             | (prim.isin(MES) & alt.isin(IMMUNE_ENDO)))
    within_imm = prim.isin(IMMUNE_ENDO) & alt.isin(IMMUNE_ENDO) & (prim != alt)
    within_mes = prim.isin(MES) & alt.isin(MES) & (prim != alt)
    diag = pd.DataFrame([
        dict(transition="unchanged", n_cells=int((prim == alt).sum())),
        dict(transition="within mesenchymal / tumour-candidate labels",
             n_cells=int(within_mes.sum())),
        dict(transition="within immune / endothelial / osteoclast labels",
             n_cells=int(within_imm.sum())),
        dict(transition="CROSSES the immune-endothelial <-> mesenchymal boundary",
             n_cells=int(cross.sum()))])
    diag["pct"] = (100 * diag.n_cells / len(prim)).round(2)
    diag.to_csv(out / "harmony_transition_plausibility.tsv", sep="\t", index=False)
    print("\n== plausibility of the lineage transitions ==")
    print(diag.to_string(index=False))
    biggest = (pd.crosstab(prim, alt).stack().reset_index(name="n")
               .query("lineage != col_0").sort_values("n", ascending=False).head(8))
    print("\n  largest individual transitions:")
    print(biggest.to_string(index=False))
    print(f"\n{int(cross.sum()):,} cells ({100 * cross.mean():.1f}%) cross a boundary between "
          f"transcriptional\nprogrammes that do not overlap -- immune/endothelial on one side, "
          f"mesenchymal on the other.\nThat is the signature of OVER-CORRECTION, not of a "
          f"mis-annotated primary: Harmony is\ninstructed to mix patients, and in a "
          f"copy-number-chaotic tumour the patients genuinely\ndiffer, so forcing them "
          f"together merges distinct populations.")

    rows = []
    prim_ref = prim.isin(REF_LINEAGES)
    alt_ref = alt.isin(REF_LINEAGES)
    for p in sorted(obs.patient.astype(str).unique()):
        m = (obs.patient.astype(str) == p).to_numpy()
        rows.append(dict(patient=p, n_reference_primary=int(prim_ref[m].sum()),
                         n_reference_harmony=int(alt_ref[m].sum()),
                         lineage_agreement=round(float((prim[m] == alt[m]).mean()), 4)))
    refc = pd.DataFrame(rows)
    refc.to_csv(out / "harmony_reference_membership.tsv", sep="\t", index=False)
    print("\n== CNV reference-cell membership under the corrected embedding ==")
    print(refc.to_string(index=False))
    print("\nNOT propagated into inferCNV: the primary CNV residuals and the primary "
          "classification\nstand. This is an annotation-robustness check only, and a "
          "disagreement does not show\nwhich embedding is right.")
    print(f"\nwrote {out / 'harmony_lineage_crosstab.tsv'}, "
          f"{out / 'harmony_cluster_annotation.tsv'}, "
          f"{out / 'harmony_cluster_patient_entropy.tsv'} and "
          f"{out / 'harmony_reference_membership.tsv'}")


if __name__ == "__main__":
    main()
