#!/usr/bin/env python3
"""Step 3: GSE152048 tumor single-cell ingestion, QC, normalization, clustering.

    python3 -I tumor_qc.py <repo> <out_dir> [--force]

Resumable: the per-patient raw H5ADs and the merged object are cached and reused.

QC POLICY, PRESPECIFIED HERE (not chosen by looking at any candidate's expression):
  * absolute floors, the conventional 10x minima: >= 200 detected genes and >= 500 UMIs per
    cell, and a gene must be detected in >= 3 cells of the cohort to enter the DR path (the
    full measurable gene universe is kept regardless -- see below).
  * per-patient outlier removal by MEDIAN ABSOLUTE DEVIATION, the scverse convention: a cell is
    an outlier if log1p(total_counts), log1p(n_genes) or pct_counts_mt is more than 3 MADs from
    that PATIENT's median. Per patient, because sequencing depth differs between the 11
    libraries and a cohort-wide threshold would preferentially delete cells from the shallower
    ones.
  * mitochondrial fraction additionally capped at 20%, a conventional ceiling for solid-tumor
    droplet data, applied as a hard floor on top of the MAD rule.
  * doublets: scanpy's Scrublet per patient (patients are never pooled for doublet calling,
    since the simulated-doublet null depends on the library). Predicted doublets are REMOVED
    and counted; scores are kept on the object.
  * seed 0 everywhere; thresholds and seeds recorded in the QC report.

The published post-QC count is 99,668 cells. That number is a COMPARISON, never a target: no
threshold here was adjusted to approach it, and the difference is reported as a difference.

RAW COUNTS AND THE GENE UNIVERSE ARE PRESERVED. `layers['counts']` holds raw integer counts for
every gene that passed the >=3-cell floor, and the per-patient raw H5ADs hold the complete
32,864-gene matrices. Highly variable genes are used ONLY for PCA/UMAP/clustering; antigen
expression downstream reads `layers['counts']`, so HVG selection cannot restrict it.
"""
import gzip
import io
import json
import sys
import tarfile
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.io
import scipy.sparse as sp

# --- compatibility shim, scanpy 1.10.4 against scikit-learn 1.9.1 --------------------------
# sklearn >= 1.6 returns sparse ARRAYS (csr_array) from kneighbors_graph, while scanpy's
# neighbor code calls the sparse-MATRIX method .getnnz(). Without this, sc.pp.neighbors and
# sc.pp.scrublet both raise AttributeError: 'csr_array' object has no attribute 'getnnz'
# (which is why an earlier run recorded doublet detection as failed for every patient).
# _getnnz is the same implementation the matrix classes expose publicly, so this restores the
# expected API without changing any numerical behaviour. Recorded in the QC policy.
_SHIM_APPLIED = []
for _cls in (sp.csr_array, sp.csc_array, sp.coo_array):
    if not hasattr(_cls, "getnnz") and hasattr(_cls, "_getnnz"):
        _cls.getnnz = _cls._getnnz
        _SHIM_APPLIED.append(_cls.__name__)

SEED = 0
MIN_GENES = 200
MIN_COUNTS = 500
MIN_CELLS_PER_GENE = 3
MAD_K = 3.0
MT_CAP_PCT = 20.0
N_HVG = 2000
N_PCS = 50
LEIDEN_RES = 1.0


def is_mac_junk(name: str) -> bool:
    base = Path(name).name
    return base.startswith("._") or base == ".DS_Store" or name.startswith("__MACOSX")


def read_patient(tar_path: Path, patient: str):
    """10x MatrixMarket (genes x cells) from the tarball, skipping macOS metadata members."""
    with tarfile.open(tar_path) as tf:
        real = [m for m in tf.getnames() if not is_mac_junk(m)]
        def one(suffix):
            hits = [m for m in real if Path(m).name == suffix]
            assert len(hits) == 1, f"{patient}: expected one {suffix}, got {hits}"
            return hits[0]
        with gzip.open(io.BytesIO(tf.extractfile(one("matrix.mtx.gz")).read())) as f:
            X = scipy.io.mmread(f).T.tocsr()          # -> cells x genes
        feats = pd.read_csv(io.BytesIO(tf.extractfile(one("features.tsv.gz")).read()),
                            sep="\t", header=None, compression="gzip")
        bcs = pd.read_csv(io.BytesIO(tf.extractfile(one("barcodes.tsv.gz")).read()),
                          sep="\t", header=None, compression="gzip")[0].tolist()
    import anndata as ad
    # the index is named `gene`, not `symbol`: var_names_make_unique() renames duplicates, so
    # an index sharing a name with the original `symbol` column would hold different values
    # and anndata refuses to write that.
    var = pd.DataFrame({"gene_ids": feats[0].values, "symbol_original": feats[1].values})
    var.index = pd.Index(feats[1].astype(str), name="gene")
    obs = pd.DataFrame({"barcode": bcs, "patient": patient})
    obs.index = pd.Index([f"{patient}_{b}" for b in bcs], name="cell")
    a = ad.AnnData(X=X.astype(np.float32), obs=obs, var=var)
    a.var_names_make_unique()
    return a


def mad_outlier(values: np.ndarray, k: float = MAD_K) -> np.ndarray:
    med = np.median(values)
    mad = np.median(np.abs(values - med))
    if mad == 0:
        return np.zeros(len(values), dtype=bool)
    return (values < med - k * mad) | (values > med + k * mad)


def main() -> None:
    repo = Path(sys.argv[1]).resolve()
    out = Path(sys.argv[2])
    force = "--force" in sys.argv
    out.mkdir(parents=True, exist_ok=True)
    cache = out / "tumor_cache"
    cache.mkdir(exist_ok=True)
    sc.settings.verbosity = 1
    np.random.seed(SEED)

    raw = repo / "data" / "raw" / "GSE152048"
    tars = sorted(raw.glob("GSE152048_BC*.matrix.tar.gz"))
    assert len(tars) == 11, f"expected 11 patient archives, found {len(tars)}"

    import anndata as ad
    qc_rows, per_patient = [], []
    t0 = time.time()
    for tar_path in tars:
        patient = tar_path.name.split("_")[1].split(".")[0]
        cached = cache / f"{patient}_qc.h5ad"
        if cached.exists() and not force:
            a = ad.read_h5ad(cached)
            qc_rows.append(json.loads(a.uns["qc_summary"]))
            per_patient.append(a)
            print(f"  {patient:<6} cached: {a.n_obs:,} cells")
            continue

        a = read_patient(tar_path, patient)
        n_raw = a.n_obs
        a.var["mt"] = a.var_names.str.upper().str.startswith("MT-")
        sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], inplace=True, percent_top=None,
                                   log1p=True)

        # --- the prespecified rules, each recorded separately so removals are attributable
        fail_floor = (a.obs.n_genes_by_counts < MIN_GENES) | (a.obs.total_counts < MIN_COUNTS)
        out_counts = mad_outlier(a.obs["log1p_total_counts"].to_numpy())
        out_genes = mad_outlier(a.obs["log1p_n_genes_by_counts"].to_numpy())
        out_mt = mad_outlier(a.obs["pct_counts_mt"].to_numpy())
        fail_mt_cap = a.obs.pct_counts_mt.to_numpy() > MT_CAP_PCT
        a.obs["qc_fail_floor"] = fail_floor.to_numpy()
        a.obs["qc_outlier_counts"] = out_counts
        a.obs["qc_outlier_genes"] = out_genes
        a.obs["qc_outlier_mt"] = out_mt
        a.obs["qc_fail_mt_cap"] = fail_mt_cap
        keep = ~(fail_floor.to_numpy() | out_counts | out_genes | out_mt | fail_mt_cap)

        # --- doublets, per patient, on the QC-passing cells
        b = a[keep].copy()
        n_after_qc = b.n_obs
        dbl_ok, dbl_err, dbl_thresh = True, None, None
        try:
            sc.pp.scrublet(b, random_state=SEED, verbose=False)
            dbl_thresh = float(b.uns.get("scrublet", {}).get("threshold", float("nan")))
        except Exception as e:                      # recorded, never silently skipped
            dbl_ok, dbl_err = False, f"{type(e).__name__}: {e}"
            b.obs["predicted_doublet"] = False
            b.obs["doublet_score"] = np.nan
        n_dbl = int(b.obs["predicted_doublet"].sum())
        # Persist the PRE-REMOVAL scores for every QC-passing cell. The cached object below
        # holds only retained cells, so any statistic recomputed from it would see zero
        # doublets by construction -- the audit needs the distribution as Scrublet saw it.
        audit_dir = out / "doublet_scores"
        audit_dir.mkdir(exist_ok=True)
        pd.DataFrame({"cell": b.obs_names,
                      "doublet_score": b.obs["doublet_score"].to_numpy(),
                      "predicted_doublet": b.obs["predicted_doublet"].to_numpy()}).to_csv(
            audit_dir / f"{patient}.tsv.gz", sep="\t", index=False)
        b = b[~b.obs["predicted_doublet"].astype(bool)].copy()

        summary = dict(
            patient=patient, n_raw=int(n_raw), n_after_qc=int(n_after_qc),
            n_doublets_removed=n_dbl, n_retained=int(b.n_obs),
            removed_floor=int(fail_floor.sum()),
            removed_outlier_counts=int(out_counts.sum()),
            removed_outlier_genes=int(out_genes.sum()),
            removed_outlier_mt=int(out_mt.sum()),
            removed_mt_cap=int(fail_mt_cap.sum()),
            median_genes=float(a.obs.n_genes_by_counts.median()),
            median_umis=float(a.obs.total_counts.median()),
            median_pct_mt=float(a.obs.pct_counts_mt.median()),
            median_genes_retained=float(b.obs.n_genes_by_counts.median()),
            median_umis_retained=float(b.obs.total_counts.median()),
            median_pct_mt_retained=float(b.obs.pct_counts_mt.median()),
            doublet_detection_ok=dbl_ok, doublet_error=dbl_err,
            doublet_threshold=dbl_thresh,
            median_doublet_score=float(np.nanmedian(b.obs["doublet_score"]))
            if dbl_ok else None,
            n_genes_universe=int(a.n_vars))
        b.uns["qc_summary"] = json.dumps(summary)
        b.layers["counts"] = b.X.copy()             # raw integer counts preserved
        b.write_h5ad(cached, compression="gzip")
        qc_rows.append(summary)
        per_patient.append(b)
        print(f"  {patient:<6} raw {n_raw:>6,} -> qc {n_after_qc:>6,} -> "
              f"retained {b.n_obs:>6,}  (doublets {n_dbl:,})")

    qc = pd.DataFrame(qc_rows)
    qc.to_csv(out / "tumor_qc_per_patient.tsv", sep="\t", index=False)

    # ---- merge, normalize, DR, cluster --------------------------------------------------
    merged_path = out / "tumor_merged.h5ad"
    if merged_path.exists() and not force:
        adata = ad.read_h5ad(merged_path)
        print(f"merged object cached: {adata.shape}")
    else:
        adata = ad.concat(per_patient, join="outer", label=None, index_unique=None)
        adata.obs_names_make_unique()
        print(f"merged: {adata.shape}")
        sc.pp.filter_genes(adata, min_cells=MIN_CELLS_PER_GENE)
        adata.layers["counts"] = adata.X.copy()
        sc.pp.normalize_total(adata, target_sum=1e4)
        sc.pp.log1p(adata)
        adata.layers["lognorm"] = adata.X.copy()
        # HVGs for DR only; batch_key makes selection comparable across patients
        sc.pp.highly_variable_genes(adata, n_top_genes=N_HVG, batch_key="patient")
        sc.tl.pca(adata, n_comps=N_PCS, mask_var="highly_variable", random_state=SEED)
        # scanpy's default connectivity method calls umap's fuzzy_simplicial_set, which fails
        # under umap-learn 0.6.0 + numba 0.68.1 on this machine (numba TypingError). The
        # Gaussian-kernel connectivity is computed in scanpy itself and does not touch umap, so
        # it is the fallback: the kNN graph is identical, only the edge weighting differs, and
        # Leiden runs on the same neighbourhoods. Which method was used is recorded.
        # Both of scanpy 1.10.4's connectivity paths are blocked on this machine:
        #   method="umap"  -> umap-learn 0.6.0 + numba 0.68.1 raise a numba TypingError inside
        #                     umap's own njit fuzzy_simplicial_set
        #   method="gauss" -> asserts a dense ndarray but sklearn 1.9.1 hands it a sparse array
        # So the kNN graph is built directly with sklearn and written into .obsp in the layout
        # scanpy and Leiden expect. This is the same 15-nearest-neighbour graph on the same PCA
        # space; only the edge WEIGHTING differs (symmetrized binary adjacency instead of UMAP's
        # fuzzy membership strengths). Leiden runs on identical neighbourhoods. Recorded in the
        # QC policy as neighbors_method so no reader has to guess which graph was clustered.
        neighbors_method = "umap"
        try:
            sc.pp.neighbors(adata, random_state=SEED)
        except Exception as e:
            print(f"  neighbors: scanpy connectivity unavailable ({type(e).__name__}); "
                  f"building the kNN graph with sklearn")
            from sklearn.neighbors import kneighbors_graph
            k = 15
            X = adata.obsm["X_pca"]
            D = sp.csr_matrix(kneighbors_graph(X, n_neighbors=k, mode="distance",
                                               include_self=False))
            A = sp.csr_matrix(kneighbors_graph(X, n_neighbors=k, mode="connectivity",
                                               include_self=False))
            A = A.maximum(A.T)                      # symmetrize: an edge either way counts
            adata.obsp["distances"] = D
            adata.obsp["connectivities"] = A
            adata.uns["neighbors"] = {
                "connectivities_key": "connectivities", "distances_key": "distances",
                "params": {"n_neighbors": k, "method": "sklearn_knn_symmetrized",
                           "metric": "euclidean", "random_state": SEED}}
            neighbors_method = "sklearn_knn_symmetrized"
        sc.tl.leiden(adata, resolution=LEIDEN_RES, key_added="leiden", random_state=SEED,
                     flavor="igraph", n_iterations=2, directed=False)
        # UMAP is VISUALIZATION ONLY: no scientific result depends on it, so a failure here
        # must not lose the clustered object. umap-learn 0.6.0 against numba 0.68.1 raises a
        # numba TypingError in nearest_neighbors on this machine; the embedding is skipped and
        # the failure recorded rather than silently presented as "no UMAP requested".
        umap_ok, umap_err = True, None
        try:
            sc.tl.umap(adata, random_state=SEED)
        except Exception as e:
            umap_ok, umap_err = False, f"{type(e).__name__}: {str(e).splitlines()[0][:200]}"
            print(f"  WARNING: UMAP skipped ({umap_err}); clustering is unaffected")
        adata.uns["qc_policy"] = json.dumps(dict(
            seed=SEED, min_genes=MIN_GENES, min_counts=MIN_COUNTS,
            min_cells_per_gene=MIN_CELLS_PER_GENE, mad_k=MAD_K, mt_cap_pct=MT_CAP_PCT,
            n_hvg=N_HVG, n_pcs=N_PCS, leiden_resolution=LEIDEN_RES,
            doublets="scanpy.pp.scrublet per patient",
            sparse_array_shim=_SHIM_APPLIED,
            sklearn_version=__import__("sklearn").__version__,
            scipy_version=__import__("scipy").__version__,
            integration="none applied; batch structure assessed and reported",
            neighbors_method=neighbors_method,
            umap_computed=umap_ok, umap_error=umap_err,
            scanpy_version=sc.__version__))
        adata.write_h5ad(merged_path, compression="gzip")

    # ---- report ---------------------------------------------------------------------------
    print("\n== per-patient QC ==")
    cols = ["patient", "n_raw", "n_after_qc", "n_doublets_removed", "n_retained",
            "removed_floor", "removed_outlier_counts", "removed_outlier_genes",
            "removed_outlier_mt", "removed_mt_cap"]
    print(qc[cols].to_string(index=False))
    print(f"\ntotals: raw {int(qc.n_raw.sum()):,} -> retained {int(qc.n_retained.sum()):,} "
          f"({qc.n_retained.sum() / qc.n_raw.sum() * 100:.1f}%)")
    print(f"doublets removed: {int(qc.n_doublets_removed.sum()):,}")
    print(f"published post-QC count: 99,668 (COMPARISON ONLY -- no threshold was tuned to it); "
          f"difference {int(qc.n_retained.sum()) - 99668:+,}")
    print(f"doublet detection ok for all patients: {bool(qc.doublet_detection_ok.all())}")
    if not qc.doublet_detection_ok.all():
        print(qc.loc[~qc.doublet_detection_ok, ['patient', 'doublet_error']].to_string(index=False))

    print("\n== distributions (median per patient) ==")
    print(qc[["patient", "median_genes", "median_umis", "median_pct_mt",
              "median_genes_retained", "median_umis_retained",
              "median_pct_mt_retained"]].round(1).to_string(index=False))

    comp = pd.crosstab(adata.obs.patient, adata.obs.leiden)
    comp.to_csv(out / "tumor_cluster_composition.tsv", sep="\t")
    print(f"\n== clusters: {adata.obs.leiden.nunique()} | genes retained for DR path: "
          f"{adata.n_vars:,} (universe preserved in layers['counts']) ==")
    print("cells per cluster:")
    print(adata.obs.leiden.value_counts().sort_index().to_string())
    # batch structure: how concentrated is each cluster in one patient?
    frac = comp.div(comp.sum(axis=0), axis=1)
    dom = frac.max(axis=0).rename("max_patient_fraction")
    pd.DataFrame(dom).to_csv(out / "tumor_cluster_patient_dominance.tsv", sep="\t")
    print(f"\nclusters dominated (>80% of cells) by a single patient: "
          f"{int((dom > 0.8).sum())} of {len(dom)}")
    print("  -> integration decision is reported, not applied automatically: in a "
          "copy-number-driven\n     tumor, patient-specific malignant clusters are expected "
          "biology, and correcting them\n     away would remove the signal the pilot needs.")
    print(f"\nruntime: {time.time() - t0:.0f}s")
    print(f"wrote {merged_path} and {out / 'tumor_qc_per_patient.tsv'}")


if __name__ == "__main__":
    main()
