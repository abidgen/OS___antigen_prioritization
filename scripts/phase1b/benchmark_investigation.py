#!/usr/bin/env python3
"""Item 3: systematic investigation of why the benchmarks fail the tumour axes.

    python3 -I benchmark_investigation.py <repo> <out_dir>

This is diagnostic. It changes no classification, no threshold and no primary result, and it
does not propose a revision -- it establishes what is and is not demonstrated.

The question is not "can a threshold rescue LRRC15". The sensitivity sweep already showed that
tau=0.05 moves LRRC15 to moderate/malignant_restricted while CD276 stays moderate/shared,
FOLR1 stays low/not_detected, and the count of high_malignant genes stays at 19 at every
threshold. So the threshold explains some CATEGORICAL changes and cannot be the cause of the
broader pattern. What this script tests instead, per benchmark and per patient:

  * where the expression actually sits -- malignant by confidence tier, indeterminate,
    fibroblastic, or other non-malignant populations
  * whether the detection fraction tracks sequencing depth across patients
  * whether it tracks histology or lesion site
  * whether pseudobulk (depth-insensitive) tells a different story from the detection fraction
  * whether raw transcript counts are present at all

RNA detection is not surface protein abundance, and nothing here licenses that reading.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

BENCH = ["LRRC15", "FOLR1", "CD276", "ERBB2", "ALPL"]


def main() -> None:
    repo = Path(sys.argv[1]).resolve()
    out = Path(sys.argv[2])
    sys.path.insert(0, str(repo / "src"))
    import anndata as ad
    from scoring import contract as K

    C = K.load()
    adata = ad.read_h5ad(out / "tumor_classified.h5ad")
    obs = adata.obs
    counts = adata.layers["counts"]
    counts = counts.tocsc() if sp.issparse(counts) else sp.csc_matrix(counts)
    lognorm = adata.layers["lognorm"]
    lognorm = lognorm.tocsc() if sp.issparse(lognorm) else sp.csc_matrix(lognorm)
    present = [g for g in BENCH if g in adata.var_names]

    # CLINICAL ANNOTATION AUDIT. An earlier run looked for a column containing "hist" and
    # found none, so every histology field came out empty. The approved manifest names the
    # column `pathological_type`; it is resolved explicitly here, and any patient missing from
    # the manifest is reported as missing rather than silently dropped.
    clin = pd.read_csv(repo / "config" / "gse152048_clinical.tsv", sep="\t", comment="#")
    pcol = clin.columns[0]
    hist_col = "pathological_type" if "pathological_type" in clin.columns else next(
        (c for c in clin.columns if "hist" in c.lower() or "patholog" in c.lower()), None)
    les_col = "lesion_type" if "lesion_type" in clin.columns else next(
        (c for c in clin.columns if "lesion" in c.lower() or "site" in c.lower()), None)
    site_col = "location" if "location" in clin.columns else None
    clin = clin.set_index(pcol)
    print("== clinical annotation audit ==")
    print(f"  manifest: config/gse152048_clinical.tsv, {len(clin)} patients")
    print(f"  histology column resolved to : {hist_col!r}")
    print(f"  lesion column resolved to    : {les_col!r}")
    print(f"  primary-bone column resolved : {site_col!r}")
    if hist_col is None:
        print("  HISTOLOGY UNAVAILABLE: reported as missing, not as empty")

    rows, lineage_rows = [], []
    for gene in present:
        gi = adata.var_names.get_loc(gene)
        cnt = np.asarray(counts[:, gi].todense()).ravel()
        ln = np.asarray(lognorm[:, gi].todense()).ravel()
        for patient, idx in obs.groupby("patient", observed=True).groups.items():
            m = obs.index.get_indexer(idx)
            o = obs.loc[idx]
            def frac(mask):
                return float((cnt[m][mask] > 0).mean()) if mask.sum() else None
            def mean_ln(mask):
                return float(ln[m][mask].mean()) if mask.sum() else None
            mal = (o.cell_class == "malignant").to_numpy()
            nonmal = (o.cell_class == "non_malignant").to_numpy()
            indet = (o.cell_class == "indeterminate").to_numpy()
            hi_conf = mal & (o.evidence_confidence ==
                             "malignant_compatible_lineage_with_strong_cnv").to_numpy()
            cnv_only = mal & (o.evidence_confidence ==
                              "uncertain_lineage_with_strong_cnv").to_numpy()
            indet_mes = indet & o.lineage.isin(
                ("fibroblast", "myocyte_pericyte", "osteoblastic", "chondroblastic",
                 "uncertain", "proliferating")).to_numpy()
            rows.append(dict(
                gene=gene, patient=patient,
                n_malignant=int(mal.sum()), n_nonmalignant=int(nonmal.sum()),
                n_indeterminate=int(indet.sum()),
                f_malignant=frac(mal), f_nonmalignant=frac(nonmal),
                f_indeterminate=frac(indet), f_indeterminate_mesenchymal=frac(indet_mes),
                f_malignant_high_conf=frac(hi_conf), n_malignant_high_conf=int(hi_conf.sum()),
                f_malignant_cnv_only=frac(cnv_only), n_malignant_cnv_only=int(cnv_only.sum()),
                mean_lognorm_malignant=mean_ln(mal),
                mean_lognorm_nonmalignant=mean_ln(nonmal),
                raw_umis_in_malignant=int(cnt[m][mal].sum()),
                raw_umis_total=int(cnt[m].sum()),
                # pseudobulk: total gene UMIs / total UMIs over malignant cells. This is
                # LIBRARY-SIZE NORMALIZED, which is not the same as depth-insensitive:
                # normalizing the ratio does not restore transcripts never sampled.
                pseudobulk_cpm_malignant=float(
                    cnt[m][mal].sum() / max(o.total_counts.to_numpy()[mal].sum(), 1) * 1e6)
                if mal.sum() else None,
                median_umis=float(o.total_counts.median()),
                median_genes=float(o.n_genes_by_counts.median()),
                histology=(clin.loc[patient, hist_col] if hist_col and patient in clin.index
                           else "missing_from_clinical_manifest"),
                lesion=(clin.loc[patient, les_col] if les_col and patient in clin.index
                        else "missing_from_clinical_manifest"),
                primary_bone=(clin.loc[patient, site_col] if site_col and patient in clin.index
                              else "missing_from_clinical_manifest")))
            for lin, g2 in o.groupby("lineage", observed=True):
                mm = obs.index.get_indexer(g2.index)
                lineage_rows.append(dict(gene=gene, patient=patient, lineage=lin,
                                         cell_class="all", n_cells=len(g2),
                                         detection_fraction=float((cnt[mm] > 0).mean()),
                                         mean_lognorm=float(ln[mm].mean())))
            # a lineage LABEL is not a malignancy call: 2,008 of 5,164 fibroblast-labelled
            # cells are classified malignant and none is classified non-malignant, so a
            # pooled per-lineage detection fraction mixes malignant with indeterminate cells.
            for (lin, cl), g2 in o.groupby(["lineage", "cell_class"], observed=True):
                if not len(g2):
                    continue
                mm = obs.index.get_indexer(g2.index)
                lineage_rows.append(dict(gene=gene, patient=patient, lineage=lin,
                                         cell_class=str(cl), n_cells=len(g2),
                                         detection_fraction=float((cnt[mm] > 0).mean()),
                                         mean_lognorm=float(ln[mm].mean())))
    d = pd.DataFrame(rows)
    d.to_csv(out / "benchmark_investigation_per_patient.tsv", sep="\t", index=False)
    lin = pd.DataFrame(lineage_rows)
    lin.to_csv(out / "benchmark_investigation_by_lineage.tsv", sep="\t", index=False)

    print("== where benchmark expression sits, per patient ==")
    for gene in present:
        g = d[d.gene == gene].sort_values("f_malignant", ascending=False)
        print(f"\n--- {gene} ---")
        print(g[["patient", "n_malignant", "f_malignant", "f_malignant_high_conf",
                 "f_malignant_cnv_only", "f_nonmalignant", "f_indeterminate_mesenchymal",
                 "pseudobulk_cpm_malignant", "median_umis"]].round(4).to_string(index=False))

    print("\n== is the detection fraction explained by sequencing depth? ==")
    print("Spearman correlation across the 11 patients between f_malignant and median UMIs:")
    for gene in present:
        g = d[d.gene == gene].dropna(subset=["f_malignant"])
        if len(g) > 3:
            rho = g.f_malignant.corr(g.median_umis, method="spearman")
            rho_pb = g.pseudobulk_cpm_malignant.corr(g.median_umis, method="spearman")
            print(f"  {gene:<8} rho(f, depth) = {rho:+.3f} | "
                  f"rho(pseudobulk, depth) = {rho_pb:+.3f}")
    print("These are ASSOCIATIONS over 11 patients, not causal estimates. A strong positive "
          "rho for\nf but not for library-size-normalized pseudobulk is CONSISTENT with a "
          "sampling-limited\ndetection fraction, but with n=11 and depth correlated with "
          "cohort composition,\nbiological confounding is not excluded and dropout alone is "
          "not established as the cause.")

    print("\n== malignant vs non-malignant vs indeterminate-mesenchymal (cohort means) ==")
    agg = d.groupby("gene")[["f_malignant", "f_malignant_high_conf", "f_malignant_cnv_only",
                             "f_nonmalignant", "f_indeterminate",
                             "f_indeterminate_mesenchymal"]].mean().round(4)
    print(agg.to_string())
    print("\nIf f_indeterminate_mesenchymal is comparable to or higher than f_malignant, the "
          "apparent\nmalignant restriction depends on where the uncertain mesenchymal cells "
          "are assigned.")

    print("\n== expression by lineage, cohort-pooled ==")
    print("A lineage label is an annotation, NOT a malignancy call. The `all` rows pool "
          "malignant\nand indeterminate cells of that lineage; the class-stratified rows "
          "separate them.")
    pooled = (lin[lin.cell_class == "all"].groupby(["gene", "lineage"])
              .apply(lambda x: pd.Series({
                  "n_cells": x.n_cells.sum(),
                  "weighted_detection": np.average(x.detection_fraction, weights=x.n_cells)}),
                     include_groups=False).reset_index())
    for gene in present:
        g = pooled[pooled.gene == gene].sort_values("weighted_detection", ascending=False)
        print(f"\n{gene}:")
        print(g[["lineage", "n_cells", "weighted_detection"]].round(4).to_string(index=False))

    print("\n== lineage x malignancy class, cohort census (one gene's rows; identical for all) ==")
    cen = (lin[(lin.gene == present[0]) & (lin.cell_class != "all")]
           .groupby(["lineage", "cell_class"]).n_cells.sum().unstack(fill_value=0))
    print(cen.to_string())
    print("\n== detection by lineage AND malignancy class, cohort-pooled ==")
    pooled2 = (lin[lin.cell_class != "all"].groupby(["gene", "lineage", "cell_class"])
               .apply(lambda x: pd.Series({
                   "n_cells": x.n_cells.sum(),
                   "weighted_detection": np.average(x.detection_fraction,
                                                    weights=x.n_cells)}),
                      include_groups=False).reset_index())
    pooled2.to_csv(out / "benchmark_detection_by_lineage_and_class.tsv", sep="\t", index=False)
    for gene in present:
        g = pooled2[(pooled2.gene == gene) & (pooled2.n_cells >= 100)].sort_values(
            "weighted_detection", ascending=False)
        print(f"\n{gene} (groups with >= 100 cells):")
        print(g[["lineage", "cell_class", "n_cells", "weighted_detection"]].round(4)
              .to_string(index=False))

    print("\n== histology and lesion association ==")
    for gene in present:
        g = d[d.gene == gene]
        if g.histology.notna().any():
            print(f"\n{gene} by histology:")
            print(g.groupby("histology").f_malignant.agg(["mean", "max", "size"]).round(4)
                  .to_string())
    print(f"\nwrote {out / 'benchmark_investigation_per_patient.tsv'} and "
          f"{out / 'benchmark_investigation_by_lineage.tsv'}")


if __name__ == "__main__":
    main()
