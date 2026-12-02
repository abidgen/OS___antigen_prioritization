#!/usr/bin/env python3
"""Checks 1 and 2: doublet-assessment verification, and patient separation by population.

    python3 -I qc_verification.py <repo> <out_dir>

CHECK 1 -- doublets. Per-patient rates differ by two orders of magnitude (BC21: 2 of 5,454;
BC5: 1,640 of 17,719), so every input to Scrublet's decision is reported: cells submitted, the
expected rate used, the automatically selected score threshold, the observed and SIMULATED
score distributions, and the resulting count. Patients are NOT forced toward a common rate and
no QC rule is adjusted to make the proportions look reasonable -- a genuinely clean library
should show few doublets, and the diagnostic question is whether the threshold was chosen on a
bimodal simulated distribution or on a degenerate one.

CHECK 2 -- patient separation. A patient-dominated cluster cannot be attributed to tumour
biology by assumption. The same measure of patient concentration is therefore computed
separately for clearly NON-malignant populations (immune, endothelial) and for
malignancy-compatible populations.

What the comparison can and cannot show: if immune and endothelial cells also separate by
patient, then patient-specific clustering is NOT unique to malignant-compatible populations,
so the separation of mesenchymal cells is not by itself evidence of malignant biology. That is
the only conclusion available here. It does NOT establish that the separation is predominantly
technical -- genuine inter-patient biological differences (immune repertoire, activation state,
tissue of origin) and technical batch effects coexist in these data and this design cannot
apportion them. Depth and mitochondrial fraction are reported per cluster so that a depth
artefact is at least visible rather than inferred.

No integration is introduced here. Raw counts stay the basis for antigen expression.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

IMMUNE_ENDOTHELIAL = ("T_NK", "myeloid", "B_plasma", "endothelial")
MALIGNANCY_COMPATIBLE = ("osteoblastic", "chondroblastic", "fibroblast", "proliferating",
                         "uncertain", "myocyte_pericyte")


def main() -> None:
    repo = Path(sys.argv[1]).resolve()
    out = Path(sys.argv[2])
    sys.path.insert(0, str(repo / "src"))
    import anndata as ad

    # ---------------------------------------------------------------- check 1: doublets
    rows = []
    cache = out / "tumor_cache"
    for f in sorted(cache.glob("*_qc.h5ad")):
        patient = f.name.split("_")[0]
        a = ad.read_h5ad(f)
        s = a.uns.get("scrublet", {})
        params = s.get("parameters", {}) if hasattr(s, "get") else {}
        sim = np.asarray(s.get("doublet_scores_sim", [])) if hasattr(s, "get") else np.array([])
        thr = float(s["threshold"]) if hasattr(s, "get") and "threshold" in s else np.nan
        qc = json.loads(a.uns["qc_summary"])
        # The cached object holds ONLY retained cells, so its doublet column is all-False by
        # construction. The observed distribution must come from the pre-removal dump.
        dump = out / "doublet_scores" / f"{patient}.tsv.gz"
        if dump.exists():
            dd = pd.read_csv(dump, sep="\t")
            obs = dd.doublet_score.to_numpy()
            pred = int(dd.predicted_doublet.astype(bool).sum())
        else:
            obs = a.obs["doublet_score"].to_numpy()
            pred = int(qc["n_doublets_removed"])
        rows.append(dict(
            patient=patient,
            n_submitted=qc["n_after_qc"],
            n_retained=qc["n_retained"],
            expected_doublet_rate=params.get("expected_doublet_rate"),
            n_neighbors=params.get("n_neighbors"),
            sim_doublet_ratio=params.get("sim_doublet_ratio"),
            threshold=round(thr, 4) if np.isfinite(thr) else None,
            n_predicted_doublets=pred,
            predicted_fraction=round(pred / max(qc["n_after_qc"], 1), 4),
            scores_from="pre_removal_dump" if (out / "doublet_scores" /
                                               f"{patient}.tsv.gz").exists()
                         else "retained_cells_only",
            obs_score_median=round(float(np.median(obs)), 4),
            obs_score_p95=round(float(np.percentile(obs, 95)), 4),
            obs_score_max=round(float(obs.max()), 4),
            sim_score_median=round(float(np.median(sim)), 4) if sim.size else None,
            sim_score_p05=round(float(np.percentile(sim, 5)), 4) if sim.size else None,
            sim_score_p95=round(float(np.percentile(sim, 95)), 4) if sim.size else None,
            n_simulated=int(sim.size),
            frac_obs_above_threshold=round(float((obs > thr).mean()), 4)
            if np.isfinite(thr) else None,
            frac_sim_above_threshold=round(float((sim > thr).mean()), 4)
            if (sim.size and np.isfinite(thr)) else None,
            threshold_selection_ok=bool(np.isfinite(thr)),
            execution_ok=qc["doublet_detection_ok"],
            error=qc.get("doublet_error")))
    d = pd.DataFrame(rows)
    d.to_csv(out / "doublet_verification.tsv", sep="\t", index=False)
    print("== check 1: doublet assessment, per patient ==")
    print(d[["patient", "n_submitted", "expected_doublet_rate", "threshold",
             "n_predicted_doublets", "predicted_fraction", "obs_score_median",
             "obs_score_p95", "sim_score_median", "sim_score_p95",
             "threshold_selection_ok"]].to_string(index=False))
    print(f"\nall thresholds selected automatically: {bool(d.threshold_selection_ok.all())} | "
          f"all executions ok: {bool(d.execution_ok.all())}")
    print(f"predicted fraction ranges {d.predicted_fraction.min():.4f} - "
          f"{d.predicted_fraction.max():.4f} against an expected rate of "
          f"{d.expected_doublet_rate.iloc[0]}")
    print("\nDiagnostic reading: where the threshold sits above the simulated-score "
          "distribution's upper\ntail, few observed cells can exceed it, so a near-zero count "
          "reflects limited\nsimulated-doublet DETECTABILITY rather than a clean library. "
          "`frac_sim_above_threshold` is\nthe fraction of SIMULATED doublets the threshold "
          "would catch.\nThese counts are NOT proven lower bounds on true doublet abundance: "
          "both false negatives\n(real doublets retained) and false positives (singlets "
          "called) remain possible, which is why\nan independent method is run as a "
          "sensitivity rather than this being treated as settled.")
    print(d[["patient", "threshold", "sim_score_p95", "frac_sim_above_threshold",
             "frac_obs_above_threshold"]].to_string(index=False))
    above_p95 = d[d.threshold > d.sim_score_p95]
    print(f"\nthresholds ABOVE their own simulated p95: {len(above_p95)} of {len(d)} patients"
          f" ({', '.join(above_p95.patient)})")
    low = d[d.frac_sim_above_threshold < 0.5] if d.frac_sim_above_threshold.notna().all() else \
        d.iloc[0:0]
    if len(low):
        print(f"\nPatients whose threshold catches under half of the simulated doublets: "
              f"{', '.join(low.patient)}\n  -> limited detectability, so their counts are "
              f"uncertain in BOTH directions. No threshold is\n     adjusted: Scrublet's "
              f"automatic selection is the prespecified rule and overriding it per\n     "
              f"patient would be tuning. scDblFinder is run independently as the sensitivity.")

    # ---------------------------------------------------------------- check 2: separation
    adata = ad.read_h5ad(out / "tumor_annotated.h5ad")
    obs = adata.obs
    rows = []
    for name, lineages in (("immune_endothelial", IMMUNE_ENDOTHELIAL),
                           ("malignancy_compatible", MALIGNANCY_COMPATIBLE)):
        sub = obs[obs.lineage.isin(lineages)]
        if sub.empty:
            continue
        ct = pd.crosstab(sub.patient, sub.leiden)
        ct = ct.loc[:, ct.sum(axis=0) >= 50]           # clusters with enough cells to judge
        frac = ct.div(ct.sum(axis=0), axis=1)
        dom = frac.max(axis=0)
        # entropy-based concentration, 0 = one patient, 1 = spread evenly over 11
        p = frac.replace(0, np.nan)
        ent = -(p * np.log(p)).sum(axis=0) / np.log(len(ct.index))
        for cl in ct.columns:
            rows.append(dict(population=name, cluster=cl, n_cells=int(ct[cl].sum()),
                             max_patient_fraction=round(float(dom[cl]), 3),
                             dominant_patient=frac[cl].idxmax(),
                             patient_entropy=round(float(ent[cl]), 3),
                             n_patients_present=int((ct[cl] > 0).sum())))
    sep = pd.DataFrame(rows)
    sep.to_csv(out / "patient_separation_by_population.tsv", sep="\t", index=False)
    print("\n== check 2: patient concentration, non-malignant vs malignancy-compatible ==")
    summ = sep.groupby("population").agg(
        clusters=("cluster", "nunique"),
        median_max_patient_fraction=("max_patient_fraction", "median"),
        clusters_over_80pct=("max_patient_fraction", lambda s: int((s > 0.8).sum())),
        median_patient_entropy=("patient_entropy", "median"))
    print(summ.to_string())
    print("\nper-cluster detail:")
    print(sep.sort_values(["population", "max_patient_fraction"], ascending=[True, False])
          .to_string(index=False))

    # depth and mito per cluster, so a technical driver is visible
    tech = (obs.groupby("leiden", observed=True)
            .agg(n_cells=("patient", "size"),
                 median_umis=("total_counts", "median"),
                 median_genes=("n_genes_by_counts", "median"),
                 median_pct_mt=("pct_counts_mt", "median"),
                 max_patient_fraction=("patient", lambda s: s.value_counts(normalize=True).max()),
                 dominant_patient=("patient", lambda s: s.value_counts().idxmax()),
                 dominant_lineage=("lineage", lambda s: s.value_counts().idxmax()))
            .round(2).reset_index())
    tech.to_csv(out / "cluster_technical_profile.tsv", sep="\t", index=False)
    print("\n== cluster depth / mito profile (is patient dominance a depth artefact?) ==")
    print(tech.to_string(index=False))
    hi = tech[tech.max_patient_fraction > 0.8]
    lo = tech[tech.max_patient_fraction <= 0.8]
    if len(hi) and len(lo):
        print(f"\npatient-dominated clusters (n={len(hi)}): median UMIs "
              f"{hi.median_umis.median():,.0f}, median %mt {hi.median_pct_mt.median():.2f}")
        print(f"mixed clusters        (n={len(lo)}): median UMIs "
              f"{lo.median_umis.median():,.0f}, median %mt {lo.median_pct_mt.median():.2f}")

    # histology / lesion association
    clin = pd.read_csv(repo / "config" / "gse152048_clinical.tsv", sep="\t", comment="#")
    pcol = clin.columns[0]
    keep = [c for c in clin.columns if any(k in c.lower()
                                           for k in ("hist", "lesion", "site", "type"))]
    if keep:
        comp = pd.crosstab(obs.patient, obs.lineage)
        comp = comp.join(clin.set_index(pcol)[keep])
        comp.to_csv(out / "patient_lineage_with_clinical.tsv", sep="\t")
        print("\n== lineage composition with histology / lesion ==")
        print(comp.to_string())


if __name__ == "__main__":
    main()
