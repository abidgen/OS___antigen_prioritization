#!/usr/bin/env python3
"""Item 4e: FULLY PROPAGATED doublet sensitivity for the targeted patients.

    python3 -I scdbl_propagated_sensitivity.py <repo> <out_dir>

`scdblfinder_sensitivity.py` is an exclusion sensitivity on a fixed classification: it drops the
additional scDblFinder doublets but reuses the primary CNV residuals. Two patients tripped the
prespecified criteria for that reuse being questionable -- BC16 (reference set loses 13.6% of
its cells) and BC5 (high-burden consensus loses 10.6% of its members) -- so inferCNV was rerun
for those two, and only those two, on the reduced cell set.

Here the rerun output is consumed: BC16 and BC5 are reclassified from their NEW residuals with
the NEW reference composition and a freshly estimated consensus, the other nine patients keep
their primary classification minus the additional doublets, and the downstream axes are
recomputed. That makes this variant propagated where propagation mattered and exclusion-only
where it did not, which is stated rather than smoothed over.

The Scrublet-based primary analysis is preserved. Nothing here replaces it.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

NONMALIGNANT_CLASSES = ("T_NK", "myeloid", "B_plasma", "endothelial", "osteoclast",
                        "fibroblast")
REF_LINEAGES = ("T_NK", "myeloid", "B_plasma", "endothelial")


def main() -> None:
    repo, out = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
    sys.path.insert(0, str(repo / "src"))
    import anndata as ad
    from scoring import contract as K
    from scoring.benchmarks import control_genes, gd2_proxy_genes, stromal_control_outcome
    from scoring.malignancy import (CNV_CORRELATION_MIN, CNV_REFERENCE_PERCENTILE,
                                    INDETERMINATE, MALIGNANT, NON_MALIGNANT, classify,
                                    cnv_burden_from_residuals, consensus_correlation,
                                    evaluable_patients)
    from scoring.tumor import PatientTumor, localization, tumor_signal

    C = K.load()
    tau = C.tumor_detect_fraction
    adata = ad.read_h5ad(out / "tumor_classified.h5ad")
    obs = adata.obs
    man = pd.read_csv(out / "infercnv_scdbl_input_manifest.tsv", sep="\t")
    rerun_pats = man.patient.astype(str).tolist()
    print(f"targeted reruns consumed for: {', '.join(rerun_pats)}")

    # additional doublets, all patients
    extra = set()
    for p in sorted(obs.patient.astype(str).unique()):
        sdf = pd.read_csv(out / "scdbl_output" / f"{p}.tsv.gz", sep="\t").set_index("cell")
        extra |= set(sdf.index[sdf.scdbl_class.eq("doublet")]) & set(obs.index)
    keep = ~obs.index.isin(extra)
    print(f"additional scDblFinder doublets among classified cells: {len(extra):,}")

    new_cls, rows = {}, []
    for p in rerun_pats:
        d = out / "infercnv_output_scdbl" / p
        f, c = d / "residuals.tsv.gz", d / "cnv_cells.tsv"
        if not (f.exists() and c.exists()):
            print(f"  {p}: rerun residuals missing -> cannot propagate; skipped")
            continue
        resid = pd.read_csv(f, sep="\t", index_col=0)
        cells = pd.read_csv(c, sep="\t")
        ref_cells = pd.Index(cells.loc[cells.group == "reference", "cell"])
        burden = cnv_burden_from_residuals(resid, ref_cells)
        thr = float(np.percentile(burden[burden.index.intersection(ref_cells)],
                                  CNV_REFERENCE_PERCENTILE))
        high = burden[burden > thr].index
        corr = consensus_correlation(resid, high)
        lin = obs.loc[resid.columns.intersection(obs.index), "lineage"]
        res = classify(lin, burden, corr, reference_threshold=thr,
                       correlation_min=CNV_CORRELATION_MIN)
        for cell in res.index:
            new_cls[cell] = res.loc[cell, "cell_class"]
        prim = obs.loc[obs.patient.astype(str) == p, "cell_class"].astype(str)
        prim_kept = prim[prim.index.isin(res.index)]
        vc = res.cell_class.value_counts()
        pvc = prim_kept.value_counts()
        rows.append(dict(
            patient=p, n_cells_rerun=len(res), n_reference_cells=len(ref_cells),
            burden_threshold=round(thr, 4), n_consensus_members=len(high),
            malignant_primary_same_cells=int(pvc.get(MALIGNANT, 0)),
            malignant_propagated=int(vc.get(MALIGNANT, 0)),
            non_malignant_primary_same_cells=int(pvc.get(NON_MALIGNANT, 0)),
            non_malignant_propagated=int(vc.get(NON_MALIGNANT, 0)),
            indeterminate_primary_same_cells=int(pvc.get(INDETERMINATE, 0)),
            indeterminate_propagated=int(vc.get(INDETERMINATE, 0)),
            cells_reclassified=int((prim_kept.reindex(res.index).astype(str)
                                    != res.cell_class.astype(str)).sum()),
            fraction_reclassified=round(float((prim_kept.reindex(res.index).astype(str)
                                               != res.cell_class.astype(str)).mean()), 4)))
        print(f"  {p}: {len(res):,} cells | reference {len(ref_cells):,} | "
              f"malignant {int(pvc.get(MALIGNANT, 0)):,} -> {int(vc.get(MALIGNANT, 0)):,} | "
              f"reclassified {rows[-1]['cells_reclassified']:,} "
              f"({rows[-1]['fraction_reclassified']:.2%})")
    pr = pd.DataFrame(rows)
    pr.to_csv(out / "scdbl_propagated_per_patient.tsv", sep="\t", index=False)

    prop = obs.cell_class.astype(str).copy()
    for cell, v in new_cls.items():
        if cell in prop.index:
            prop[cell] = v

    ctl = control_genes(C)
    bench = [b["gene"] for b in C.benchmarks["benchmarks"]]
    dec = pd.read_csv(out / "liability_candidate_decisions.tsv", sep="\t")
    el40 = sorted(dec[dec.decision == "eligible_for_exploratory_ranking"].gene)
    genes = [g for g in dict.fromkeys(bench + list(ctl["stromal_signal"])
                                      + list(ctl["normal_tissue_liability"]) + el40
                                      + list(gd2_proxy_genes(C))) if g in adata.var_names]
    counts = adata.layers["counts"]
    counts = counts.tocsc() if sp.issparse(counts) else sp.csc_matrix(counts)
    gi = {g: adata.var_names.get_loc(g) for g in genes}
    pats = obs.patient.astype(str).to_numpy()
    lin_a = obs.lineage.astype(str).to_numpy()
    keepm = np.asarray(keep)

    frames = []
    for label, (cls_s, sel) in (
            ("primary_scrublet_only", (obs.cell_class.astype(str), np.ones(adata.n_obs, bool))),
            ("exclusion_only_fixed_classification", (obs.cell_class.astype(str), keepm)),
            ("propagated_targeted_reruns", (prop, keepm))):
        cl_a = cls_s.to_numpy()
        res = []
        for gene in genes:
            dvec = np.asarray(counts[:, gi[gene]].todense()).ravel()
            det = dvec > 0
            pts = []
            for p in sorted(set(pats)):
                pm = (pats == p) & sel
                mal = pm & (cl_a == MALIGNANT)
                ind = pm & (cl_a == INDETERMINATE)
                nm = pm & (cl_a != MALIGNANT) & (cl_a != INDETERMINATE)
                groups = {}
                for L in NONMALIGNANT_CLASSES:
                    mm = nm & (lin_a == L)
                    if mm.sum():
                        groups[L] = (int(mm.sum()), int(det[mm].sum()))
                pts.append(PatientTumor(gene=gene, patient=p, n_malignant=int(mal.sum()),
                                        n_malignant_detected=int(det[mal].sum()),
                                        gene_measured=True, nonmalignant=groups,
                                        n_indeterminate=int(ind.sum())))
            ts = tumor_signal(pts, C, gene=gene)
            lo = localization(pts, C, gene=gene)
            res.append(dict(variant=label, gene=gene, tumor_signal=ts.label,
                            localization=lo.cohort_call,
                            median_detection_fraction=ts.median_f,
                            n_evaluable_patients=ts.n_evaluable,
                            n_patients_meeting_threshold=sum(
                                1 for q in pts if q.is_evaluable(C)
                                and (q.f_malignant or 0) >= tau)))
        frames.append(pd.DataFrame(res))
    dd = pd.concat(frames, ignore_index=True)
    dd.to_csv(out / "scdbl_propagated_downstream.tsv", sep="\t", index=False)

    evp = evaluable_patients(obs.cell_class.astype(str), obs.patient.astype(str),
                             C.min_cells_per_person)
    evq = evaluable_patients(prop[keepm], obs.patient.astype(str)[keepm],
                             C.min_cells_per_person)
    print(f"\nevaluable patients: {int(evp.evaluable.sum())} primary -> "
          f"{int(evq.evaluable.sum())} fully propagated")
    print(f"cohort classes, propagated + exclusion: "
          f"{prop[keepm].value_counts().to_dict()}")

    print("\n== the five benchmarks across the three variants ==")
    print(dd[dd.gene.isin(bench)].pivot_table(
        index="gene", columns="variant",
        values=["median_detection_fraction", "tumor_signal", "localization"],
        aggfunc="first").to_string())
    print("\n== the five stromal controls ==")
    sc = dd[dd.gene.isin(ctl["stromal_signal"])]
    print(sc.pivot_table(index="gene", columns="variant",
                         values=["median_detection_fraction", "localization"],
                         aggfunc="first").to_string())
    for g in ctl["stromal_signal"]:
        r = dd[(dd.gene == g) & (dd.variant == "propagated_targeted_reruns")]
        if len(r):
            o = stromal_control_outcome(C, gene=g, cohort_localization=r.localization.iloc[0])
            print(f"    {g:<8} control outcome, fully propagated: {o.label}")
    print("\n== the 40 liability-eligible candidates ==")
    e = dd[dd.gene.isin(el40)]
    for label in dd.variant.unique():
        s = e[e.variant == label]
        print(f"  {label:<36} meeting threshold "
              f"{int((s.n_patients_meeting_threshold > 0).sum()):>2} | moderate/high "
              f"{int(s.tumor_signal.isin(['moderate', 'high_malignant']).sum()):>2} | "
              f"malignant_restricted/enriched "
              f"{int(s.localization.isin(['malignant_restricted', 'malignant_enriched']).sum()):>2}")
    piv = dd.pivot_table(index="gene", columns="variant",
                         values="median_detection_fraction", aggfunc="first")
    ch = (piv.propagated_targeted_reruns - piv.primary_scrublet_only).abs()
    print(f"\nlargest absolute change in a median detection fraction, fully propagated vs "
          f"primary:\n  {ch.max():.5f} ({ch.idxmax()})")
    print(f"\nwrote {out / 'scdbl_propagated_per_patient.tsv'} and "
          f"{out / 'scdbl_propagated_downstream.tsv'}")
    print("\nScrublet remains the primary method; this is the fully propagated SENSITIVITY.")


if __name__ == "__main__":
    main()
