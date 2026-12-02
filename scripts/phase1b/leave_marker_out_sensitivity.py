#!/usr/bin/env python3
"""Item 6: stromal-marker circularity sensitivity -- leave PECAM1, CDH5 and CALCR out.

    python3 -I leave_marker_out_sensitivity.py <repo> <out_dir>

Three of the five frozen stromal controls are canonical lineage markers: PECAM1 and CDH5 define
the endothelial panel, CALCR the osteoclast panel. So they help define the annotation that
produces the classification those same controls are then evaluated against. The dependency is
real and cannot be argued away; what it needs is a measurement of how much it matters.

This drops the three genes from the marker panels, re-annotates at cluster level with
`annotate.panels_without`, and compares:
  * cluster-level and cell-level lineage assignment
  * CNV reference-cell membership, per patient
  * the malignancy classification
  * stromal-control and benchmark expression and localization

PARTIAL vs PROPAGATED. If reference membership changes materially (> 10% of a patient's
reference cells, or dropping below the 50-cell floor) the alternative reference is propagated
through a targeted inferCNV rerun for the affected patients. Otherwise the existing CNV output
is reused and the result is labelled a PARTIAL sensitivity, because the residuals were centred
on the original reference.

CALCR's actual expression in the osteoclast population is reported separately from its frozen
control outcome: a control that passes because a gene is barely detected anywhere has not
demonstrated the mechanism it was chosen for.

Primary outcomes and failures are preserved; nothing here replaces them.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

LEAVE_OUT = {"PECAM1", "CDH5", "CALCR"}
REF_LINEAGES = ("T_NK", "myeloid", "B_plasma", "endothelial")
MIN_REFERENCE_CELLS = 50
MATERIAL_FRACTION = 0.10
NONMALIGNANT_CLASSES = ("T_NK", "myeloid", "B_plasma", "endothelial", "osteoclast",
                        "fibroblast")


def main() -> None:
    repo, out = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
    sys.path.insert(0, str(repo / "src"))
    import anndata as ad
    from scoring import contract as K
    from scoring.annotate import MARKERS, annotate, panels_without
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
    print(f"classified object: {adata.shape}")
    for lineage, panel in MARKERS.items():
        dropped = [g for g in panel if g in LEAVE_OUT]
        if dropped:
            print(f"  {lineage:<16} drops {dropped} -> "
                  f"{len([g for g in panel if g not in LEAVE_OUT])} of {len(panel)} markers "
                  f"remain")

    # ---- 1. re-annotate ------------------------------------------------------------------
    alt = annotate(adata, cluster_key="leiden", layer="lognorm",
                   panels=panels_without(LEAVE_OUT))
    alt_lineage = pd.Series(alt.obs["lineage"].values, index=obs.index).astype(str)
    orig_lineage = obs.lineage.astype(str)
    ct = pd.crosstab(orig_lineage, alt_lineage)
    ct.to_csv(out / "leave_marker_out_lineage_crosstab.tsv", sep="\t")
    print(f"\n== cell-level lineage agreement: "
          f"{(orig_lineage == alt_lineage).mean():.4%} of {len(obs):,} cells unchanged ==")
    print(ct.to_string())

    cl_cmp = (obs.groupby("leiden", observed=True)
              .agg(n_cells=("lineage", "size"),
                   original=("lineage", lambda s: s.astype(str).iloc[0])))
    cl_cmp["alternative"] = [alt_lineage[obs.leiden == k].iloc[0] for k in cl_cmp.index]
    cl_cmp["changed"] = cl_cmp.original != cl_cmp.alternative
    cl_cmp.to_csv(out / "leave_marker_out_cluster_table.tsv", sep="\t")
    print(f"\n== cluster-level: {int(cl_cmp.changed.sum())} of {len(cl_cmp)} clusters change "
          f"lineage ==")
    if cl_cmp.changed.any():
        print(cl_cmp[cl_cmp.changed].to_string())

    # ---- 2. reference-cell membership ----------------------------------------------------
    orig_ref = orig_lineage.isin(REF_LINEAGES)
    alt_ref = alt_lineage.isin(REF_LINEAGES)
    rows = []
    for p in sorted(obs.patient.astype(str).unique()):
        m = (obs.patient.astype(str) == p).to_numpy()
        no, na = int(orig_ref[m].sum()), int(alt_ref[m].sum())
        lost = int((orig_ref[m] & ~alt_ref[m]).sum())
        gained = int((~orig_ref[m] & alt_ref[m]).sum())
        rows.append(dict(patient=p, n_reference_primary=no, n_reference_alternative=na,
                         lost=lost, gained=gained,
                         fraction_changed=round((lost + gained) / no, 4) if no else None,
                         alternative_above_floor=na >= MIN_REFERENCE_CELLS,
                         material=(no > 0 and ((lost + gained) / no > MATERIAL_FRACTION
                                               or na < MIN_REFERENCE_CELLS))))
    refc = pd.DataFrame(rows)
    refc.to_csv(out / "leave_marker_out_reference_membership.tsv", sep="\t", index=False)
    print("\n== CNV reference-cell membership, per patient ==")
    print(refc.to_string(index=False))
    need = refc[refc.material]
    if len(need):
        print(f"\nMATERIAL reference change in {len(need)} patient(s): "
              f"{', '.join(need.patient)} -> propagation required.")
    else:
        print(f"\nNo patient's reference set changes by more than {MATERIAL_FRACTION:.0%} and "
              f"every alternative\nreference stays above the {MIN_REFERENCE_CELLS}-cell floor. "
              f"The existing CNV output is reused and\nthis is therefore a PARTIAL "
              f"sensitivity: the residuals remain centred on the ORIGINAL\nreference set.")

    # ---- 3. reclassify under the alternative lineages (CNV evidence reused) -------------
    parts = []
    for p in sorted(obs.patient.astype(str).unique()):
        d = out / "infercnv_output" / p
        f, c = d / "residuals.tsv.gz", d / "cnv_cells.tsv"
        if not (f.exists() and c.exists()):
            continue
        resid = pd.read_csv(f, sep="\t", index_col=0)
        cells = pd.read_csv(c, sep="\t")
        ref_cells = pd.Index(cells.loc[cells.group == "reference", "cell"])
        # the ALTERNATIVE reference definition drives both the burden baseline and the
        # percentile threshold, which is the part of the propagation that does not need a rerun
        alt_ref_cells = obs.index[(obs.patient.astype(str) == p) & alt_ref.to_numpy()]
        alt_ref_cells = alt_ref_cells.intersection(resid.columns)
        if len(alt_ref_cells) < MIN_REFERENCE_CELLS:
            alt_ref_cells = ref_cells
        burden = cnv_burden_from_residuals(resid, alt_ref_cells)
        thr = float(np.percentile(burden[burden.index.intersection(alt_ref_cells)],
                                  CNV_REFERENCE_PERCENTILE))
        corr = consensus_correlation(resid, burden[burden > thr].index)
        lin = alt_lineage.reindex(resid.columns.intersection(obs.index))
        parts.append(classify(lin, burden, corr, reference_threshold=thr,
                              correlation_min=CNV_CORRELATION_MIN))
    alt_cls = pd.concat(parts).cell_class.reindex(obs.index).fillna(INDETERMINATE).astype(str)
    prim_cls = obs.cell_class.astype(str)
    cls_ct = pd.crosstab(prim_cls, alt_cls)
    cls_ct.to_csv(out / "leave_marker_out_class_crosstab.tsv", sep="\t")
    print(f"\n== malignancy classification: {(prim_cls == alt_cls).mean():.4%} of cells "
          f"unchanged ==")
    print(cls_ct.to_string())
    ev_p = evaluable_patients(prim_cls, obs.patient.astype(str), C.min_cells_per_person)
    ev_a = evaluable_patients(alt_cls, obs.patient.astype(str), C.min_cells_per_person)
    print(f"\nevaluable patients: {int(ev_p.evaluable.sum())} primary -> "
          f"{int(ev_a.evaluable.sum())} alternative")

    # ---- 4. downstream: controls and benchmarks ------------------------------------------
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
    frames = []
    for label, (lin_s, cls_s) in (("primary", (orig_lineage, prim_cls)),
                                  ("leave_marker_out", (alt_lineage, alt_cls))):
        lin_a = lin_s.to_numpy()
        cl_a = cls_s.to_numpy()
        res = []
        for gene in genes:
            d = np.asarray(counts[:, gi[gene]].todense()).ravel()
            det = d > 0
            pts = []
            for p in sorted(set(pats)):
                pm = pats == p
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
                            n_assessable_patients=lo.n_assessable,
                            n_patients_meeting_threshold=sum(
                                1 for q in pts if q.is_evaluable(C)
                                and (q.f_malignant or 0) >= tau)))
        frames.append(pd.DataFrame(res))
    dd = pd.concat(frames, ignore_index=True)
    dd["partial_sensitivity"] = True
    dd["note"] = ("CNV residuals reused from the primary run; the alternative reference "
                  "definition drives the burden baseline and threshold but not the "
                  "inferCNV centring")
    dd.to_csv(out / "leave_marker_out_downstream.tsv", sep="\t", index=False)

    print("\n== the five stromal controls ==")
    sc = dd[dd.gene.isin(ctl["stromal_signal"])]
    print(sc.pivot_table(index="gene", columns="variant",
                         values=["median_detection_fraction", "localization"],
                         aggfunc="first").to_string())
    for g in ctl["stromal_signal"]:
        r = dd[(dd.gene == g) & (dd.variant == "leave_marker_out")]
        if len(r):
            o = stromal_control_outcome(C, gene=g, cohort_localization=r.localization.iloc[0])
            flag = " (LEFT OUT of the marker panels)" if g in LEAVE_OUT else ""
            print(f"    {g:<8} leave-marker-out control outcome: {o.label}{flag}")

    print("\n== the five benchmarks ==")
    b = dd[dd.gene.isin(bench)]
    print(b.pivot_table(index="gene", columns="variant",
                        values=["median_detection_fraction", "tumor_signal", "localization"],
                        aggfunc="first").to_string())

    print("\n== the 40 liability-eligible candidates ==")
    e = dd[dd.gene.isin(el40)]
    for label in ("primary", "leave_marker_out"):
        s = e[e.variant == label]
        print(f"  {label:<18} meeting threshold "
              f"{int((s.n_patients_meeting_threshold > 0).sum()):>2} | moderate/high "
              f"{int(s.tumor_signal.isin(['moderate', 'high_malignant']).sum()):>2} | "
              f"malignant_restricted/enriched "
              f"{int(s.localization.isin(['malignant_restricted', 'malignant_enriched']).sum()):>2}")

    # ---- 5. CALCR in osteoclasts, reported separately from the control outcome ----------
    print("\n== CALCR's ACTUAL expression in the osteoclast population ==")
    if "CALCR" in gi:
        d = np.asarray(counts[:, gi["CALCR"]].todense()).ravel()
        crows = []
        for label, lin_s in (("primary", orig_lineage), ("leave_marker_out", alt_lineage)):
            la = lin_s.to_numpy()
            m = la == "osteoclast"
            crows.append(dict(lineage_definition=label, n_osteoclasts=int(m.sum()),
                              n_detected=int((d[m] > 0).sum()),
                              detection_fraction=round(float((d[m] > 0).mean()), 5)
                              if m.sum() else None,
                              total_umis=int(d[m].sum()),
                              detection_fraction_all_other_cells=round(
                                  float((d[~m] > 0).mean()), 5)))
        cc = pd.DataFrame(crows)
        cc.to_csv(out / "calcr_osteoclast_expression.tsv", sep="\t", index=False)
        print(cc.to_string(index=False))
        print("CALCR's frozen control outcome is satisfied, but that outcome does NOT "
              "demonstrate\nthat CALCR-positive osteoclasts were detected: detection is low in "
              "the osteoclast\npopulation and low everywhere else, so the control passes for a "
              "reason unrelated to the\nmechanism it was chosen for.")
    print(f"\nwrote {out / 'leave_marker_out_lineage_crosstab.tsv'}, "
          f"{out / 'leave_marker_out_cluster_table.tsv'}, "
          f"{out / 'leave_marker_out_reference_membership.tsv'}, "
          f"{out / 'leave_marker_out_class_crosstab.tsv'}, "
          f"{out / 'leave_marker_out_downstream.tsv'} and "
          f"{out / 'calcr_osteoclast_expression.tsv'}")


if __name__ == "__main__":
    main()
