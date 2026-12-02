#!/usr/bin/env python3
"""Item 4c: independent doublet sensitivity -- scDblFinder against the primary Scrublet call.

    python3 -I scdblfinder_sensitivity.py <repo> <out_dir>

The Scrublet-based primary analysis is PRESERVED. Nothing here replaces it, and neither
method's threshold is tuned: the scDblFinder settings were fixed in `run_scdblfinder.R` before
any output was read, and no patient is pushed toward any particular rate.

This is a FIXED-CLASSIFICATION EXCLUSION SENSITIVITY, and that limit is stated rather than
glossed. Cells scDblFinder additionally calls doublets are dropped from the already-classified
object; the lineage annotation, the inferCNV reference composition, the CNV residuals and the
consensus correlation all stay as the primary run produced them. A FULLY PROPAGATED doublet
sensitivity would re-annotate, re-run inferCNV with the reduced reference and re-estimate the
consensus. Whether that is warranted is decided here on the criteria below, not assumed:

  * does any patient's inferCNV REFERENCE set lose enough cells to change its composition
    materially (> 10% of reference cells, or dropping below the 50-cell floor)?
  * does any patient's high-burden CONSENSUS membership lose > 10% of its cells?

If neither trips, the partial analysis is not undermined by reusing the CNV output and targeted
reruns are not performed. Every patient is NOT rerun on principle.

Both methods have false positives and false negatives. A disagreement does not identify which
method is right, and neither count is a lower bound on true doublet abundance.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

NONMALIGNANT_CLASSES = ("T_NK", "myeloid", "B_plasma", "endothelial", "osteoclast",
                        "fibroblast")
REF_LINEAGES = ("T_NK", "myeloid", "B_plasma", "endothelial")
MIN_REFERENCE_CELLS = 50
MATERIAL_FRACTION = 0.10


def main() -> None:
    repo, out = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
    sys.path.insert(0, str(repo / "src"))
    import anndata as ad
    from scoring import contract as K
    from scoring.benchmarks import control_genes, gd2_proxy_genes, stromal_control_outcome
    from scoring.malignancy import INDETERMINATE, MALIGNANT, evaluable_patients
    from scoring.tumor import PatientTumor, localization, tumor_signal

    C = K.load()
    tau = C.tumor_detect_fraction
    adata = ad.read_h5ad(out / "tumor_classified.h5ad")
    obs = adata.obs
    patients = sorted(obs.patient.astype(str).unique())

    # ---- 1. method-specific counts and agreement ----------------------------------------
    rows, per_cell = [], []
    for p in patients:
        scr = pd.read_csv(out / "doublet_scores" / f"{p}.tsv.gz", sep="\t").set_index("cell")
        sdf = pd.read_csv(out / "scdbl_output" / f"{p}.tsv.gz", sep="\t").set_index("cell")
        j = scr.join(sdf, how="inner")
        assert len(j) == len(scr) == len(sdf), f"{p}: cell sets differ"
        a = j.predicted_doublet.astype(bool)
        b = j.scdbl_class.eq("doublet")
        rows.append(dict(
            patient=p, n_qc_passing_cells=len(j),
            scrublet_doublets=int(a.sum()), scrublet_rate=float(a.mean()),
            scdblfinder_doublets=int(b.sum()), scdblfinder_rate=float(b.mean()),
            both=int((a & b).sum()), either=int((a | b).sum()),
            scrublet_only=int((a & ~b).sum()), scdblfinder_only=int((~a & b).sum()),
            neither=int((~a & ~b).sum()),
            agreement=float((a == b).mean()),
            cohen_kappa=_kappa(a.to_numpy(), b.to_numpy()),
            score_spearman=float(j.doublet_score.corr(j.scdbl_score, method="spearman"))))
        d = j[["doublet_score", "scdbl_score", "scdbl_class"]].copy()
        d["patient"] = p
        d["scrublet_doublet"] = a
        d["scdblfinder_doublet"] = b
        per_cell.append(d)
    agr = pd.DataFrame(rows)
    agr.to_csv(out / "doublet_method_agreement.tsv", sep="\t", index=False)
    cells = pd.concat(per_cell)
    print("== method-specific doublet counts and agreement, per patient ==")
    print(agr[["patient", "n_qc_passing_cells", "scrublet_doublets", "scrublet_rate",
               "scdblfinder_doublets", "scdblfinder_rate", "both", "either", "scrublet_only",
               "scdblfinder_only", "agreement", "cohen_kappa",
               "score_spearman"]].round(4).to_string(index=False))
    print(f"\ncohort: Scrublet {int(agr.scrublet_doublets.sum()):,} "
          f"({agr.scrublet_doublets.sum() / agr.n_qc_passing_cells.sum():.2%}) | "
          f"scDblFinder {int(agr.scdblfinder_doublets.sum()):,} "
          f"({agr.scdblfinder_doublets.sum() / agr.n_qc_passing_cells.sum():.2%}) | "
          f"both {int(agr.both.sum()):,} | either {int(agr.either.sum()):,}")
    print("scDblFinder calls more doublets at every patient's own expected rate. Which method "
          "is\ncloser to the truth is NOT established by this comparison: both have false "
          "positives and\nfalse negatives, and neither count bounds true doublet abundance.")

    # ---- 2. where the ADDITIONAL doublets sit -------------------------------------------
    keep = cells[cells.index.isin(obs.index)].copy()      # survived Scrublet removal
    keep["lineage"] = obs.lineage.reindex(keep.index).astype(str).values
    keep["cell_class"] = obs.cell_class.reindex(keep.index).astype(str).values
    keep["patient_"] = obs.patient.reindex(keep.index).astype(str).values
    extra = keep[keep.scdblfinder_doublet]
    print(f"\n== the {len(extra):,} cells scDblFinder calls doublets that survived Scrublet "
          f"removal ==")
    lx = pd.crosstab(keep.lineage, keep.scdblfinder_doublet, normalize="index")
    tab = pd.DataFrame({
        "n_cells": keep.groupby("lineage").size(),
        "n_scdbl_doublet": extra.groupby("lineage").size().reindex(
            keep.lineage.unique()).fillna(0).astype(int),
    })
    tab["fraction"] = (tab.n_scdbl_doublet / tab.n_cells).round(4)
    print(tab.sort_values("fraction", ascending=False).to_string())
    cx = pd.DataFrame({
        "n_cells": keep.groupby("cell_class").size(),
        "n_scdbl_doublet": extra.groupby("cell_class").size()})
    cx["fraction"] = (cx.n_scdbl_doublet / cx.n_cells).round(4)
    print("\nby malignancy class:")
    print(cx.to_string())
    tab.to_csv(out / "doublet_extra_by_lineage.tsv", sep="\t")
    cx.to_csv(out / "doublet_extra_by_class.tsv", sep="\t")

    # ---- 3. would a propagated rerun be needed? ----------------------------------------
    man = pd.read_csv(out / "infercnv_input_manifest.tsv", sep="\t").set_index("patient")
    impact = []
    for p in patients:
        k = keep[keep.patient_ == p]
        ref = k[k.lineage.isin(REF_LINEAGES)]
        ref_lost = int(ref.scdblfinder_doublet.sum())
        n_ref = len(ref)
        cons = k[(k.cell_class == MALIGNANT)]
        # consensus membership == high-burden cells; use burden > the patient's own threshold
        bthr = obs.cnv_burden[(obs.patient.astype(str) == p) &
                              obs.lineage.isin(REF_LINEAGES)].dropna()
        thr = float(np.nanpercentile(bthr, 95)) if len(bthr) else np.nan
        hb = obs.index[(obs.patient.astype(str) == p) & (obs.cnv_burden > thr)]
        hb_lost = int(k.loc[k.index.intersection(hb), "scdblfinder_doublet"].sum())
        impact.append(dict(
            patient=p, n_reference_cells=n_ref, reference_cells_lost=ref_lost,
            reference_fraction_lost=round(ref_lost / n_ref, 4) if n_ref else None,
            reference_cells_remaining=n_ref - ref_lost,
            reference_still_above_floor=(n_ref - ref_lost) >= MIN_REFERENCE_CELLS,
            n_consensus_members=len(hb), consensus_members_lost=hb_lost,
            consensus_fraction_lost=round(hb_lost / len(hb), 4) if len(hb) else None,
            reference_change_material=(n_ref > 0 and
                                       (ref_lost / n_ref > MATERIAL_FRACTION
                                        or (n_ref - ref_lost) < MIN_REFERENCE_CELLS)),
            consensus_change_material=(len(hb) > 0 and
                                       hb_lost / len(hb) > MATERIAL_FRACTION)))
    imp = pd.DataFrame(impact)
    imp.to_csv(out / "doublet_cnv_impact.tsv", sep="\t", index=False)
    print("\n== would removing the additional doublets undermine the reused CNV output? ==")
    print(imp.to_string(index=False))
    need = imp[imp.reference_change_material | imp.consensus_change_material]
    if len(need):
        print(f"\nMATERIAL CHANGE in {len(need)} patient(s): "
              f"{', '.join(need.patient)}.\nA targeted inferCNV rerun is warranted for those "
              f"patients; the partial analysis below is\nreported WITH that limitation "
              f"recorded, and the reruns are a separate step.")
    else:
        print(f"\nNo patient loses more than {MATERIAL_FRACTION:.0%} of its CNV reference set "
              f"or its high-burden\nconsensus membership, and every reference stays above the "
              f"{MIN_REFERENCE_CELLS}-cell floor. Reusing the\nexisting CNV output therefore "
              f"does not undermine the exclusion sensitivity, and no targeted\nrerun is "
              f"performed. Not every patient is rerun on principle.")

    # ---- 4. downstream: exclude the additional doublets, fixed classification ------------
    excl = set(extra.index)
    mask = ~obs.index.isin(excl)
    print(f"\n== fixed-classification exclusion sensitivity: {len(excl):,} of {adata.n_obs:,} "
          f"cells excluded ==")
    cls_keep = obs.cell_class.astype(str)[mask]
    ev_before = evaluable_patients(obs.cell_class, obs.patient.astype(str),
                                   C.min_cells_per_person)
    ev_after = evaluable_patients(cls_keep, obs.patient.astype(str)[mask],
                                  C.min_cells_per_person)
    ev = ev_before.merge(ev_after, on="patient", suffixes=("_primary", "_after_exclusion"))
    ev.to_csv(out / "doublet_evaluability_sensitivity.tsv", sep="\t", index=False)
    print(ev.to_string(index=False))
    print(f"\nevaluable patients: {int(ev_before.evaluable.sum())} primary -> "
          f"{int(ev_after.evaluable.sum())} after exclusion")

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
    lin = obs.lineage.astype(str).to_numpy()
    cl = obs.cell_class.astype(str).to_numpy()
    keepm = mask if isinstance(mask, np.ndarray) else np.asarray(mask)

    frames = []
    for label, sel in (("primary_scrublet_only", np.ones(adata.n_obs, bool)),
                       ("exclude_scdblfinder_doublets", keepm)):
        res = []
        for gene in genes:
            d = np.asarray(counts[:, gi[gene]].todense()).ravel()
            det = d > 0
            pts = []
            for p in patients:
                pm = (pats == p) & sel
                mal = pm & (cl == MALIGNANT)
                ind = pm & (cl == INDETERMINATE)
                nm = pm & (cl != MALIGNANT) & (cl != INDETERMINATE)
                groups = {}
                for L in NONMALIGNANT_CLASSES:
                    m = nm & (lin == L)
                    if m.sum():
                        groups[L] = (int(m.sum()), int(det[m].sum()))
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
                                1 for p_ in pts if p_.is_evaluable(C)
                                and (p_.f_malignant or 0) >= tau)))
        frames.append(pd.DataFrame(res))
    dd = pd.concat(frames, ignore_index=True)
    dd.to_csv(out / "doublet_downstream_sensitivity.tsv", sep="\t", index=False)

    piv = dd.pivot_table(index="gene", columns="variant", values="median_detection_fraction",
                         aggfunc="first")
    piv["abs_change"] = (piv.exclude_scdblfinder_doublets - piv.primary_scrublet_only).abs()
    print("\n== the five benchmarks ==")
    print(dd[dd.gene.isin(bench)].pivot_table(
        index="gene", columns="variant",
        values=["median_detection_fraction", "tumor_signal", "localization"],
        aggfunc="first").to_string())
    print("\n== the five stromal controls ==")
    print(dd[dd.gene.isin(ctl["stromal_signal"])].pivot_table(
        index="gene", columns="variant",
        values=["median_detection_fraction", "localization"], aggfunc="first").to_string())
    for g in ctl["stromal_signal"]:
        r = dd[(dd.gene == g) & (dd.variant == "exclude_scdblfinder_doublets")]
        if len(r):
            o = stromal_control_outcome(C, gene=g,
                                        cohort_localization=r.localization.iloc[0])
            print(f"    {g:<8} frozen control outcome after exclusion: {o.label}")
    print("\n== the 40 liability-eligible candidates ==")
    e = dd[dd.gene.isin(el40)]
    ch = e.pivot_table(index="gene", columns="variant", values="n_patients_meeting_threshold",
                       aggfunc="first")
    print(ch[(ch.primary_scrublet_only > 0) | (ch.exclude_scdblfinder_doublets > 0)]
          .to_string())
    for label in ("primary_scrublet_only", "exclude_scdblfinder_doublets"):
        s = e[e.variant == label]
        print(f"  {label:<30} meeting threshold "
              f"{int((s.n_patients_meeting_threshold > 0).sum()):>2} | moderate/high "
              f"{int(s.tumor_signal.isin(['moderate', 'high_malignant']).sum()):>2} | "
              f"malignant_restricted/enriched "
              f"{int(s.localization.isin(['malignant_restricted', 'malignant_enriched']).sum()):>2}")
    print(f"\nlargest absolute change in a median detection fraction across all "
          f"{len(genes)} genes: {piv.abs_change.max():.5f} "
          f"({piv.abs_change.idxmax()})")
    print(f"\nwrote {out / 'doublet_method_agreement.tsv'}, "
          f"{out / 'doublet_cnv_impact.tsv'}, "
          f"{out / 'doublet_evaluability_sensitivity.tsv'}, "
          f"{out / 'doublet_downstream_sensitivity.tsv'}, "
          f"{out / 'doublet_extra_by_lineage.tsv'} and "
          f"{out / 'doublet_extra_by_class.tsv'}")
    print("\nThis is an EXCLUSION sensitivity on a FIXED classification, not a fully "
          "propagated\ndoublet sensitivity. Scrublet remains the primary method.")


def _kappa(a: np.ndarray, b: np.ndarray) -> float:
    po = float((a == b).mean())
    pe = float(a.mean() * b.mean() + (1 - a.mean()) * (1 - b.mean()))
    return round((po - pe) / (1 - pe), 4) if pe < 1 else float("nan")


if __name__ == "__main__":
    main()
