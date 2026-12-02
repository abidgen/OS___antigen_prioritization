#!/usr/bin/env python3
"""Item 5: downstream consequences of every malignancy-classification variant.

    python3 -I classification_downstream_sensitivity.py <repo> <out_dir>

`malignancy_sensitivity.tsv` reported how CELL COUNTS move under the prespecified grid. That is
not the question that matters: what matters is whether the benchmarks, the stromal controls and
the 40 liability-eligible candidates change their expression and localization calls. This
script carries each variant all the way through.

CONSENSUS MEMBERSHIP IS PROPAGATED. The earlier grid reused the primary consensus correlation,
which was computed against the high-burden set defined at the p95 reference threshold -- so a
p90 or p99 row was a FIXED-CONSENSUS sensitivity, not a fully propagated one. Here the
high-burden set is recomputed per patient at each percentile and the leave-one-out consensus
correlation is recomputed against it, so a percentile change propagates into both the
membership and the correlation. The fixed-consensus numbers are preserved alongside, and the
difference between them is reported.

Variants (all prespecified; the primary is never replaced and is NOT chosen by how any
benchmark performs):
  * primary                      reference p95, correlation >= 0.30
  * reference p90, p99           at correlation 0.30
  * correlation 0.20, 0.40       at reference p95
  * strict_named_lineage_plus_cnv   malignant requires a NAMED malignancy-compatible lineage
  * marker_only_NO_cnv              lineage alone -- NO CNV EVIDENCE AT ALL, labelled as such

Indeterminate cells are excluded from both numerator and denominator of the malignant detection
fraction in every variant, exactly as in the primary analysis.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

NONMALIGNANT_CLASSES = ("T_NK", "myeloid", "B_plasma", "endothelial", "osteoclast",
                        "fibroblast")


def load_residuals(d: Path):
    f, c = d / "residuals.tsv.gz", d / "cnv_cells.tsv"
    if not (f.exists() and c.exists()):
        return None, None
    resid = pd.read_csv(f, sep="\t", index_col=0)
    cells = pd.read_csv(c, sep="\t")
    return resid, pd.Index(cells.loc[cells.group == "reference", "cell"])


def axes_for(obs: pd.DataFrame, classes: pd.Series, counts, gi, genes, C, tau):
    """Tumour signal + localization + continuous fractions for one classification variant."""
    from scoring.malignancy import INDETERMINATE, MALIGNANT
    from scoring.tumor import PatientTumor, localization, tumor_signal
    patients = obs.patient.astype(str).to_numpy()
    lineage = obs.lineage.astype(str).to_numpy()
    cls = classes.reindex(obs.index).astype(str).to_numpy()
    rows = []
    for gene in genes:
        d = np.asarray(counts[:, gi[gene]].todense()).ravel()
        det = d > 0
        pts, cont = [], []
        for patient in sorted(set(patients)):
            pm = patients == patient
            mal = pm & (cls == MALIGNANT)
            indet = pm & (cls == INDETERMINATE)
            nonmal = pm & (cls != MALIGNANT) & (cls != INDETERMINATE)
            groups = {}
            for lin in NONMALIGNANT_CLASSES:
                m = nonmal & (lineage == lin)
                if m.sum():
                    groups[lin] = (int(m.sum()), int(det[m].sum()))
            pts.append(PatientTumor(gene=gene, patient=patient, n_malignant=int(mal.sum()),
                                    n_malignant_detected=int(det[mal].sum()),
                                    gene_measured=True, nonmalignant=groups,
                                    n_indeterminate=int(indet.sum())))
            cont.append((int(mal.sum()), int(det[mal].sum()), int(nonmal.sum()),
                         int(det[nonmal].sum()), int(indet.sum()), int(det[indet].sum())))
        ts = tumor_signal(pts, C, gene=gene)
        loc = localization(pts, C, gene=gene)
        nm_c = sum(c[2] for c in cont); nm_d = sum(c[3] for c in cont)
        id_c = sum(c[4] for c in cont); id_d = sum(c[5] for c in cont)
        ml_c = sum(c[0] for c in cont); ml_d = sum(c[1] for c in cont)
        rows.append(dict(
            gene=gene, tumor_signal=ts.label, localization=loc.cohort_call,
            median_detection_fraction=ts.median_f, n_evaluable_patients=ts.n_evaluable,
            n_patients_meeting_threshold=sum(
                1 for p in pts if p.is_evaluable(C) and (p.f_malignant or 0) >= tau),
            n_assessable_patients=loc.n_assessable,
            pooled_malignant_detection_fraction=(ml_d / ml_c) if ml_c else None,
            pooled_nonmalignant_detection_fraction=(nm_d / nm_c) if nm_c else None,
            pooled_indeterminate_detection_fraction=(id_d / id_c) if id_c else None,
            n_malignant_cells=ml_c, n_nonmalignant_cells=nm_c, n_indeterminate_cells=id_c))
    return pd.DataFrame(rows)


def main() -> None:
    repo, out = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
    sys.path.insert(0, str(repo / "src"))
    import anndata as ad
    from scoring import contract as K
    from scoring.benchmarks import control_genes, gd2_proxy_genes
    from scoring.malignancy import (CNV_CORRELATION_MIN, CNV_REFERENCE_PERCENTILE,
                                    INDETERMINATE, MALIGNANT, NON_MALIGNANT, classify,
                                    cnv_burden_from_residuals, consensus_correlation,
                                    evaluable_patients, marker_only_classification)

    C = K.load()
    tau = C.tumor_detect_fraction
    adata = ad.read_h5ad(out / "tumor_classified.h5ad")
    obs = adata.obs
    patients_all = obs.patient.astype(str)
    ref_mask = obs.lineage.isin(("T_NK", "myeloid", "B_plasma", "endothelial"))

    ctl = control_genes(C)
    bench = [b["gene"] for b in C.benchmarks["benchmarks"]]
    dec = pd.read_csv(out / "liability_candidate_decisions.tsv", sep="\t")
    el40 = sorted(dec[dec.decision == "eligible_for_exploratory_ranking"].gene)
    genes = [g for g in dict.fromkeys(bench + list(ctl["stromal_signal"])
                                      + list(ctl["normal_tissue_liability"])
                                      + el40 + list(gd2_proxy_genes(C)))
             if g in adata.var_names]
    print(f"carrying {len(genes)} genes through each variant "
          f"({len(bench)} benchmarks, {len(ctl['stromal_signal'])} stromal controls, "
          f"{len([g for g in el40 if g in adata.var_names])} of the 40 eligible)")
    counts = adata.layers["counts"]
    counts = counts.tocsc() if sp.issparse(counts) else sp.csc_matrix(counts)
    gi = {g: adata.var_names.get_loc(g) for g in genes}

    # ---- propagated variants: recompute burden threshold AND consensus per patient -------
    variants, prop_rows = {}, []
    grid = [(CNV_REFERENCE_PERCENTILE, CNV_CORRELATION_MIN), (90.0, 0.3), (99.0, 0.3),
            (CNV_REFERENCE_PERCENTILE, 0.2), (CNV_REFERENCE_PERCENTILE, 0.4)]
    cache = {}
    for pct, cmin in grid:
        name = f"burden_p{pct:g}_corr{cmin}"
        parts = []
        for pat in sorted(set(patients_all)):
            d = out / "infercnv_output" / pat
            if pat not in cache:
                cache[pat] = load_residuals(d)
            resid, ref_cells = cache[pat]
            if resid is None:
                continue
            m = patients_all == pat
            if len(ref_cells) == 0:
                ref_cells = obs.index[m & ref_mask]
            burden = cnv_burden_from_residuals(resid, ref_cells)
            thr = float(np.percentile(burden[burden.index.intersection(ref_cells)], pct))
            high = burden[burden > thr].index                 # PROPAGATED membership
            corr = consensus_correlation(resid, high)         # recomputed against it
            lin = obs.loc[resid.columns.intersection(obs.index), "lineage"]
            parts.append(classify(lin, burden, corr, reference_threshold=thr,
                                  correlation_min=cmin))
            if name == f"burden_p{CNV_REFERENCE_PERCENTILE:g}_corr{CNV_CORRELATION_MIN}":
                pass
            prop_rows.append(dict(variant=name, patient=pat, burden_threshold=round(thr, 4),
                                  n_high_burden_consensus_members=len(high),
                                  n_reference_cells=len(ref_cells)))
        res = pd.concat(parts)
        cl = res.cell_class.reindex(obs.index).fillna(INDETERMINATE)
        variants[name] = cl
        print(f"  {name:<22} malignant {int((cl == MALIGNANT).sum()):>6,} "
              f"nonmal {int((cl == NON_MALIGNANT).sum()):>6,} "
              f"indet {int((cl == INDETERMINATE).sum()):>6,}")
    pd.DataFrame(prop_rows).to_csv(out / "classification_consensus_propagation.tsv", sep="\t",
                                   index=False)

    primary_name = f"burden_p{CNV_REFERENCE_PERCENTILE:g}_corr{CNV_CORRELATION_MIN}"
    agree = (variants[primary_name].astype(str) == obs.cell_class.astype(str)).mean()
    print(f"\npropagated primary reproduces the stored primary classification for "
          f"{agree:.4%} of cells\n(it must be exact: the primary run already recomputed the "
          f"consensus at p95)")

    strict = obs.cell_class.astype(str).copy()
    strict[(strict == MALIGNANT) & (obs.lineage.astype(str) == "uncertain")] = INDETERMINATE
    variants["strict_named_lineage_plus_cnv"] = strict
    variants["marker_only_NO_cnv"] = marker_only_classification(obs.lineage).astype(str)

    # ---- the fixed-consensus comparison, to quantify what propagation changed ------------
    fixed = {}
    for pct, cmin in [(90.0, 0.3), (99.0, 0.3)]:
        parts = []
        for pat in sorted(set(patients_all)):
            m = patients_all == pat
            b = obs.cnv_burden[m & ref_mask].dropna()
            if b.empty:
                continue
            thr = float(np.nanpercentile(b, pct))
            parts.append(classify(obs.lineage[m], obs.cnv_burden[m], obs.cnv_correlation[m],
                                  reference_threshold=thr, correlation_min=cmin))
        cl = pd.concat(parts).cell_class.reindex(obs.index).fillna(INDETERMINATE)
        fixed[f"burden_p{pct:g}_corr{cmin}"] = cl

    # ---- downstream consequences ---------------------------------------------------------
    frames, summary = [], []
    for name, cl in variants.items():
        ev = evaluable_patients(cl, patients_all, C.min_cells_per_person)
        ax = axes_for(obs, cl, counts, gi, genes, C, tau)
        ax.insert(0, "variant", name)
        ax["is_primary"] = (name == primary_name)
        ax["has_cnv_evidence"] = (name != "marker_only_NO_cnv")
        ax["consensus"] = ("propagated" if name.startswith("burden_")
                           else "inherited_from_primary")
        frames.append(ax)
        vc = cl.value_counts()
        summary.append(dict(
            variant=name, consensus=ax.consensus.iloc[0],
            malignant=int(vc.get(MALIGNANT, 0)),
            non_malignant=int(vc.get(NON_MALIGNANT, 0)),
            indeterminate=int(vc.get(INDETERMINATE, 0)),
            evaluable_patients=int(ev.evaluable.sum()),
            evaluable_patient_ids=";".join(ev.loc[ev.evaluable, "patient"].astype(str)),
            is_primary=(name == primary_name), has_cnv_evidence=(name != "marker_only_NO_cnv"),
            n_benchmarks_high_malignant=int(
                ax[(ax.gene.isin(bench)) & (ax.tumor_signal == "high_malignant")].shape[0]),
            n_benchmarks_malignant_restricted_or_enriched=int(
                ax[(ax.gene.isin(bench)) & (ax.localization.isin(
                    ["malignant_restricted", "malignant_enriched"]))].shape[0]),
            n_stromal_controls_failing=int(
                ax[(ax.gene.isin(ctl["stromal_signal"])) & (ax.localization.isin(
                    ["malignant_restricted", "malignant_enriched"]))].shape[0]),
            n_eligible40_meeting_threshold=int(
                ax[(ax.gene.isin(el40)) & (ax.n_patients_meeting_threshold > 0)].shape[0]),
            n_eligible40_moderate_or_high=int(
                ax[(ax.gene.isin(el40)) & (ax.tumor_signal.isin(
                    ["moderate", "high_malignant"]))].shape[0])))
    allax = pd.concat(frames, ignore_index=True)
    allax.to_csv(out / "classification_downstream_sensitivity.tsv", sep="\t", index=False)
    s = pd.DataFrame(summary)
    s.to_csv(out / "classification_downstream_summary.tsv", sep="\t", index=False)

    print("\n== per-variant summary ==")
    print(s[["variant", "consensus", "malignant", "non_malignant", "indeterminate",
             "evaluable_patients", "n_benchmarks_high_malignant",
             "n_benchmarks_malignant_restricted_or_enriched", "n_stromal_controls_failing",
             "n_eligible40_meeting_threshold",
             "n_eligible40_moderate_or_high"]].to_string(index=False))

    print("\n== propagated vs fixed-consensus cell counts ==")
    for name, cl in fixed.items():
        pv = variants[name]
        print(f"  {name:<20} fixed malignant {int((cl == MALIGNANT).sum()):>6,} | "
              f"propagated {int((pv == MALIGNANT).sum()):>6,} | "
              f"cells differing {int((cl.astype(str) != pv.astype(str)).sum()):>6,}")
    print("The p90/p99 rows of malignancy_sensitivity.tsv are FIXED-CONSENSUS; the rows here "
          "are\npropagated. Both are kept.")

    print("\n== the five benchmarks under every variant ==")
    b = allax[allax.gene.isin(bench)]
    print(b.pivot_table(index="gene", columns="variant", values="median_detection_fraction",
                        aggfunc="first").round(4).to_string())
    print("\n  tumor_signal:")
    print(b.pivot_table(index="gene", columns="variant", values="tumor_signal",
                        aggfunc="first").to_string())
    print("\n  localization:")
    print(b.pivot_table(index="gene", columns="variant", values="localization",
                        aggfunc="first").to_string())

    print("\n== the five stromal controls under every variant (localization) ==")
    sc = allax[allax.gene.isin(ctl["stromal_signal"])]
    print(sc.pivot_table(index="gene", columns="variant", values="localization",
                         aggfunc="first").to_string())
    print("\n  pooled malignant detection fraction:")
    print(sc.pivot_table(index="gene", columns="variant",
                         values="pooled_malignant_detection_fraction",
                         aggfunc="first").round(4).to_string())

    print("\n== the 40 eligible candidates: how many meet the threshold, per variant ==")
    print(s[["variant", "n_eligible40_meeting_threshold",
             "n_eligible40_moderate_or_high"]].to_string(index=False))
    e = allax[(allax.gene.isin(el40)) & (allax.n_patients_meeting_threshold > 0)]
    print("\n  the genes that ever meet it:")
    print(e[["variant", "gene", "median_detection_fraction", "n_patients_meeting_threshold",
             "tumor_signal", "localization"]].round(4).to_string(index=False))
    print(f"\nwrote {out / 'classification_downstream_sensitivity.tsv'}, "
          f"{out / 'classification_downstream_summary.tsv'} and "
          f"{out / 'classification_consensus_propagation.tsv'}")
    print("\nThe primary classification is NOT selected by any of these downstream numbers.")


if __name__ == "__main__":
    main()
