"""Step 4: lineage annotation for the tumor single-cell data, kept separate from malignancy.

Lineage identity and malignancy are DIFFERENT questions and this module answers only the first.
A mesenchymal or osteoblastic call here is a candidate for malignancy, never a malignancy call:
in an osteosarcoma those programs are shared between tumor and reactive stroma, and only the
CNV evidence in `malignancy.py` separates them.

Marker panels are canonical lineage markers. None of the five benchmark genes, eleven control
genes or 40 liability-eligible candidates is used to define a lineage, so no annotation can be
circular with respect to a candidate's outcome. The two exceptions are flagged explicitly:
`PECAM1`/`CDH5` (endothelial) and `CALCR` (osteoclast) are also frozen stromal controls. They
are canonical lineage markers first, and the controls are evaluated on a different axis
(localization of expression), but the dependency is recorded rather than hidden.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

# Lineage markers only. `is_control` marks genes that are also frozen stromal controls.
MARKERS: dict[str, list[str]] = {
    "T_NK": ["CD3D", "CD3E", "CD2", "TRAC", "TRBC2", "IL7R", "NKG7", "GNLY", "KLRD1", "CCL5"],
    "myeloid": ["LYZ", "CD68", "CD14", "AIF1", "FCGR3A", "ITGAM", "CSF1R", "TYROBP", "FCER1G",
                "C1QA", "C1QB"],
    "B_plasma": ["MS4A1", "CD79A", "CD79B", "BANK1", "JCHAIN", "MZB1", "IGHG1", "DERL3"],
    "endothelial": ["PECAM1", "VWF", "CDH5", "EGFL7", "CLDN5", "RAMP2", "PLVAP"],
    "osteoclast": ["ACP5", "CTSK", "MMP9", "CALCR", "ATP6V0D2", "SIGLEC15", "DCSTAMP"],
    "fibroblast": ["DCN", "LUM", "COL1A2", "COL3A1", "PDGFRA", "FBLN1", "MGP"],
    # ALPL is deliberately ABSENT although it is a canonical osteoblast marker: it is a frozen
    # benchmark gene, and using it to define the osteoblastic lineage would make that lineage's
    # annotation circular with respect to ALPL's own tumor-axis outcome.
    # tests/test_engine_malignancy.py enforces that no benchmark gene appears in any panel.
    "osteoblastic": ["RUNX2", "SP7", "IBSP", "COL1A1", "SPP1", "SATB2", "CDH11", "MEF2C"],
    "chondroblastic": ["ACAN", "SOX9", "COL2A1", "COL9A1", "COL11A1"],
    "proliferating": ["MKI67", "TOP2A", "PCNA", "CCNB1", "BIRC5"],
    "myocyte_pericyte": ["ACTA2", "RGS5", "MYL9", "TAGLN", "NOTCH3"],
}

# lineages that may be used as a CNV reference (not of tumor lineage, not multinucleated)
REFERENCE_LINEAGES = ("T_NK", "myeloid", "B_plasma", "endothelial")
# lineages that are candidates for malignancy (tumor-compatible mesenchymal programs)
# `uncertain` is listed DELIBERATELY: a cluster whose marker margin is too small to name is
# ambiguous, not non-malignant, so it must remain eligible for a malignant call that CNV
# evidence then has to earn. Excluding it would silently discard 26% of this cohort's cells
# (92% of BC11) from the malignant set on a marker-panel technicality. How much of the final
# malignant set rests on CNV evidence WITHOUT positive lineage support is reported per patient.
MALIGNANCY_CANDIDATE_LINEAGES = ("osteoblastic", "chondroblastic", "fibroblast", "other",
                                 "proliferating", "uncertain", "myocyte_pericyte")
ALSO_STROMAL_CONTROLS = {"PECAM1", "CDH5", "CALCR"}


@dataclass(frozen=True)
class AnnotationResult:
    obs: pd.DataFrame            # per cell: lineage, score columns, confidence
    cluster_table: pd.DataFrame  # per cluster: scores, assigned lineage, margin
    marker_coverage: pd.DataFrame


def panels_without(genes: set[str]) -> dict[str, list[str]]:
    """The marker panels with specific genes removed, for the leave-marker-out check.

    Three frozen stromal controls (PECAM1, CDH5, CALCR) are canonical lineage markers, so they
    help define the lineage annotation that feeds the classification those same controls are
    then evaluated against. That dependency cannot be wished away; what it needs is a
    sensitivity check, which this supports: drop them, re-annotate, re-classify, and see whether
    the controls' localization outcomes move.
    """
    return {k: [g for g in v if g not in genes] for k, v in MARKERS.items()}


def score_markers(adata, layer: str = "lognorm", panels: dict | None = None) -> pd.DataFrame:
    """Mean z-scored expression of each panel per cell, computed on log-normalized data.

    z-scoring is per gene across cells, so a panel's score is comparable between panels of
    different size and baseline expression.
    """
    X = adata.layers[layer] if layer in adata.layers else adata.X
    panels = MARKERS if panels is None else panels
    present = {k: [g for g in v if g in adata.var_names] for k, v in panels.items()}
    scores = {}
    for lineage, genes in present.items():
        if not genes:
            scores[lineage] = np.zeros(adata.n_obs)
            continue
        idx = [adata.var_names.get_loc(g) for g in genes]
        sub = X[:, idx]
        sub = np.asarray(sub.todense()) if hasattr(sub, "todense") else np.asarray(sub)
        mu, sd = sub.mean(axis=0), sub.std(axis=0)
        sd[sd == 0] = 1.0
        scores[lineage] = ((sub - mu) / sd).mean(axis=1)
    return pd.DataFrame(scores, index=adata.obs_names)


def annotate(adata, cluster_key: str = "leiden", layer: str = "lognorm",
             min_margin: float = 0.15, panels: dict | None = None) -> AnnotationResult:
    """Assign one lineage per CLUSTER (not per cell), then propagate to cells.

    Cluster-level assignment is deliberate: per-cell marker scores in droplet data are noisy and
    ambient RNA pushes individual cells across panels, while a cluster's mean is stable. The
    cost is that a cluster mixing two lineages gets one label; that is why `margin` (the gap
    between the best and second-best panel) is reported and a cluster below `min_margin` is
    labelled `uncertain` rather than forced.
    """
    scores = score_markers(adata, layer=layer, panels=panels)
    scores[cluster_key] = adata.obs[cluster_key].values
    per_cluster = scores.groupby(cluster_key, observed=True).mean()

    ranked = per_cluster.apply(lambda r: r.sort_values(ascending=False), axis=1)
    best = per_cluster.idxmax(axis=1)
    top2 = per_cluster.apply(lambda r: r.nlargest(2).values, axis=1)
    margin = top2.apply(lambda v: float(v[0] - v[1]) if len(v) > 1 else float(v[0]))
    assigned = best.where(margin >= min_margin, "uncertain")
    # a cluster whose best score is not positive has no lineage evidence at all
    assigned = assigned.where(per_cluster.max(axis=1) > 0, "other")

    cluster_table = per_cluster.copy()
    cluster_table["assigned_lineage"] = assigned
    cluster_table["margin"] = margin
    cluster_table["best_score"] = per_cluster.max(axis=1)
    cluster_table["n_cells"] = adata.obs[cluster_key].value_counts().reindex(
        per_cluster.index).values
    cluster_table["reference_eligible"] = cluster_table.assigned_lineage.isin(REFERENCE_LINEAGES)
    cluster_table["malignancy_candidate"] = cluster_table.assigned_lineage.isin(
        MALIGNANCY_CANDIDATE_LINEAGES)

    obs = pd.DataFrame(index=adata.obs_names)
    obs["lineage"] = adata.obs[cluster_key].map(assigned).values
    obs["lineage_margin"] = adata.obs[cluster_key].map(margin).values
    obs["lineage_confidence"] = pd.cut(
        obs.lineage_margin, bins=[-np.inf, min_margin, 0.5, np.inf],
        labels=["uncertain", "moderate", "high"])
    obs["reference_eligible"] = obs.lineage.isin(REFERENCE_LINEAGES)
    obs["malignancy_candidate"] = obs.lineage.isin(MALIGNANCY_CANDIDATE_LINEAGES)
    for c in scores.columns:
        if c != cluster_key:
            obs[f"score_{c}"] = scores[c].values

    coverage = pd.DataFrame([
        dict(lineage=k, n_markers=len(v),
             n_present=len([g for g in v if g in adata.var_names]),
             missing=";".join(g for g in v if g not in adata.var_names),
             also_stromal_controls=";".join(sorted(set(v) & ALSO_STROMAL_CONTROLS)))
        for k, v in (MARKERS if panels is None else panels).items()])
    return AnnotationResult(obs=obs, cluster_table=cluster_table, marker_coverage=coverage)


__all__ = ["MARKERS", "panels_without", "REFERENCE_LINEAGES", "MALIGNANCY_CANDIDATE_LINEAGES", "score_markers",
           "annotate", "AnnotationResult", "ALSO_STROMAL_CONTROLS"]
