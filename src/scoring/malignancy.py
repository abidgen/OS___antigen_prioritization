"""Steps 5-6: malignant / non-malignant / indeterminate classification.

Implements docs/malignant_cell_classification_spec.md. Two independent lines of evidence are
combined by one deterministic rule, and cells the lines disagree about stay `indeterminate`
rather than being forced into a class.

  lineage line   src/scoring/annotate.py -- canonical markers, cluster level
  CNV line       inferCNV per patient, immune+endothelial cells as the reference

Thresholds are the spec's, passed in explicitly so the prespecified sensitivity grid can be
swept without editing code. No benchmark, control or candidate gene participates in any
decision here.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

MALIGNANT = "malignant"
NON_MALIGNANT = "non_malignant"
INDETERMINATE = "indeterminate"

# spec section 4
CNV_REFERENCE_PERCENTILE = 95.0
CNV_CORRELATION_MIN = 0.3
SENSITIVITY_PERCENTILES = (90.0, 95.0, 99.0)
SENSITIVITY_CORRELATIONS = (0.2, 0.3, 0.4)


@dataclass(frozen=True)
class CnvEvidence:
    """Per-cell CNV summary derived from inferCNV's denoised residual matrix."""
    burden: pd.Series            # fraction of assessed genome in a called gain/loss
    correlation: pd.Series       # correlation with the patient's malignant-consensus profile
    reference_cells: pd.Index
    reference_threshold: float
    patient: str


def cnv_burden_from_residuals(residuals: pd.DataFrame, reference_cells: pd.Index,
                              sd_multiple: float = 1.0) -> pd.Series:
    """Fraction of assessed genomic bins deviating from the reference, per cell.

    `residuals` is genes (rows, in genomic order) x cells. A bin counts as altered when the
    cell's residual exceeds `sd_multiple` standard deviations of the REFERENCE cells' residuals
    for that gene -- so the scale is set by the non-malignant cells, not by the whole matrix,
    which would be partly malignant and would understate the deviation.
    """
    ref = residuals.loc[:, residuals.columns.intersection(reference_cells)]
    if ref.shape[1] == 0:
        raise ValueError("no reference cells present in the residual matrix")
    sd = ref.std(axis=1).replace(0, np.nan)
    mu = ref.mean(axis=1)
    z = residuals.sub(mu, axis=0).div(sd, axis=0)
    return (z.abs() > sd_multiple).mean(axis=0)


def consensus_correlation(residuals: pd.DataFrame, high_burden_cells: pd.Index, *,
                         leave_one_out: bool = True) -> pd.Series:
    """Correlation of each cell's CNV profile with the patient's malignant-consensus profile.

    The consensus is the mean residual profile of the highest-burden cells. A malignant cell
    should resemble its patient's other malignant cells; a high-burden cell that does NOT
    (a doublet, or a technical artefact) is caught here and lands in `indeterminate`.

    SELF-CORRELATION BIAS. A cell that is itself part of the consensus contributes 1/|H| of
    that consensus, so correlating it against the full mean inflates its own score -- severely
    when |H| is small (with |H| = 10 a cell is a tenth of what it is being compared to). With
    `leave_one_out=True` (the default) each consensus member is compared against the mean of
    the OTHER members, which removes the bias exactly rather than bounding it. Cells outside
    the consensus are unaffected either way. `leave_one_out=False` reproduces the biased
    version for the sensitivity comparison.
    """
    cols = residuals.columns
    H = cols.intersection(high_burden_cells)
    if len(H) == 0:
        return pd.Series(np.nan, index=cols)

    M = residuals.to_numpy(dtype=np.float32)
    in_H = np.isin(cols.to_numpy(), H.to_numpy()).astype(np.float32)
    S = M[:, in_H.astype(bool)].sum(axis=1, keepdims=True)      # genes x 1
    nH = float(in_H.sum())

    if leave_one_out and nH > 1:
        # per-cell consensus: drop the cell itself when it is a member
        denom = (nH - in_H)[None, :]
        C = (S - M * in_H[None, :]) / denom
    else:
        C = np.repeat(S / nH, M.shape[1], axis=1)

    Mc = M - M.mean(axis=0, keepdims=True)
    Cc = C - C.mean(axis=0, keepdims=True)
    num = (Mc * Cc).sum(axis=0)
    den = np.sqrt((Mc ** 2).sum(axis=0)) * np.sqrt((Cc ** 2).sum(axis=0))
    with np.errstate(invalid="ignore", divide="ignore"):
        vals = np.where(den > 0, num / den, np.nan)
    return pd.Series(vals.astype(np.float64), index=cols)


def classify(lineage: pd.Series, burden: pd.Series, correlation: pd.Series,
             reference_threshold: float, *, correlation_min: float = CNV_CORRELATION_MIN,
             reference_lineages=("T_NK", "myeloid", "B_plasma", "endothelial"),
             osteoclast_lineage: str = "osteoclast") -> pd.DataFrame:
    """The spec's rule. Returns per-cell class plus the reason it was assigned.

    Non-malignant: a reference or osteoclast lineage AND burden below the reference threshold.
    Malignant:     a malignancy-candidate lineage AND burden above it AND consensus
                   correlation above `correlation_min`.
    Everything else is indeterminate, with the disagreement named.
    """
    idx = lineage.index
    burden = burden.reindex(idx)
    correlation = correlation.reindex(idx)
    non_tumor_lineage = lineage.isin(list(reference_lineages) + [osteoclast_lineage])
    low_burden = burden <= reference_threshold
    high_burden = burden > reference_threshold
    correlated = correlation > correlation_min

    cls = pd.Series(INDETERMINATE, index=idx, dtype=object)
    reason = pd.Series("", index=idx, dtype=object)

    nm = non_tumor_lineage & low_burden
    cls[nm] = NON_MALIGNANT
    reason[nm] = "non_tumor_lineage_low_cnv"

    mal = (~non_tumor_lineage) & high_burden & correlated
    cls[mal] = MALIGNANT
    reason[mal] = "tumor_candidate_lineage_high_cnv_correlated"

    rest = cls == INDETERMINATE
    reason[rest & non_tumor_lineage & high_burden] = "non_tumor_lineage_but_high_cnv"
    reason[rest & (~non_tumor_lineage) & low_burden] = "tumor_candidate_lineage_but_low_cnv"
    reason[rest & (~non_tumor_lineage) & high_burden & (~correlated)] = \
        "high_cnv_but_uncorrelated_with_consensus"
    reason[rest & burden.isna()] = "no_cnv_evidence"
    reason[rest & (lineage == "uncertain")] = "uncertain_lineage"

    return pd.DataFrame({"cell_class": cls, "classification_reason": reason,
                         "cnv_burden": burden, "cnv_correlation": correlation,
                         "lineage": lineage})


# Evidence-confidence labels. These ANNOTATE the three primary classes; they are not extra
# classification states and they never change a cell's class.
CONF_LINEAGE_AND_CNV = "malignant_compatible_lineage_with_strong_cnv"
CONF_UNCERTAIN_AND_CNV = "uncertain_lineage_with_strong_cnv"
CONF_DISCORDANT = "discordant_lineage_and_cnv"
CONF_INSUFFICIENT = "insufficient_classification_evidence"
CONF_NONMALIGNANT = "supported_nonmalignant_identity"


def evidence_confidence(result: pd.DataFrame, reference_threshold: float, *,
                        correlation_min: float = CNV_CORRELATION_MIN,
                        reference_lineages=("T_NK", "myeloid", "B_plasma", "endothelial"),
                        osteoclast_lineage: str = "osteoclast") -> pd.Series:
    """How much the class rests on, per cell. Reported beside the class, never instead of it.

    The distinction that matters for reading the tumour axes: a malignant call backed by BOTH a
    tumour-compatible lineage and coherent CNV is stronger than one resting on CNV alone with
    an unnameable marker profile, and 26% of this cohort is in the second situation.
    """
    lineage = result["lineage"]
    burden = result["cnv_burden"]
    corr = result["cnv_correlation"]
    cls = result["cell_class"]
    non_tumor = lineage.isin(list(reference_lineages) + [osteoclast_lineage])
    strong_cnv = (burden > reference_threshold) & (corr > correlation_min)

    conf = pd.Series(CONF_INSUFFICIENT, index=result.index, dtype=object)
    conf[(cls == MALIGNANT) & strong_cnv & (lineage != "uncertain")] = CONF_LINEAGE_AND_CNV
    conf[(cls == MALIGNANT) & strong_cnv & (lineage == "uncertain")] = CONF_UNCERTAIN_AND_CNV
    conf[cls == NON_MALIGNANT] = CONF_NONMALIGNANT
    conf[(cls == INDETERMINATE) & non_tumor & (burden > reference_threshold)] = CONF_DISCORDANT
    conf[(cls == INDETERMINATE) & (~non_tumor) & (burden <= reference_threshold)] = \
        CONF_DISCORDANT
    conf[burden.isna()] = CONF_INSUFFICIENT
    return conf


def marker_only_classification(lineage: pd.Series) -> pd.Series:
    """Sensitivity 3: the naive alternative the plan warns against -- mesenchymal identity
    treated as malignancy, with no CNV evidence at all. Run to quantify the difference, never
    used as the primary call."""
    tumor_like = ("osteoblastic", "chondroblastic", "fibroblast", "proliferating", "other")
    return pd.Series(np.where(lineage.isin(tumor_like), MALIGNANT, NON_MALIGNANT),
                     index=lineage.index)


def evaluable_patients(classes: pd.Series, patients: pd.Series, min_cells: int) -> pd.DataFrame:
    """Per-patient counts and the evaluability flag. Indeterminate cells are excluded from both
    the numerator and the denominator of every malignant-cell statistic."""
    df = pd.DataFrame({"patient": patients, "cell_class": classes})
    t = df.pivot_table(index="patient", columns="cell_class", aggfunc="size", fill_value=0)
    for c in (MALIGNANT, NON_MALIGNANT, INDETERMINATE):
        if c not in t.columns:
            t[c] = 0
    t["n_total"] = t[[MALIGNANT, NON_MALIGNANT, INDETERMINATE]].sum(axis=1)
    t["evaluable"] = t[MALIGNANT] >= min_cells
    t["pct_indeterminate"] = (t[INDETERMINATE] / t.n_total * 100).round(2)
    return t.reset_index()


__all__ = ["MALIGNANT", "NON_MALIGNANT", "INDETERMINATE", "CnvEvidence", "evidence_confidence",
           "CONF_LINEAGE_AND_CNV", "CONF_UNCERTAIN_AND_CNV", "CONF_DISCORDANT",
           "CONF_INSUFFICIENT", "CONF_NONMALIGNANT",
           "cnv_burden_from_residuals", "consensus_correlation", "classify",
           "marker_only_classification", "evaluable_patients",
           "CNV_REFERENCE_PERCENTILE", "CNV_CORRELATION_MIN", "SENSITIVITY_PERCENTILES",
           "SENSITIVITY_CORRELATIONS"]
