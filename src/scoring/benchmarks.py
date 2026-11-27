"""Benchmark and control outcome classification, from the FROZEN config/benchmarks.yaml.

Nothing here may be tuned: the expectations are read from the frozen file and the labels are
the file's own (consistent / coverage_limited / discordance / failure / recovered). Rank is
descriptive and is NOT an evaluation axis, so it produces no label.

Three evaluation axes: tumor_signal, localization, liability_state.
"""
from __future__ import annotations

from dataclasses import dataclass, field

from .contract import ELIGIBLE, FLAGGED, INSUFFICIENT_EVIDENCE, Contract
from .tumor import (HIGH_MEDIAN_LOW_PREVALENCE, NOT_ASSESSABLE, NOT_EVALUABLE)

CONSISTENT = "consistent"
COVERAGE_LIMITED = "coverage_limited"
DISCORDANCE = "discordance"
FAILURE = "failure"
RECOVERED = "recovered"
ASSAY_SCOPE_ONLY = "assay_scope_check"   # ALPL: scored as recovery neither way


@dataclass(frozen=True)
class AxisOutcome:
    axis: str
    observed: str | None
    label: str | None
    expected: str | None = None
    note: str | None = None


@dataclass(frozen=True)
class BenchmarkOutcome:
    gene: str
    axes: dict = field(default_factory=dict)        # axis -> AxisOutcome
    rank: int | None = None                         # descriptive only
    n_eligible: int | None = None
    percentile: float | None = None
    scoring_role: str | None = None
    counts_as_recovery: bool = True


def _spec(contract: Contract, gene: str) -> dict | None:
    for b in contract.benchmarks["benchmarks"]:
        if b["gene"] == gene:
            return b
    return None


def _unassessable_label(contract: Contract, observed: str) -> str | None:
    table = contract.benchmarks["reporting"].get("unassessable_outcomes", {})
    return {NOT_EVALUABLE: table.get("tumor_signal_not_evaluable"),
            NOT_ASSESSABLE: table.get("localization_not_assessable"),
            HIGH_MEDIAN_LOW_PREVALENCE: table.get("high_median_low_prevalence"),
            }.get(observed)


def classify_axis(contract: Contract, *, gene: str, axis: str, observed: str | None) -> AxisOutcome:
    """One axis for one benchmark, against the frozen expectation."""
    spec = _spec(contract, gene)
    if spec is None:
        raise KeyError(f"{gene} is not a frozen benchmark")
    if spec.get("scoring_role") == "assay_scope_check":
        return AxisOutcome(axis=axis, observed=observed, label=ASSAY_SCOPE_ONLY,
                           note=spec.get("note"))
    if axis == "liability_state":
        ls = spec.get("liability_state") or {}
        labels = ls.get("outcome_labels", {})
        if observed not in labels:
            return AxisOutcome(axis=axis, observed=observed, label=None,
                              note="outcome not in the frozen label table")
        return AxisOutcome(axis=axis, observed=observed, label=labels[observed],
                           expected=ls.get("expected"), note=ls.get("note"))
    node = spec.get(axis) or {}
    acceptable = node.get("acceptable", [])
    if observed is None:
        return AxisOutcome(axis=axis, observed=None, label=COVERAGE_LIMITED,
                           expected=node.get("expected"))
    if observed in acceptable:
        label = CONSISTENT
    else:
        label = _unassessable_label(contract, observed) or FAILURE
    return AxisOutcome(axis=axis, observed=observed, label=label,
                       expected=node.get("expected"), note=node.get("note"))


def benchmark_outcome(contract: Contract, *, gene: str, tumor_signal: str | None = None,
                      localization: str | None = None, liability_state: str | None = None,
                      rank: int | None = None, n_eligible: int | None = None) -> BenchmarkOutcome:
    spec = _spec(contract, gene)
    axes = {}
    for axis, observed in (("tumor_signal", tumor_signal), ("localization", localization),
                           ("liability_state", liability_state)):
        if observed is None and not (spec or {}).get(axis) and axis != "liability_state":
            continue        # the frozen file sets no expectation on this axis for this gene
        axes[axis] = classify_axis(contract, gene=gene, axis=axis, observed=observed)
    min_n = contract.benchmarks["reporting"]["min_eligible_for_percentile"]
    pct = (rank / n_eligible if rank is not None and n_eligible and n_eligible >= min_n
           else None)
    return BenchmarkOutcome(gene=gene, axes=axes, rank=rank, n_eligible=n_eligible,
                            percentile=pct, scoring_role=(spec or {}).get("scoring_role"),
                            counts_as_recovery=(spec or {}).get("scoring_role") !=
                            "assay_scope_check")


# ------------------------------------------------------------------ controls
@dataclass(frozen=True)
class ControlOutcome:
    gene: str
    kind: str                       # stromal_signal | normal_tissue_liability
    observed: str | None
    label: str
    required_trigger: str | None = None
    triggering_compartments: tuple = ()
    note: str | None = None


def stromal_control_outcome(contract: Contract, *, gene: str, cohort_localization: str | None,
                            eligible_rank: int | None = None,
                            n_eligible: int | None = None) -> ControlOutcome:
    """A stroma-restricted gene called malignant_restricted or malignant_enriched is a FAILURE,
    whatever the liability gate later does with it."""
    ctl = contract.benchmarks["controls"]["stromal_signal"]
    genes = {g["gene"] for g in ctl["genes"]}
    if gene not in genes:
        raise KeyError(f"{gene} is not a frozen stromal control")
    fail = cohort_localization in ("malignant_restricted", "malignant_enriched")
    note = None
    if eligible_rank is not None and eligible_rank <= 20:
        note = "secondary_failure:eligible_and_in_top_20"
    return ControlOutcome(gene=gene, kind="stromal_signal", observed=cohort_localization,
                          label=FAILURE if fail else CONSISTENT, note=note)


def liability_control_outcome(contract: Contract, *, gene: str, gate_state: str,
                              triggering_compartments: tuple = ()) -> ControlOutcome:
    """A normal-tissue control is `recovered` only when it is flagged BY the compartment it
    tests. insufficient_evidence is a coverage limit and is never counted as recovery."""
    ctl = contract.benchmarks["controls"]["normal_tissue_liability"]
    spec = next((g for g in ctl["genes"] if g["gene"] == gene), None)
    if spec is None:
        raise KeyError(f"{gene} is not a frozen liability control")
    labels = ctl["outcome_labels"]
    trigger = spec["required_trigger"]
    if gate_state == FLAGGED:
        hit = trigger in triggering_compartments
        label = labels["flagged_with_required_trigger" if hit else
                       "flagged_without_required_trigger"]
    elif gate_state == INSUFFICIENT_EVIDENCE:
        label = labels["insufficient_evidence"]
    else:
        label = labels[ELIGIBLE]
    return ControlOutcome(gene=gene, kind="normal_tissue_liability", observed=gate_state,
                          label=label, required_trigger=trigger,
                          triggering_compartments=tuple(triggering_compartments),
                          note=ctl.get("note"))


def control_genes(contract: Contract) -> dict:
    c = contract.benchmarks["controls"]
    return {"stromal_signal": [g["gene"] for g in c["stromal_signal"]["genes"]],
            "normal_tissue_liability": [g["gene"] for g in
                                        c["normal_tissue_liability"]["genes"]]}


def gd2_proxy_genes(contract: Contract) -> list[str]:
    """Synthesis enzymes, never ranked against protein candidates and never merged."""
    return list(contract.benchmarks["gd2_proxy"]["genes"])


__all__ = ["AxisOutcome", "BenchmarkOutcome", "classify_axis", "benchmark_outcome",
           "ControlOutcome", "stromal_control_outcome", "liability_control_outcome",
           "control_genes", "gd2_proxy_genes", "CONSISTENT", "COVERAGE_LIMITED", "DISCORDANCE",
           "FAILURE", "RECOVERED", "ASSAY_SCOPE_ONLY"]
