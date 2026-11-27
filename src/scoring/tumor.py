"""The tumor axes: expression category, malignant-cell localization, antigen-negative fraction.

Single-cell and bulk estimands are defined separately and never blended (CLAUDE.md 7). Every
per-patient number carries its malignant-cell denominator; cohort calls are taken over
evaluable patients, never over pooled cells.

Magnitude is a total function of the median over evaluable patients; prevalence
(majority_detected) is a SEPARATE field. majority is STRICTLY more than half, so with an even
number of evaluable patients exactly half detected is NOT a majority and lands in
high_median_low_prevalence (decision_contract tumor_terms).
"""
from __future__ import annotations

from dataclasses import dataclass, field

from .contract import Contract

# tumor_terms magnitude labels
NOT_EVALUABLE = "not_evaluable"
NOT_DETECTED = "not_detected"
LOW = "low"
MODERATE = "moderate"
HIGH_MALIGNANT = "high_malignant"
HIGH_MEDIAN_LOW_PREVALENCE = "high_median_low_prevalence"

# localization labels
MALIGNANT_RESTRICTED = "malignant_restricted"
MALIGNANT_ENRICHED = "malignant_enriched"
SHARED = "shared"
NONMALIGNANT_DOMINANT = "nonmalignant_dominant"
LOC_NOT_DETECTED = "not_detected"
NOT_ASSESSABLE = "not_assessable"
MIXED = "mixed"


@dataclass(frozen=True)
class PatientTumor:
    """One patient's observation of one gene, with its denominators."""
    gene: str
    patient: str
    n_malignant: int                       # called malignant cells (denominator)
    n_malignant_detected: int
    gene_measured: bool = True
    mean_expression: float | None = None
    nonmalignant: dict = field(default_factory=dict)   # class -> (n_cells, n_detected)
    n_indeterminate: int = 0

    @property
    def evaluable(self) -> bool:
        """evaluable_patient: >= min_cells malignant cells AND the gene measured."""
        return self.gene_measured and self.n_malignant >= 20

    def is_evaluable(self, contract: Contract) -> bool:
        return self.gene_measured and self.n_malignant >= contract.min_cells_per_person

    @property
    def f_malignant(self) -> float | None:
        if not self.gene_measured or self.n_malignant == 0:
            return None
        return self.n_malignant_detected / self.n_malignant

    @property
    def antigen_negative_fraction(self) -> float | None:
        """1 - f_malignant, per patient, with its malignant-cell denominator."""
        f = self.f_malignant
        return None if f is None else 1.0 - f

    def qualifying_nonmalignant(self, contract: Contract) -> dict:
        """Only non-malignant classes with >= min_cells cells in THIS patient count."""
        return {k: v for k, v in self.nonmalignant.items()
                if v[0] >= contract.min_cells_per_person}


@dataclass(frozen=True)
class TumorSignal:
    gene: str
    label: str
    median_f: float | None
    n_evaluable: int
    n_detected_patients: int
    majority_detected: bool
    per_patient: dict = field(default_factory=dict)
    antigen_negative_fraction: dict = field(default_factory=dict)


def patient_detected(p: PatientTumor, contract: Contract,
                     tau: float | None = None) -> bool | None:
    """patient_detected: detection fraction >= tau in a patient with >= 20 malignant cells."""
    if not p.is_evaluable(contract):
        return None
    tau = contract.tumor_detect_fraction if tau is None else tau
    return (p.f_malignant or 0.0) >= tau


def tumor_signal(patients: list[PatientTumor], contract: Contract, *, gene: str,
                 tau: float | None = None,
                 high_median: float | None = None) -> TumorSignal:
    """The magnitude label plus prevalence, reported separately and never blended."""
    tau = contract.tumor_detect_fraction if tau is None else tau
    high_median = contract.high_malignant_median if high_median is None else high_median
    evaluable = [p for p in patients if p.is_evaluable(contract)]
    per_patient = {p.patient: p.f_malignant for p in evaluable}
    anf = {p.patient: (p.antigen_negative_fraction, p.n_malignant) for p in evaluable}

    if not evaluable:
        return TumorSignal(gene=gene, label=NOT_EVALUABLE, median_f=None, n_evaluable=0,
                           n_detected_patients=0, majority_detected=False,
                           per_patient=per_patient, antigen_negative_fraction=anf)

    fracs = sorted(p.f_malignant for p in evaluable)
    n = len(fracs)
    median_f = fracs[n // 2] if n % 2 else (fracs[n // 2 - 1] + fracs[n // 2]) / 2
    n_det = sum(1 for p in evaluable if patient_detected(p, contract, tau))
    majority = n_det * 2 > n                       # STRICTLY more than half

    if n_det == 0:
        label = NOT_DETECTED
    elif median_f >= high_median:
        label = HIGH_MALIGNANT if majority else HIGH_MEDIAN_LOW_PREVALENCE
    elif median_f >= tau:
        label = MODERATE
    else:
        label = LOW
    return TumorSignal(gene=gene, label=label, median_f=median_f, n_evaluable=n,
                       n_detected_patients=n_det, majority_detected=majority,
                       per_patient=per_patient, antigen_negative_fraction=anf)


@dataclass(frozen=True)
class Localization:
    gene: str
    cohort_call: str
    per_patient: dict = field(default_factory=dict)
    n_assessable: int = 0
    reasons: dict = field(default_factory=dict)


def patient_localization(p: PatientTumor, contract: Contract, *, tau: float | None = None,
                         ratio: float | None = None) -> tuple[str, str | None]:
    """tumor_terms.localization for one patient. Without a qualifying non-malignant class the
    patient is not_assessable: malignant_restricted is never the default."""
    tau = contract.tumor_detect_fraction if tau is None else tau
    ratio = contract.enrichment_ratio if ratio is None else ratio
    if not p.is_evaluable(contract):
        return NOT_ASSESSABLE, "not_evaluable"
    qual = p.qualifying_nonmalignant(contract)
    if not qual:
        return NOT_ASSESSABLE, "no_qualifying_nonmalignant_reference"
    fm = p.f_malignant or 0.0
    fracs = {k: (d / c if c else 0.0) for k, (c, d) in qual.items()}
    fmax = max(fracs.values())
    if fm < tau and fmax >= tau:
        return NONMALIGNANT_DOMINANT, None
    if fm < tau and fmax < tau:
        return LOC_NOT_DETECTED, None
    if fm >= ratio * fmax:
        return (MALIGNANT_RESTRICTED if fmax < tau else MALIGNANT_ENRICHED), None
    return SHARED, None


def localization(patients: list[PatientTumor], contract: Contract, *, gene: str,
                 tau: float | None = None, ratio: float | None = None) -> Localization:
    """cohort_call: the label held by a majority of assessable patients, else mixed. If no
    patient is assessable the cohort call is not_assessable and the malignant-restriction gate
    is NOT satisfied."""
    per_patient, reasons = {}, {}
    for p in patients:
        lab, why = patient_localization(p, contract, tau=tau, ratio=ratio)
        per_patient[p.patient] = lab
        if why:
            reasons[p.patient] = why
    assessable = {k: v for k, v in per_patient.items() if v != NOT_ASSESSABLE}
    if not assessable:
        return Localization(gene=gene, cohort_call=NOT_ASSESSABLE, per_patient=per_patient,
                            n_assessable=0, reasons=reasons)
    counts: dict[str, int] = {}
    for v in assessable.values():
        counts[v] = counts.get(v, 0) + 1
    top, n_top = max(counts.items(), key=lambda kv: kv[1])
    call = top if n_top * 2 > len(assessable) else MIXED
    return Localization(gene=gene, cohort_call=call, per_patient=per_patient,
                        n_assessable=len(assessable), reasons=reasons)


# ------------------------------------------------------------------ bulk (separate estimand)
@dataclass(frozen=True)
class BulkSignal:
    gene: str
    cohort: str
    n_samples: int
    n_detected: int
    majority_detected: bool
    percentile_used: float
    missing_probe: bool = False


def bulk_signal(values: dict[str, float | None], sample_percentiles: dict[str, float], *,
                gene: str, cohort: str, percentile: float = 50.0) -> BulkSignal:
    """bulk_detected: expression above the SAMPLE's own percentile over all measured genes,
    within cohort. Reported per cohort with its denominator; never pooled across cohorts and
    never blended with malignant-cell evidence. A relative threshold: it is not proof of
    absolute transcript detection."""
    present = {s: v for s, v in values.items() if v is not None}
    if not present:
        return BulkSignal(gene=gene, cohort=cohort, n_samples=0, n_detected=0,
                          majority_detected=False, percentile_used=percentile,
                          missing_probe=True)
    n_det = sum(1 for s, v in present.items() if v >= sample_percentiles[s])
    return BulkSignal(gene=gene, cohort=cohort, n_samples=len(present), n_detected=n_det,
                      majority_detected=n_det * 2 > len(present), percentile_used=percentile)


__all__ = ["PatientTumor", "TumorSignal", "tumor_signal", "patient_detected", "Localization",
           "localization", "patient_localization", "BulkSignal", "bulk_signal",
           "NOT_EVALUABLE", "NOT_DETECTED", "LOW", "MODERATE", "HIGH_MALIGNANT",
           "HIGH_MEDIAN_LOW_PREVALENCE", "MALIGNANT_RESTRICTED", "MALIGNANT_ENRICHED", "SHARED",
           "NONMALIGNANT_DOMINANT", "NOT_ASSESSABLE", "MIXED"]
