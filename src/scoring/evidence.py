"""Units -> expression states -> compartment evidence.

The evidence table is keyed by (gene, compartment, source, assay, person) and nothing is ever
summarized away before a decision is taken: every state below carries the rows it came from.

Rules implemented (config/decision_contract.yaml):
  units.unit_disqualification   a unit is qualified only with >= min_cells cells, the gene in
                                its dataset's feature set, and passing assay QC
  feature_presence_rule         a zero from a dataset that never measured the gene is MISSING
  expression_state              unmeasured / no_qualified_units / undetected /
                                detected_below_threshold / above_threshold
  coverage_adequacy             per assay, never summed across assays
  compartment_evidence          positive / negative_adequate / negative_inadequate /
                                unmeasured / no_qualified_units
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace

from .contract import (ABOVE_THRESHOLD, DETECTED_BELOW_THRESHOLD, GENE_UNMEASURED,
                       NEGATIVE_ADEQUATE, NEGATIVE_INADEQUATE, NO_ACCEPTED_ASSAY,
                       NO_QUALIFIED_UNITS, POSITIVE, QC_FAILED, TOO_FEW_CELLS, UNDETECTED,
                       UNMEASURED, Contract)


@dataclass(frozen=True)
class Unit:
    """One person x compartment x assay x source observation of one gene.

    gene_measured is a property of the DATASET's feature set, never of the observed value:
    it must be set from feature-presence metadata, not inferred from n_detected == 0.
    """
    gene: str
    compartment: str
    source: str
    assay: str
    person: str
    n_cells: int
    n_detected: int
    gene_measured: bool
    qc_pass: bool = True
    mean_expression: float | None = None
    dataset: str | None = None

    def __post_init__(self):
        if self.n_detected > self.n_cells:
            raise ValueError(f"n_detected {self.n_detected} > n_cells {self.n_cells}")
        if self.n_detected < 0 or self.n_cells < 0:
            raise ValueError("negative cell counts")

    @property
    def detection_fraction(self) -> float | None:
        """Fraction of the unit's cells with >= 1 count. None when the gene was not measured:
        there is no fraction to report, and 0.0 would read as a negative."""
        if not self.gene_measured or self.n_cells == 0:
            return None
        return self.n_detected / self.n_cells


@dataclass(frozen=True)
class UnitQualification:
    unit: Unit
    qualified: bool
    reason: str | None = None


def qualify_unit(unit: Unit, contract: Contract) -> UnitQualification:
    """units.unit_disqualification, in order: unmeasured gene, QC, then cell count."""
    if not unit.gene_measured:
        return UnitQualification(unit, False, GENE_UNMEASURED)
    if not unit.qc_pass:
        return UnitQualification(unit, False, QC_FAILED)
    if unit.n_cells < contract.min_cells_per_person:
        return UnitQualification(unit, False, TOO_FEW_CELLS)
    return UnitQualification(unit, True)


@dataclass(frozen=True)
class AssayEvidence:
    """The state of one (gene, compartment, source, assay), over qualified units only."""
    gene: str
    compartment: str
    source: str
    assay: str
    state: str
    tau: float
    floor: int
    n_units: int                      # candidate units considered
    n_qualified: int                  # qualified units == qualified persons (1 unit per person)
    n_positive_units: int
    adequacy: str                     # adequate | inadequate | none
    disqualified: dict = field(default_factory=dict)   # reason -> count
    positive_persons: tuple = ()
    qualified_persons: tuple = ()
    max_detection_fraction: float | None = None

    @property
    def single_unit_positive(self) -> bool:
        return self.n_positive_units == 1

    @property
    def is_below_threshold(self) -> bool:
        return self.state in (UNDETECTED, DETECTED_BELOW_THRESHOLD)


def assay_evidence(units: list[Unit], contract: Contract, *, compartment: str, assay: str,
                   source: str, gene: str, tau: float | None = None,
                   floor: int | None = None) -> AssayEvidence:
    """Collapse one (gene, compartment, source, assay) to a state.

    unmeasured vs no_qualified_units is decided by the exclusive predicate in the contract:
    did ANY relevant dataset measure the gene? (unit.gene_measured, before qualification).
    """
    tau = contract.detection_threshold(assay) if tau is None else tau
    floor = contract.floor_for(compartment) if floor is None else floor
    quals = [qualify_unit(u, contract) for u in units]
    qualified = [q.unit for q in quals if q.qualified]
    disq: dict[str, int] = {}
    for q in quals:
        if not q.qualified:
            disq[q.reason] = disq.get(q.reason, 0) + 1

    any_measured = any(u.gene_measured for u in units)
    positives = [u for u in qualified if (u.detection_fraction or 0.0) >= tau]
    fracs = [u.detection_fraction for u in qualified if u.detection_fraction is not None]

    if not units or not any_measured:
        state = UNMEASURED
    elif not qualified:
        state = NO_QUALIFIED_UNITS
    elif positives:
        state = ABOVE_THRESHOLD
    elif any(u.n_detected > 0 for u in qualified):
        state = DETECTED_BELOW_THRESHOLD
    else:
        state = UNDETECTED

    n_qual = len({u.person for u in qualified})
    adequacy = "none" if n_qual == 0 else ("adequate" if n_qual >= floor else "inadequate")
    return AssayEvidence(
        gene=gene, compartment=compartment, source=source, assay=assay, state=state, tau=tau,
        floor=floor, n_units=len(units), n_qualified=n_qual, n_positive_units=len(positives),
        adequacy=adequacy, disqualified=disq,
        positive_persons=tuple(sorted({u.person for u in positives})),
        qualified_persons=tuple(sorted({u.person for u in qualified})),
        max_detection_fraction=max(fracs) if fracs else None)


@dataclass(frozen=True)
class CompartmentEvidence:
    gene: str
    compartment: str
    source: str
    state: str
    role: str
    assays: tuple = ()               # the AssayEvidence rows behind the state
    evidence_basis: str | None = None   # which assay supplied adequacy for a clearance
    reason: str | None = None           # why unassessable, when it is

    @property
    def single_unit_positive(self) -> bool:
        return any(a.single_unit_positive for a in self.assays if a.state == ABOVE_THRESHOLD)


def compartment_evidence(assays: list[AssayEvidence], contract: Contract, *, gene: str,
                         compartment: str, source: str,
                         role: str | None = None) -> CompartmentEvidence:
    """compartment_evidence: assays are SEPARATE evidence lines; persons are never summed
    across them. Clearance needs one assay that is itself adequate and below threshold, and
    no assay above threshold."""
    role = role or contract.compartment(compartment)["role"]
    mk = lambda state, basis=None, reason=None: CompartmentEvidence(
        gene=gene, compartment=compartment, source=source, state=state, role=role,
        assays=tuple(assays), evidence_basis=basis, reason=reason)

    if not assays:
        return mk(NO_QUALIFIED_UNITS, reason=NO_ACCEPTED_ASSAY)
    if any(a.state == ABOVE_THRESHOLD for a in assays):
        return mk(POSITIVE)
    below = [a for a in assays if a.is_below_threshold]
    if below:
        adequate = [a for a in below if a.adequacy == "adequate"]
        if adequate:
            return mk(NEGATIVE_ADEQUATE, basis=adequate[0].assay)
        return mk(NEGATIVE_INADEQUATE)
    # nothing positive, nothing below threshold: every assay is unassessable
    if all(a.state == UNMEASURED for a in assays):
        return mk(UNMEASURED, reason=GENE_UNMEASURED)
    reasons = {r for a in assays for r in a.disqualified}
    reason = QC_FAILED if reasons == {QC_FAILED} else (
        TOO_FEW_CELLS if reasons == {TOO_FEW_CELLS} else ",".join(sorted(reasons)) or None)
    return mk(NO_QUALIFIED_UNITS, reason=reason)


def evidence_rows(evidence: CompartmentEvidence) -> list[dict]:
    """Flatten to the auditable evidence table: one row per assay line, with its donors."""
    out = []
    for a in evidence.assays:
        out.append(dict(
            gene=a.gene, compartment=a.compartment, source=a.source, assay=a.assay,
            expression_state=a.state, tau=a.tau, floor=a.floor,
            n_units=a.n_units, n_qualified_persons=a.n_qualified,
            n_positive_units=a.n_positive_units, adequacy=a.adequacy,
            single_unit_positive=a.single_unit_positive,
            max_detection_fraction=a.max_detection_fraction,
            positive_persons=";".join(a.positive_persons),
            disqualified=";".join(f"{k}={v}" for k, v in sorted(a.disqualified.items())),
            compartment_state=evidence.state, role=evidence.role,
            evidence_basis=evidence.evidence_basis, reason=evidence.reason))
    if not out:
        out.append(dict(gene=evidence.gene, compartment=evidence.compartment,
                        source=evidence.source, assay=None, expression_state=None,
                        compartment_state=evidence.state, role=evidence.role,
                        reason=evidence.reason))
    return out


def with_threshold(units: list[Unit], contract: Contract, *, gene: str, compartment: str,
                   source: str, assay: str, tau: float) -> AssayEvidence:
    """Convenience for sensitivity sweeps: recompute one assay line at another tau."""
    return assay_evidence(units, contract, gene=gene, compartment=compartment, source=source,
                          assay=assay, tau=tau)


def drop_person(units: list[Unit], person: str) -> list[Unit]:
    """For leave-one-donor-out: remove a person's units without touching the floor."""
    return [u for u in units if u.person != person]


__all__ = ["Unit", "UnitQualification", "qualify_unit", "AssayEvidence", "assay_evidence",
           "CompartmentEvidence", "compartment_evidence", "evidence_rows", "with_threshold",
           "drop_person", "replace"]
