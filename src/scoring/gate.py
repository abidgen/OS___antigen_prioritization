"""The Tier A gate: compartment and organ-bulk states -> one candidate decision.

Precedence (config/decision_contract.yaml gate.precedence), first match wins:
  1  any Tier A positive -> flagged: a compartment (required or supporting) positive, OR a
     required organ's bulk above_threshold
  2  any required compartment or required organ bulk insufficient_evidence ->
     insufficient_evidence (naming them)
  3  else -> eligible_for_exploratory_ranking

The gate runs BEFORE ranking and is never a term in a score. A supporting compartment can flag
but can neither block nor clear. An absent organ bulk (bone, marrow: GTEx has no such tissue)
is not_applicable and does not block.
"""
from __future__ import annotations

from dataclasses import dataclass, field

from .contract import (ABOVE_THRESHOLD, ELIGIBLE, FLAGGED, INSUFFICIENT_EVIDENCE,
                       NEGATIVE_ADEQUATE, NO_QUALIFIED_UNITS, POSITIVE, UNMEASURED, Contract)
from .evidence import CompartmentEvidence

# organ bulk states (decision_contract bulk_normal.organ_state)
BULK_ABOVE = "above_threshold"
BULK_BELOW_ADEQUATE = "below_threshold_adequate"
BULK_BELOW_INADEQUATE = "below_threshold_inadequate"
BULK_UNMEASURED = "unmeasured"
BULK_ABSENT = "absent"


@dataclass(frozen=True)
class OrganBulk:
    """The organ-level half of the Tier A requirement for one (gene, organ)."""
    gene: str
    organ: str
    state: str
    tissues: tuple = ()          # per-tissue rows: (smtsd, median_tpm, donors, clears)
    threshold: float | None = None
    triggering_tissues: tuple = ()


def organ_bulk_state(contract: Contract, *, gene: str, organ: str,
                     medians: dict[str, float | None],
                     threshold: float | None = None) -> OrganBulk:
    """bulk_normal: organ-level GTEx state.

    medians maps SMTSD -> published median TPM, or None where the gene is absent from the GTEx
    gene model. An organ is above threshold if ANY mapped tissue is (max over subregions); a
    negative needs at least one mapped tissue with >= min_donors_for_clearance donors.
    """
    tau = contract.bulk_expressed_tpm if threshold is None else threshold
    spec = contract.organ_bulk[organ]
    tissues = spec["tissues"]
    if not tissues:                      # bone, bone_marrow: no GTEx tissue exists
        return OrganBulk(gene=gene, organ=organ, state=BULK_ABSENT, threshold=tau)

    rows, above, measured, clear_capable = [], [], False, False
    for t in tissues:
        m = medians.get(t["smtsd"])
        rows.append((t["smtsd"], m, t["donors"], bool(t["clears"])))
        if m is None:
            continue
        measured = True
        if m >= tau:
            above.append(t["smtsd"])
        if t["clears"]:
            clear_capable = True

    if not measured:
        state = BULK_UNMEASURED
    elif above:
        state = BULK_ABOVE
    elif clear_capable:
        state = BULK_BELOW_ADEQUATE
    else:
        state = BULK_BELOW_INADEQUATE
    return OrganBulk(gene=gene, organ=organ, state=state, tissues=tuple(rows), threshold=tau,
                     triggering_tissues=tuple(above))


@dataclass(frozen=True)
class GateDecision:
    gene: str
    decision: str
    triggering_compartments: tuple = ()      # what made it flagged
    triggering_organs: tuple = ()
    blocking_compartments: tuple = ()        # what made it insufficient_evidence
    blocking_organs: tuple = ()
    reported_supporting: tuple = ()          # supporting shortfalls, visible but not blocking
    notes: tuple = ()
    contributions: dict = field(default_factory=dict)

    @property
    def is_eligible(self) -> bool:
        return self.decision == ELIGIBLE


def gate_decision(contract: Contract, *, gene: str,
                  compartments: list[CompartmentEvidence],
                  organ_bulk: list[OrganBulk] | None = None,
                  hsc_override: str | None = None) -> GateDecision:
    """Apply the precedence. `hsc_override` lets the two-source HSC table (hsc.py) supply the
    marrow_HSC contribution in place of a single compartment state."""
    organ_bulk = organ_bulk or []
    req_tab = contract.gate_table("required_compartment")
    sup_tab = contract.gate_table("supporting_compartment")
    bulk_tab = contract.gate_table("organ_bulk")

    trig_c, trig_o, block_c, block_o, reported, notes = [], [], [], [], [], []
    contributions: dict[str, str] = {}

    for ce in compartments:
        if ce.compartment == "marrow_HSC" and hsc_override is not None:
            contrib = hsc_override
            contributions[ce.compartment] = f"hsc_table:{contrib}"
        elif ce.role == "required":
            contrib = req_tab[ce.state]
            contributions[ce.compartment] = contrib
        elif ce.role == "supporting":
            contrib = sup_tab[ce.state]
            contributions[ce.compartment] = contrib
        else:                              # Tier B / penalty: never part of the gate
            continue
        if contrib == FLAGGED:
            trig_c.append(ce.compartment)
        elif contrib == INSUFFICIENT_EVIDENCE:
            block_c.append(ce.compartment)
        elif str(contrib).startswith("reported_"):
            reported.append(f"{ce.compartment}:{contrib}")
        if ce.single_unit_positive and contrib == FLAGGED:
            notes.append(f"{ce.compartment}:single_unit_positive")

    required_organs = {contract.compartment(c)["organ"] for c in
                       contract.compartment_ids(tier="A", role="required")}
    for ob in organ_bulk:
        contrib = bulk_tab[ob.state]
        contributions[f"bulk:{ob.organ}"] = contrib
        if contrib == FLAGGED:
            trig_o.append(ob.organ)
        elif contrib == INSUFFICIENT_EVIDENCE and ob.organ in required_organs:
            block_o.append(ob.organ)
        elif ob.state == BULK_ABSENT:
            notes.append(f"bulk:{ob.organ}:absent")

    # discordance worth reporting: bulk positive while the organ's cell types are negative
    for ob in organ_bulk:
        if ob.state == BULK_ABOVE:
            cells = [c for c in compartments
                     if contract.compartment(c.compartment)["organ"] == ob.organ
                     and c.state in (NEGATIVE_ADEQUATE,)]
            if cells:
                notes.append(f"bulk_positive_celltype_negative:{ob.organ}")

    if trig_c or trig_o:
        decision = FLAGGED
    elif block_c or block_o:
        decision = INSUFFICIENT_EVIDENCE
    else:
        decision = ELIGIBLE
    return GateDecision(gene=gene, decision=decision,
                        triggering_compartments=tuple(sorted(trig_c)),
                        triggering_organs=tuple(sorted(trig_o)),
                        blocking_compartments=tuple(sorted(block_c)),
                        blocking_organs=tuple(sorted(block_o)),
                        reported_supporting=tuple(sorted(reported)),
                        notes=tuple(sorted(set(notes))), contributions=contributions)


# ---------------------------------------------------------------- Tier B (penalty, never gate)
TIER_B_PRESENT = "penalty_present"
TIER_B_ZERO = "component_zero"
TIER_B_NA = "not_assessed"


@dataclass(frozen=True)
class TierBComponent:
    gene: str
    compartment: str
    value: float | None      # None == NA; never 0 for missing evidence
    label: str
    reason: str | None = None
    growth_plate_coverage: str = "none"


def tier_b_component(evidence: CompartmentEvidence) -> TierBComponent:
    """tier_b.effect: positive -> penalty present; negative_adequate -> 0;
    negative_inadequate / unmeasured / no_qualified_units -> NA (never 0)."""
    if evidence.state == POSITIVE:
        label, value = TIER_B_PRESENT, 1.0
    elif evidence.state == NEGATIVE_ADEQUATE:
        label, value = TIER_B_ZERO, 0.0
    else:
        label, value = TIER_B_NA, None
    return TierBComponent(gene=evidence.gene, compartment=evidence.compartment, value=value,
                          label=label, reason=evidence.reason if value is None else None)


__all__ = ["OrganBulk", "organ_bulk_state", "GateDecision", "gate_decision", "TierBComponent",
           "tier_b_component", "BULK_ABOVE", "BULK_BELOW_ADEQUATE", "BULK_BELOW_INADEQUATE",
           "BULK_UNMEASURED", "BULK_ABSENT", "TIER_B_PRESENT", "TIER_B_ZERO", "TIER_B_NA"]
