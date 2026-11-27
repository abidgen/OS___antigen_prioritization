"""marrow_HSC: the pilot rule, the production two-source table, and the stability analyses.

The pilot and production paths are deliberately separate functions. The pilot uses the
pediatric atlas alone at a floor of nine donors and every decision it returns carries
`provisional_pilot_hsc_bound`. Production needs both sources to clear, at five qualified donors
per source, and is implemented and tested here but is NOT called by the pilot runner:
GSE245108 is not a biological pilot input.

Within a source, RNA and qualified ADT are both evaluated: positive if either is positive;
negative_adequate only if RNA is negative_adequate and qualified ADT is not positive. An ADT
negative never overrides an RNA positive. In the pilot no antibody is qualified
(liability_tiers adt_positive_controls is empty), so the pilot is RNA-only by construction.
"""
from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations

from .contract import (ABOVE_THRESHOLD, NEGATIVE_ADEQUATE, POSITIVE, Contract)
from .evidence import AssayEvidence, Unit, assay_evidence, drop_person

PROVISIONAL = "provisional_pilot_hsc_bound"


@dataclass(frozen=True)
class HSCDecision:
    gene: str
    decision: str                   # from the contract's pilot/production table
    source_states: dict             # source -> compartment_evidence state
    floor_applied: int
    floor_default: int
    status: str | None = None       # provisional_pilot_hsc_bound in the pilot
    adt_note: str | None = None
    discordance: tuple = ()


def source_state(contract: Contract, *, rna: str, adt: str | None = None,
                 adt_qualified: bool = False) -> tuple[str, tuple]:
    """hsc.source_state: combine RNA and (only if qualified) ADT within one source."""
    discordance = []
    if adt is not None and not adt_qualified:
        # unqualified ADT is qc_failed: it neither flags nor clears, and must stay visible
        discordance.append(f"adt_unqualified_ignored:{adt}")
        adt = None
    if rna == POSITIVE or adt == POSITIVE:
        # either assay positive -> positive; record any disagreement between them
        if adt == POSITIVE and rna != POSITIVE:
            discordance.append("adt_positive_rna_negative")
        elif rna == POSITIVE and adt is not None and adt != POSITIVE:
            # an ADT negative never overrides an RNA positive (conservative)
            discordance.append("rna_positive_adt_negative")
        return POSITIVE, tuple(discordance)
    return rna, tuple(discordance)


def pilot_decision(contract: Contract, *, gene: str, atlas_state: str,
                   adt_state: str | None = None,
                   adt_qualified: bool = False) -> HSCDecision:
    """hsc.pilot: one source (pediatric atlas), floor 9, every decision provisional."""
    spec = contract.hsc["pilot"]
    state, disc = source_state(contract, rna=atlas_state, adt=adt_state,
                               adt_qualified=adt_qualified)
    return HSCDecision(
        gene=gene, decision=spec["table"][state], source_states={"pediatric_atlas": state},
        floor_applied=int(spec["floor"]), floor_default=contract.pilot_min_persons,
        status=spec["status"],
        adt_note="rna_only_pilot" if not adt_qualified else "adt_qualified",
        discordance=disc)


def production_decision(contract: Contract, *, gene: str, atlas_state: str,
                        gse245108_state: str) -> HSCDecision:
    """hsc.production: the full 5x5 table. Not used by the pilot."""
    spec = contract.hsc["production"]
    decision = spec["table"][atlas_state][gse245108_state]
    return HSCDecision(gene=gene, decision=decision,
                       source_states={"pediatric_atlas": atlas_state,
                                      "gse245108": gse245108_state},
                       floor_applied=int(spec["floor_per_source"]),
                       floor_default=contract.pilot_min_persons, status="production")


# ------------------------------------------------------------------ stability analyses
@dataclass(frozen=True)
class LeaveOneDonorOut:
    gene: str
    label: str                      # stable | positive_single_unit
    states: dict                    # dropped person -> state without them
    floor_applied: bool = False     # always False: dropping a donor must not fail the floor


def leave_one_donor_out(units: list[Unit], contract: Contract, *, gene: str, compartment: str,
                        source: str, assay: str) -> LeaveOneDonorOut:
    """hsc.stability.leave_one_donor_out: recomputed WITHOUT re-applying the donor floor, so a
    coverage artefact (8 < 9) is never reported as instability."""
    base = assay_evidence(units, contract, gene=gene, compartment=compartment, source=source,
                          assay=assay, floor=0)
    states = {}
    for person in sorted({u.person for u in units}):
        sub = assay_evidence(drop_person(units, person), contract, gene=gene,
                             compartment=compartment, source=source, assay=assay, floor=0)
        states[person] = sub.state
    changed = any(s != base.state for s in states.values())
    label = "positive_single_unit" if (base.state == ABOVE_THRESHOLD and changed) else "stable"
    return LeaveOneDonorOut(gene=gene, label=label, states=states)


@dataclass(frozen=True)
class DonorCountSensitivity:
    gene: str
    fractions: dict                 # n -> fraction of size-n subsets that are above_threshold
    n_min: int
    n_max: int
    coverage_limited: bool
    max_subsets: int | None = None


def donor_count_sensitivity(units: list[Unit], contract: Contract, *, gene: str,
                            compartment: str, source: str, assay: str, n_min: int = 5,
                            max_subsets: int = 1000, seed: int = 0) -> DonorCountSensitivity:
    """hsc.stability.donor_count_sensitivity: for n = n_min..N-1, the fraction of donor subsets
    of size n in which the state is above_threshold. The floor is NOT applied."""
    import random
    persons = sorted({u.person for u in units})
    N = len(persons)
    by_person = {p: [u for u in units if u.person == p] for p in persons}
    rng = random.Random(seed)
    fractions = {}
    for n in range(n_min, N):
        subsets = list(combinations(persons, n))
        if len(subsets) > max_subsets:
            subsets = [tuple(rng.sample(persons, n)) for _ in range(max_subsets)]
        hits = 0
        for s in subsets:
            sub = [u for p in s for u in by_person[p]]
            ev = assay_evidence(sub, contract, gene=gene, compartment=compartment,
                                source=source, assay=assay, floor=0)
            hits += ev.state == ABOVE_THRESHOLD
        fractions[n] = hits / len(subsets) if subsets else None
    return DonorCountSensitivity(gene=gene, fractions=fractions, n_min=n_min, n_max=max(N - 1, 0),
                                 coverage_limited=N < contract.hsc["pilot"]["floor"],
                                 max_subsets=max_subsets)


def detection_probability_bound(n_donors: int, p: float) -> float:
    """(1-p)^n: the probability that an antigen present in a fraction p of people is missed by
    all n donors. Sampling arithmetic and a LOWER bound on misses, never a clinical risk
    estimate (assumptions A1-A5 in scripts/phase0b/detection_probability.py)."""
    if not 0.0 <= p <= 1.0 or n_donors < 0:
        raise ValueError("p must be in [0,1] and n_donors >= 0")
    return (1.0 - p) ** n_donors


__all__ = ["HSCDecision", "source_state", "pilot_decision", "production_decision",
           "LeaveOneDonorOut", "leave_one_donor_out", "DonorCountSensitivity",
           "donor_count_sensitivity", "detection_probability_bound", "PROVISIONAL"]
