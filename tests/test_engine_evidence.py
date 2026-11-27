"""Implementation tests for the decision engine: units, expression states, compartments, gate.

These exercise the FUNCTIONS, not the config strings (tests/test_decision_contract.py checks
the configuration is complete and deterministic). Synthetic inputs only: the decision engine's
correctness is established here, biological ingestion correctness is not.
"""
from itertools import product

import pytest

from scoring import contract as K
from scoring.contract import (ABOVE_THRESHOLD, DETECTED_BELOW_THRESHOLD, ELIGIBLE, FLAGGED,
                              GENE_UNMEASURED, INSUFFICIENT_EVIDENCE, NEGATIVE_ADEQUATE,
                              NEGATIVE_INADEQUATE, NO_ACCEPTED_ASSAY, NO_QUALIFIED_UNITS,
                              POSITIVE, QC_FAILED, TOO_FEW_CELLS, UNDETECTED, UNMEASURED)
from scoring.evidence import (Unit, assay_evidence, compartment_evidence, evidence_rows,
                              qualify_unit)
from scoring.gate import (BULK_ABOVE, BULK_ABSENT, BULK_BELOW_ADEQUATE, BULK_BELOW_INADEQUATE,
                          BULK_UNMEASURED, TIER_B_NA, TIER_B_PRESENT, TIER_B_ZERO,
                          gate_decision, organ_bulk_state, tier_b_component)


@pytest.fixture(scope="module")
def C():
    return K.load()


def u(person, n_cells=50, n_detected=0, measured=True, qc=True, gene="G1",
      compartment="lung_AT2", source="census", assay="cell"):
    return Unit(gene=gene, compartment=compartment, source=source, assay=assay, person=person,
                n_cells=n_cells, n_detected=n_detected, gene_measured=measured, qc_pass=qc)


def ev(units, C, *, compartment="lung_AT2", assay="cell", source="census", gene="G1", **kw):
    return assay_evidence(units, C, gene=gene, compartment=compartment, source=source,
                          assay=assay, **kw)


def comp(units, C, *, compartment="lung_AT2", assay="cell", source="census", gene="G1",
         role=None, **kw):
    a = ev(units, C, compartment=compartment, assay=assay, source=source, gene=gene, **kw)
    return compartment_evidence([a], C, gene=gene, compartment=compartment, source=source,
                                role=role)


# ------------------------------------------------------------------ unit qualification
def test_unit_qualification_reasons_and_order(C):
    assert qualify_unit(u("p1", n_cells=50, n_detected=5), C).qualified
    assert qualify_unit(u("p1", n_cells=19), C).reason == TOO_FEW_CELLS
    assert qualify_unit(u("p1", qc=False), C).reason == QC_FAILED
    assert qualify_unit(u("p1", measured=False), C).reason == GENE_UNMEASURED
    # an unmeasured gene is unmeasured even when the unit also fails QC and cell count
    assert qualify_unit(u("p1", n_cells=3, qc=False, measured=False), C).reason == GENE_UNMEASURED
    # exact boundary: min_cells_per_person qualifies, one fewer does not
    n = C.min_cells_per_person
    assert qualify_unit(u("p1", n_cells=n), C).qualified
    assert not qualify_unit(u("p1", n_cells=n - 1), C).qualified


def test_detection_fraction_is_none_when_the_gene_was_not_measured(C):
    assert u("p1", n_cells=50, n_detected=0, measured=False).detection_fraction is None
    assert u("p1", n_cells=50, n_detected=0).detection_fraction == 0.0


def test_unit_rejects_impossible_counts():
    with pytest.raises(ValueError):
        Unit(gene="G", compartment="c", source="s", assay="cell", person="p", n_cells=10,
             n_detected=11, gene_measured=True)


# ------------------------------------------------------------------ expression states
def test_missing_features_versus_measured_zero(C):
    """The central rule: a zero from a dataset that never measured the gene is MISSING."""
    unmeasured = [u(f"p{i}", n_cells=100, n_detected=0, measured=False) for i in range(12)]
    measured_zero = [u(f"p{i}", n_cells=100, n_detected=0) for i in range(12)]
    assert ev(unmeasured, C).state == UNMEASURED
    assert ev(measured_zero, C).state == UNDETECTED
    # and they are NOT the same gate contribution
    assert comp(unmeasured, C).state == UNMEASURED
    assert comp(measured_zero, C).state == NEGATIVE_ADEQUATE


def test_unmeasured_and_no_qualified_units_are_exclusive_in_the_implementation(C):
    """The exclusive predicate: did ANY relevant dataset measure the gene?"""
    none_measured = [u(f"p{i}", measured=False) for i in range(12)]
    measured_but_tiny = [u(f"p{i}", n_cells=5, n_detected=1) for i in range(12)]
    measured_but_qc = [u(f"p{i}", n_cells=100, qc=False) for i in range(12)]
    mixed = none_measured[:6] + measured_but_tiny[6:]
    assert ev(none_measured, C).state == UNMEASURED
    assert ev(measured_but_tiny, C).state == NO_QUALIFIED_UNITS
    assert ev(measured_but_qc, C).state == NO_QUALIFIED_UNITS
    # one measuring dataset is enough to leave `unmeasured`
    assert ev(mixed, C).state == NO_QUALIFIED_UNITS
    for units in (none_measured, measured_but_tiny, measured_but_qc, mixed):
        s = ev(units, C).state
        assert (s == UNMEASURED) != (s == NO_QUALIFIED_UNITS)


def test_zero_qualified_donors_is_not_a_negative(C):
    units = [u(f"p{i}", n_cells=C.min_cells_per_person - 1, n_detected=0) for i in range(30)]
    a = ev(units, C)
    assert a.state == NO_QUALIFIED_UNITS and a.n_qualified == 0
    assert a.disqualified == {TOO_FEW_CELLS: 30}
    assert comp(units, C).state == NO_QUALIFIED_UNITS
    # a required compartment in that state blocks; it never clears
    g = gate_decision(C, gene="G1", compartments=[comp(units, C, role="required")])
    assert g.decision == INSUFFICIENT_EVIDENCE and "lung_AT2" in g.blocking_compartments


def test_failed_assay_qc_is_unassessable_never_negative(C):
    units = [u(f"p{i}", n_cells=100, n_detected=0, qc=False) for i in range(12)]
    c = comp(units, C, role="required")
    assert c.state == NO_QUALIFIED_UNITS and c.reason == QC_FAILED
    assert gate_decision(C, gene="G1", compartments=[c]).decision == INSUFFICIENT_EVIDENCE


def test_no_accepted_assay_is_no_qualified_units(C):
    c = compartment_evidence([], C, gene="G1", compartment="bone_osteoblast_lineage",
                             source="none")
    assert c.state == NO_QUALIFIED_UNITS and c.reason == NO_ACCEPTED_ASSAY
    # Tier B: the component is NA, never 0
    assert tier_b_component(c).value is None and tier_b_component(c).label == TIER_B_NA


def test_detection_threshold_exact_boundary(C):
    """tau = 0.10: 10 detected of 100 is above threshold, 9 is below."""
    tau = C.detection_threshold("cell")
    assert tau == 0.10
    at = [u("p1", n_cells=100, n_detected=10)]
    below = [u("p1", n_cells=100, n_detected=9)]
    assert ev(at, C).state == ABOVE_THRESHOLD
    assert ev(below, C).state == DETECTED_BELOW_THRESHOLD
    assert ev([u("p1", n_cells=100, n_detected=0)], C).state == UNDETECTED


def test_snrna_threshold_is_separate_and_lower(C):
    """snRNA is its own evidence line with its own tau; the same data can differ by assay."""
    assert C.detection_threshold("nucleus") == 0.05 < C.detection_threshold("cell")
    units = [u(f"p{i}", n_cells=100, n_detected=7, assay="nucleus",
               compartment="heart_cardiomyocyte") for i in range(12)]
    sn = ev(units, C, compartment="heart_cardiomyocyte", assay="nucleus")
    sc = ev([Unit(**{**vars(x), "assay": "cell"}) for x in units], C,
            compartment="heart_cardiomyocyte", assay="cell")
    assert sn.state == ABOVE_THRESHOLD      # 0.07 >= 0.05
    assert sc.state == DETECTED_BELOW_THRESHOLD   # 0.07 < 0.10


def test_persons_are_never_pooled_across_assays(C):
    """Clearance needs ONE assay that is itself adequate; 6 + 6 across assays is not 12."""
    floor = C.pilot_min_persons
    sc = ev([u(f"a{i}", n_cells=100, n_detected=0) for i in range(6)], C,
            compartment="heart_cardiomyocyte")
    sn = ev([u(f"b{i}", n_cells=100, n_detected=0, assay="nucleus") for i in range(6)], C,
            compartment="heart_cardiomyocyte", assay="nucleus")
    assert sc.n_qualified == 6 < floor and sn.n_qualified == 6 < floor
    c = compartment_evidence([sc, sn], C, gene="G1", compartment="heart_cardiomyocyte",
                             source="census")
    assert c.state == NEGATIVE_INADEQUATE
    # with one assay adequate on its own, the compartment clears and names the basis
    sn2 = ev([u(f"b{i}", n_cells=100, n_detected=0, assay="nucleus") for i in range(floor)], C,
             compartment="heart_cardiomyocyte", assay="nucleus")
    c2 = compartment_evidence([sc, sn2], C, gene="G1", compartment="heart_cardiomyocyte",
                              source="census")
    assert c2.state == NEGATIVE_ADEQUATE and c2.evidence_basis == "nucleus"


def test_a_positive_in_either_assay_flags_regardless_of_the_other(C):
    sc = ev([u(f"a{i}", n_cells=100, n_detected=0) for i in range(C.pilot_min_persons)], C,
            compartment="brain_pericyte")
    sn = ev([u("b1", n_cells=100, n_detected=50, assay="nucleus")], C,
            compartment="brain_pericyte", assay="nucleus")
    c = compartment_evidence([sc, sn], C, gene="G1", compartment="brain_pericyte",
                             source="census")
    assert c.state == POSITIVE


# ------------------------------------------------------------------ positives and coverage
def test_single_qualified_positive_donor_unit_suffices_and_is_labelled(C):
    """A positive needs ONE qualified unit; the floor governs clearance only."""
    units = [u("p1", n_cells=C.min_cells_per_person, n_detected=20)]
    a = ev(units, C)
    assert a.state == ABOVE_THRESHOLD and a.n_qualified == 1 < a.floor
    assert a.single_unit_positive
    c = comp(units, C, role="required")
    assert c.state == POSITIVE and c.single_unit_positive
    g = gate_decision(C, gene="G1", compartments=[c])
    assert g.decision == FLAGGED and "lung_AT2:single_unit_positive" in g.notes


def test_positive_evidence_alongside_incomplete_coverage_still_flags(C):
    """Precedence 1 beats precedence 2: a positive is never averaged against missing evidence."""
    pos = comp([u("p1", n_cells=100, n_detected=60)], C, compartment="lung_AT2",
               role="required")
    missing = comp([u(f"p{i}", measured=False) for i in range(5)], C,
                   compartment="kidney_podocyte", role="required")
    assert pos.state == POSITIVE and missing.state == UNMEASURED
    g = gate_decision(C, gene="G1", compartments=[pos, missing])
    assert g.decision == FLAGGED
    # and the missing evidence stays visible even though the candidate is already flagged
    assert "kidney_podocyte" in g.blocking_compartments


def test_coverage_adequacy_floor_boundary(C):
    floor = C.pilot_min_persons
    at = [u(f"p{i}", n_cells=100, n_detected=0) for i in range(floor)]
    under = [u(f"p{i}", n_cells=100, n_detected=0) for i in range(floor - 1)]
    assert ev(at, C).adequacy == "adequate" and comp(at, C).state == NEGATIVE_ADEQUATE
    assert ev(under, C).adequacy == "inadequate" and comp(under, C).state == NEGATIVE_INADEQUATE


# ------------------------------------------------------------------ required vs supporting
def test_required_versus_supporting_compartment_behaviour(C):
    """A supporting compartment flags on a positive, but never blocks and never clears."""
    inadequate = [u(f"p{i}", n_cells=100, n_detected=0) for i in range(2)]
    sup_short = comp(inadequate, C, compartment="lung_club", role="supporting")
    req_ok = comp([u(f"q{i}", n_cells=100, n_detected=0) for i in range(C.pilot_min_persons)],
                  C, compartment="lung_AT2", role="required")
    g = gate_decision(C, gene="G1", compartments=[req_ok, sup_short])
    assert g.decision == ELIGIBLE                       # supporting shortfall does not block
    assert any("lung_club" in r for r in g.reported_supporting)   # but stays visible

    sup_pos = comp([u("p1", n_cells=100, n_detected=80)], C, compartment="lung_club",
                   role="supporting")
    g2 = gate_decision(C, gene="G1", compartments=[req_ok, sup_pos])
    assert g2.decision == FLAGGED and "lung_club" in g2.triggering_compartments

    # a supporting negative is never clearance: it cannot substitute for a required compartment
    sup_neg = comp([u(f"p{i}", n_cells=100, n_detected=0) for i in range(30)], C,
                   compartment="lung_club", role="supporting")
    req_missing = comp([u(f"p{i}", measured=False) for i in range(5)], C,
                       compartment="lung_AT1", role="required")
    g3 = gate_decision(C, gene="G1", compartments=[req_missing, sup_neg])
    assert g3.decision == INSUFFICIENT_EVIDENCE


def test_undetected_versus_detected_below_threshold_is_not_a_disagreement(C):
    """The retired rule must not come back: both are below threshold, so the gate clears."""
    floor = C.pilot_min_persons
    a1 = ev([u(f"a{i}", n_cells=100, n_detected=0) for i in range(floor)], C, source="srcA")
    a2 = ev([u(f"b{i}", n_cells=100, n_detected=3) for i in range(floor)], C, source="srcB")
    assert a1.state == UNDETECTED and a2.state == DETECTED_BELOW_THRESHOLD
    for src in (a1, a2):
        c = compartment_evidence([src], C, gene="G1", compartment="lung_AT2",
                                 source=src.source, role="required")
        assert c.state == NEGATIVE_ADEQUATE
        assert gate_decision(C, gene="G1", compartments=[c]).decision == ELIGIBLE


# ------------------------------------------------------------------ GTEx organ bulk
def test_organ_bulk_states_and_subregion_max(C):
    tau = C.bulk_expressed_tpm
    # brain: any one region above threshold puts the organ above threshold
    tissues = [t["smtsd"] for t in C.gtex_tissues("brain")]
    medians = {t: 0.1 for t in tissues}
    assert organ_bulk_state(C, gene="G1", organ="brain", medians=medians).state == \
        BULK_BELOW_ADEQUATE
    medians[tissues[3]] = tau
    ob = organ_bulk_state(C, gene="G1", organ="brain", medians=medians)
    assert ob.state == BULK_ABOVE and ob.triggering_tissues == (tissues[3],)
    # gene absent from the GTEx model -> unmeasured, never zero
    assert organ_bulk_state(C, gene="G1", organ="brain",
                            medians={t: None for t in tissues}).state == BULK_UNMEASURED
    # bone and marrow have no GTEx tissue at all
    for organ in sorted(C.no_bulk_organs):
        assert organ_bulk_state(C, gene="G1", organ=organ, medians={}).state == BULK_ABSENT


def test_kidney_medulla_can_flag_but_cannot_clear(C):
    tau = C.bulk_expressed_tpm
    med = next(t for t in C.gtex_tissues("kidney") if t["smtsd"] == "Kidney - Medulla")
    cortex = next(t for t in C.gtex_tissues("kidney") if t["smtsd"] == "Kidney - Cortex")
    assert med["clears"] is False and med["donors"] < C.bulk_min_donors_for_clearance
    # medulla positive flags
    ob = organ_bulk_state(C, gene="G1", organ="kidney",
                          medians={med["smtsd"]: tau, cortex["smtsd"]: 0.1})
    assert ob.state == BULK_ABOVE
    # medulla alone cannot supply a negative
    ob2 = organ_bulk_state(C, gene="G1", organ="kidney",
                           medians={med["smtsd"]: 0.1, cortex["smtsd"]: None})
    assert ob2.state == BULK_BELOW_INADEQUATE
    ob3 = organ_bulk_state(C, gene="G1", organ="kidney",
                           medians={med["smtsd"]: 0.1, cortex["smtsd"]: 0.1})
    assert ob3.state == BULK_BELOW_ADEQUATE


def test_gtex_positive_with_cell_type_negative_flags_and_records_discordance(C):
    """A cell-type negative never overrides a bulk positive."""
    cell_neg = comp([u(f"p{i}", n_cells=100, n_detected=0) for i in range(C.pilot_min_persons)],
                    C, compartment="lung_AT2", role="required")
    ob = organ_bulk_state(C, gene="G1", organ="lung", medians={"Lung": 40.0})
    g = gate_decision(C, gene="G1", compartments=[cell_neg], organ_bulk=[ob])
    assert g.decision == FLAGGED and g.triggering_organs == ("lung",)
    assert "bulk_positive_celltype_negative:lung" in g.notes


def test_gtex_negative_with_missing_cell_type_coverage_is_insufficient(C):
    """A bulk negative never clears a cell-type compartment."""
    cell_missing = comp([u(f"p{i}", measured=False) for i in range(5)], C,
                        compartment="lung_AT2", role="required")
    ob = organ_bulk_state(C, gene="G1", organ="lung", medians={"Lung": 0.2})
    assert ob.state == BULK_BELOW_ADEQUATE
    g = gate_decision(C, gene="G1", compartments=[cell_missing], organ_bulk=[ob])
    assert g.decision == INSUFFICIENT_EVIDENCE and "lung_AT2" in g.blocking_compartments


def test_absent_bulk_organ_does_not_block_eligibility(C):
    hsc_neg = comp([u(f"p{i}", n_cells=100, n_detected=0, assay="cite_seq_rna") for i in range(9)],
                   C, compartment="marrow_HSC", assay="cite_seq_rna", source="pediatric_atlas",
                   role="required")
    ob = organ_bulk_state(C, gene="G1", organ="bone_marrow", medians={})
    g = gate_decision(C, gene="G1", compartments=[hsc_neg], organ_bulk=[ob])
    assert g.decision == ELIGIBLE and "bulk:bone_marrow:absent" in g.notes


# ------------------------------------------------------------------ the three gate states
def test_all_three_gate_states_are_reachable_and_exclusive(C):
    floor = C.pilot_min_persons
    clear = comp([u(f"p{i}", n_cells=100, n_detected=0) for i in range(floor)], C,
                 role="required")
    pos = comp([u("p1", n_cells=100, n_detected=50)], C, role="required")
    missing = comp([u(f"p{i}", measured=False) for i in range(3)], C, role="required")
    seen = {gate_decision(C, gene="G1", compartments=[c]).decision for c in (clear, pos, missing)}
    assert seen == {ELIGIBLE, FLAGGED, INSUFFICIENT_EVIDENCE}


def test_gate_is_total_over_state_products_in_the_implementation(C):
    """Every (required, supporting, bulk) state triple must produce exactly one gate state."""
    bulk_states = [BULK_ABOVE, BULK_BELOW_ADEQUATE, BULK_BELOW_INADEQUATE, BULK_UNMEASURED,
                   BULK_ABSENT]
    for r, s, b in product(K.COMPARTMENT_STATES, K.COMPARTMENT_STATES, bulk_states):
        req = K_state_comp(C, "lung_AT2", "required", r)
        sup = K_state_comp(C, "lung_club", "supporting", s)
        ob = K_fake_bulk("lung", b)
        g = gate_decision(C, gene="G1", compartments=[req, sup], organ_bulk=[ob])
        assert g.decision in K.GATE_STATES
        if POSITIVE in (r, s) or b == BULK_ABOVE:
            assert g.decision == FLAGGED, (r, s, b)
        elif r in (UNMEASURED, NO_QUALIFIED_UNITS, NEGATIVE_INADEQUATE) or \
                b in (BULK_BELOW_INADEQUATE, BULK_UNMEASURED):
            assert g.decision == INSUFFICIENT_EVIDENCE, (r, s, b)
        else:
            assert g.decision == ELIGIBLE, (r, s, b)


def K_state_comp(C, compartment, role, state):
    """Build a CompartmentEvidence directly in a given state (for exhaustive gate testing)."""
    from scoring.evidence import CompartmentEvidence
    return CompartmentEvidence(gene="G1", compartment=compartment, source="census", state=state,
                               role=role)


def K_fake_bulk(organ, state):
    from scoring.gate import OrganBulk
    return OrganBulk(gene="G1", organ=organ, state=state)


# ------------------------------------------------------------------ Tier B
def test_tier_b_states_never_impute_zero(C):
    floor = C.pilot_min_persons
    pos = comp([u("d1", n_cells=100, n_detected=60, assay="cite_seq_rna")], C,
               compartment="bone_MSC", assay="cite_seq_rna", source="pediatric_atlas",
               role="penalty")
    clear = comp([u(f"d{i}", n_cells=100, n_detected=0, assay="cite_seq_rna")
                  for i in range(floor)], C, compartment="bone_MSC", assay="cite_seq_rna",
                 source="pediatric_atlas", role="penalty")
    short = comp([u(f"d{i}", n_cells=100, n_detected=0, assay="cite_seq_rna")
                  for i in range(7)], C, compartment="bone_MSC", assay="cite_seq_rna",
                 source="pediatric_atlas", role="penalty")
    assert tier_b_component(pos).label == TIER_B_PRESENT
    assert tier_b_component(clear).label == TIER_B_ZERO and tier_b_component(clear).value == 0.0
    assert tier_b_component(short).label == TIER_B_NA and tier_b_component(short).value is None
    # Tier B never enters the gate
    g = gate_decision(C, gene="G1", compartments=[pos])
    assert g.decision == ELIGIBLE and not g.triggering_compartments


# ------------------------------------------------------------------ evidence table
def test_evidence_rows_carry_denominators_and_reasons(C):
    units = [u("p1", n_cells=100, n_detected=30), u("p2", n_cells=10, n_detected=5),
             u("p3", measured=False)]
    rows = evidence_rows(comp(units, C, role="required"))
    assert len(rows) == 1
    r = rows[0]
    assert r["n_qualified_persons"] == 1 and r["n_units"] == 3
    assert r["expression_state"] == ABOVE_THRESHOLD and r["compartment_state"] == POSITIVE
    assert "too_few_cells=1" in r["disqualified"] and "gene_unmeasured=1" in r["disqualified"]
    assert r["positive_persons"] == "p1" and r["tau"] == C.detection_threshold("cell")
