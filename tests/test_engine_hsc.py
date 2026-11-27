"""Implementation tests for the HSC path: pilot rule, production 5x5 table, stability."""
from itertools import product

import pytest

from scoring import contract as K
from scoring.contract import (NEGATIVE_ADEQUATE, NEGATIVE_INADEQUATE, NO_QUALIFIED_UNITS,
                              POSITIVE, UNMEASURED)
from scoring.evidence import Unit, assay_evidence, compartment_evidence
from scoring.gate import gate_decision
from scoring.hsc import (PROVISIONAL, detection_probability_bound, donor_count_sensitivity,
                         leave_one_donor_out, pilot_decision, production_decision, source_state)

ATLAS = "pediatric_atlas"
STATES = K.COMPARTMENT_STATES


@pytest.fixture(scope="module")
def C():
    return K.load()


def hu(person, n_cells=150, n_detected=0, measured=True, qc=True, gene="G1"):
    return Unit(gene=gene, compartment="marrow_HSC", source=ATLAS, assay="cite_seq_rna",
                person=person, n_cells=n_cells, n_detected=n_detected, gene_measured=measured,
                qc_pass=qc)


def hsc_evidence(units, C, gene="G1", **kw):
    a = assay_evidence(units, C, gene=gene, compartment="marrow_HSC", source=ATLAS,
                       assay="cite_seq_rna", **kw)
    return compartment_evidence([a], C, gene=gene, compartment="marrow_HSC", source=ATLAS)


# ------------------------------------------------------------------ pilot
def test_pilot_floor_is_nine_and_every_decision_is_provisional(C):
    assert C.floor_for("marrow_HSC") == 9
    assert C.floor_default_for("marrow_HSC") == 10      # reported alongside
    nine = [hu(f"HD{i}", n_detected=0) for i in range(1, 10)]
    e = hsc_evidence(nine, C)
    assert e.state == NEGATIVE_ADEQUATE
    d = pilot_decision(C, gene="G1", atlas_state=e.state)
    assert d.decision == "cleared_provisional" and d.status == PROVISIONAL
    assert d.floor_applied == 9 and d.floor_default == 10


def test_eight_donors_do_not_clear_the_nine_donor_pilot_floor(C):
    eight = [hu(f"HD{i}", n_detected=0) for i in range(1, 9)]
    e = hsc_evidence(eight, C)
    assert e.state == NEGATIVE_INADEQUATE
    assert pilot_decision(C, gene="G1", atlas_state=e.state).decision == "insufficient_evidence"


def test_one_positive_hsc_donor_flags_even_against_eight_negatives(C):
    units = [hu("HD1", n_cells=150, n_detected=60)] + \
            [hu(f"HD{i}", n_detected=0) for i in range(2, 10)]
    e = hsc_evidence(units, C)
    assert e.state == POSITIVE
    d = pilot_decision(C, gene="G1", atlas_state=e.state)
    assert d.decision == "flagged"
    g = gate_decision(C, gene="G1", compartments=[e], hsc_override=d.decision)
    assert g.decision == "flagged" and "marrow_HSC" in g.triggering_compartments


def test_pilot_is_rna_only_unqualified_adt_neither_flags_nor_clears(C):
    """liability_tiers adt_positive_controls is empty, so no antibody is qualified."""
    # an unqualified ADT positive must NOT flag
    s, disc = source_state(C, rna=NEGATIVE_ADEQUATE, adt=POSITIVE, adt_qualified=False)
    assert s == NEGATIVE_ADEQUATE and any("adt_unqualified_ignored" in d for d in disc)
    d = pilot_decision(C, gene="G1", atlas_state=NEGATIVE_ADEQUATE, adt_state=POSITIVE,
                       adt_qualified=False)
    assert d.decision == "cleared_provisional" and d.adt_note == "rna_only_pilot"
    assert any("adt_unqualified_ignored" in x for x in d.discordance)
    # an unqualified ADT negative must NOT clear anything either
    s2, _ = source_state(C, rna=UNMEASURED, adt=NEGATIVE_ADEQUATE, adt_qualified=False)
    assert s2 == UNMEASURED
    # and a QUALIFIED ADT positive would flag (production path), with the discordance recorded
    s3, disc3 = source_state(C, rna=NEGATIVE_ADEQUATE, adt=POSITIVE, adt_qualified=True)
    assert s3 == POSITIVE and "adt_positive_rna_negative" in disc3


def test_adt_negative_never_overrides_an_rna_positive(C):
    s, disc = source_state(C, rna=POSITIVE, adt=NEGATIVE_ADEQUATE, adt_qualified=True)
    assert s == POSITIVE and "rna_positive_adt_negative" in disc


# ------------------------------------------------------------------ production (not in pilot)
def test_production_table_all_25_source_state_combinations(C):
    seen = set()
    for a, b in product(STATES, STATES):
        d = production_decision(C, gene="G1", atlas_state=a, gse245108_state=b)
        seen.add((a, b))
        if POSITIVE in (a, b):
            assert d.decision == "flagged", (a, b)
        elif a == b == NEGATIVE_ADEQUATE:
            assert d.decision == "cleared", (a, b)
        else:
            assert d.decision == "insufficient_evidence", (a, b)
        assert d.floor_applied == 5 and d.status == "production"
    assert len(seen) == 25


def test_production_requires_both_sources_to_clear(C):
    """One adequate negative source is not clearance: donors are never pooled across studies."""
    for other in (NEGATIVE_INADEQUATE, UNMEASURED, NO_QUALIFIED_UNITS):
        d = production_decision(C, gene="G1", atlas_state=NEGATIVE_ADEQUATE,
                                gse245108_state=other)
        assert d.decision == "insufficient_evidence"


# ------------------------------------------------------------------ stability
def test_leave_one_donor_out_does_not_apply_the_floor(C):
    """Dropping a donor from 9 must not be reported as instability (coverage artefact)."""
    nine = [hu(f"HD{i}", n_detected=0) for i in range(1, 10)]
    l = leave_one_donor_out(nine, C, gene="G1", compartment="marrow_HSC", source=ATLAS,
                            assay="cite_seq_rna")
    assert l.label == "stable" and l.floor_applied is False
    assert set(l.states.values()) == {"undetected"} and len(l.states) == 9

    # a positive resting on one donor: removing that donor changes the state
    units = [hu("HD1", n_detected=60)] + [hu(f"HD{i}", n_detected=0) for i in range(2, 10)]
    l2 = leave_one_donor_out(units, C, gene="G1", compartment="marrow_HSC", source=ATLAS,
                             assay="cite_seq_rna")
    assert l2.label == "positive_single_unit"
    assert l2.states["HD1"] == "undetected"
    assert all(v == "above_threshold" for k, v in l2.states.items() if k != "HD1")


def test_a_below_threshold_call_cannot_become_positive_by_removing_donors(C):
    units = [hu(f"HD{i}", n_cells=150, n_detected=5) for i in range(1, 10)]   # 0.033 < 0.10
    l = leave_one_donor_out(units, C, gene="G1", compartment="marrow_HSC", source=ATLAS,
                            assay="cite_seq_rna")
    assert l.label == "stable"
    assert set(l.states.values()) == {"detected_below_threshold"}


def test_donor_count_sensitivity_separates_coverage_from_instability(C):
    units = [hu("HD1", n_detected=60)] + [hu(f"HD{i}", n_detected=0) for i in range(2, 10)]
    s = donor_count_sensitivity(units, C, gene="G1", compartment="marrow_HSC", source=ATLAS,
                                assay="cite_seq_rna", n_min=5)
    assert s.n_min == 5 and s.n_max == 8
    # a single positive donor is found only in the subsets that contain them: fraction = n/9
    for n, frac in s.fractions.items():
        assert abs(frac - n / 9) < 0.02, (n, frac)
    assert s.coverage_limited is False


def test_detection_probability_is_a_sampling_bound(C):
    assert detection_probability_bound(9, 0.2) == pytest.approx(0.8 ** 9, rel=1e-9)
    assert detection_probability_bound(5, 0.2) == pytest.approx(0.32768, rel=1e-9)
    assert detection_probability_bound(0, 0.5) == 1.0
    with pytest.raises(ValueError):
        detection_probability_bound(5, 1.5)
