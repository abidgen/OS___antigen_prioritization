"""config/decision_contract.yaml is complete and deterministic, and every other config and the
fixture use its definitions. No expression data is read."""
from itertools import product
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[1]
C = yaml.safe_load(open(REPO / "config" / "decision_contract.yaml"))
T = yaml.safe_load(open(REPO / "config" / "liability_tiers.yaml"))
B = yaml.safe_load(open(REPO / "config" / "benchmarks.yaml"))
FX = yaml.safe_load(open(REPO / "tests" / "fixtures" / "mini" / "fixture_rules.yaml"))

EVID = set(C["compartment_evidence"]) - {"positive_qualification", "assays"}
GATE_STATES = {"flagged", "insufficient_evidence", "eligible_for_exploratory_ranking"}
ASSAY_KEY = {"cell": "scRNA", "nucleus": "snRNA", "cite_seq_rna": "cite_seq_rna"}
UNASSESSABLE = {"unmeasured", "no_qualified_units"}


def test_evidence_states_are_the_five():
    assert EVID == {"positive", "negative_adequate", "negative_inadequate", "unmeasured",
                    "no_qualified_units"}
    assert set(C["expression_state"]) - {"below_threshold", "unassessable_pair"} == {
        "unmeasured", "no_qualified_units", "undetected", "detected_below_threshold",
        "above_threshold"}


def test_gate_tables_cover_every_state():
    req, sup = C["gate"]["required_compartment"], C["gate"]["supporting_compartment"]
    assert set(req) == EVID and set(sup) == EVID
    assert req["positive"] == sup["positive"] == "flagged"
    # a supporting compartment never blocks and never clears
    assert not {"insufficient_evidence", "cleared"} & set(sup.values())


def test_unassessable_required_states_never_clear():
    """Zero qualified donors and failed assay QC are absence of evidence, not clearance."""
    req = C["gate"]["required_compartment"]
    for s in UNASSESSABLE | {"negative_inadequate"}:
        assert req[s] == "insufficient_evidence", s
    assert "cleared" not in [req[s] for s in UNASSESSABLE]
    # qc_failed is defined, and defined as not-a-negative
    assert "qc_failed" in C["units"]["unit_disqualification"]
    assert "never_a_negative" in C["qc"]
    # neither unassessable state may ever be read as absence of expression
    assert "neither is ever read as absence of expression" in \
        " ".join(C["expression_state"]["unassessable_pair"].split())


def test_unmeasured_and_no_qualified_units_are_mutually_exclusive():
    """The two unassessable states must be separated by one exclusive predicate: did any
    relevant dataset measure the gene?"""
    es = C["expression_state"]
    assert "NO relevant dataset measured the gene" in es["unmeasured"]
    assert "At least one relevant dataset DID measure the gene" in es["no_qualified_units"]
    assert "mutually exclusive" in es["unassessable_pair"].lower() or \
        "MUTUALLY EXCLUSIVE" in " ".join(es["unassessable_pair"].split())
    # the discriminator, applied: exactly one state per input, and never both
    def state(n_measuring, n_qualified):
        if n_measuring == 0:
            return "unmeasured"
        return "no_qualified_units" if n_qualified == 0 else "assessable"
    seen = {state(m, q) for m in (0, 2) for q in (0, 3)}
    assert seen == {"unmeasured", "no_qualified_units", "assessable"}
    assert state(0, 0) == "unmeasured" and state(1, 0) == "no_qualified_units"
    # no unit from a non-measuring dataset can be a candidate unit (feature_presence_rule)
    assert "not a candidate unit" in es["no_qualified_units"]


def test_high_median_low_prevalence_includes_the_exact_half_boundary():
    """majority is STRICTLY more than half, so exactly half detected is not a majority."""
    t = C["tumor_terms"]
    assert "strictly more than half" in C["thresholds"]["tumor"]["majority"]
    assert "at most half" in t["high_median_low_prevalence"]
    assert "NOT a strict minority" in t["high_median_low_prevalence"]

    def label(n_evaluable, n_detected, median):
        if n_evaluable == 0:
            return "not_evaluable"
        if n_detected == 0:
            return "not_detected"
        majority = n_detected * 2 > n_evaluable        # strictly more than half
        if median >= 0.50:
            return "high_malignant" if majority else "high_median_low_prevalence"
        return "moderate" if median >= 0.10 else "low"

    # the boundary itself: exactly half, both parities
    assert label(10, 5, 0.9) == "high_median_low_prevalence"
    assert label(2, 1, 0.9) == "high_median_low_prevalence"
    # one patient either side of it
    assert label(10, 6, 0.9) == "high_malignant"
    assert label(10, 4, 0.9) == "high_median_low_prevalence"
    # 11 evaluable patients (the real cohort size): 6 is a majority, 5 is not
    assert label(11, 6, 0.9) == "high_malignant"
    assert label(11, 5, 0.9) == "high_median_low_prevalence"


def test_pilot_is_rna_only_and_adt_is_reported_not_gating():
    reg = T["adt_positive_controls"]
    assert reg["pilot_evidence_tier"] == "rna_only" and reg["entries"] == []
    # the contradiction is named and resolved, not restated
    assert "no CANDIDATE antigen" in reg["reason"] and "that is false" in reg["reason"]
    assert "NOT excluded from the candidate universe" in reg["reason"]
    # protein evidence is preserved, and deferred rather than discarded
    assert "measured_ADT" in reg["protein_evidence_preserved"]
    assert "never gating evidence" in reg["protein_evidence_preserved"]
    assert reg["deferred_to_production"]


def test_snrna_is_accepted_for_exactly_three_compartments():
    nucleus = sorted(c["id"] for c in T["compartments"] if "nucleus" in c["accepted_assays"])
    assert nucleus == ["brain_endothelium", "brain_pericyte", "heart_cardiomyocyte"]
    note = next(c for c in T["compartments"] if c["id"] == "heart_cardiomyocyte")["assay_note"]
    assert "brain_pericyte and brain_endothelium" in note
    assert "THIS compartment only" not in note


def test_compartment_with_no_accepted_assay_is_unassessable():
    """bone_osteoblast_lineage has accepted_assays: [] — it must land in no_qualified_units,
    and as Tier B that means component NA, never 0."""
    empty = [c for c in T["compartments"] if not c["accepted_assays"]]
    assert empty, "expected at least one compartment with no accepted assay"
    assert "no_accepted_assay" in C["compartment_evidence"]["no_qualified_units"]
    assert "no_qualified_units" in C["tier_b"]["effect"]
    for c in empty:
        assert c["tier"] == "B", c["id"]   # a required Tier A compartment may not be unassessable by design


def test_hsc_production_table_is_complete_and_deterministic():
    tab = C["hsc"]["production"]["table"]
    assert set(tab) == EVID and all(set(row) == EVID for row in tab.values())
    for a, b in product(EVID, EVID):
        v = tab[a][b]
        if "positive" in (a, b):
            assert v == "flagged", (a, b)
        elif a == b == "negative_adequate":
            assert v == "cleared"
        else:
            assert v == "insufficient_evidence", (a, b)
    assert set(C["hsc"]["pilot"]["table"]) == EVID
    assert C["hsc"]["production"]["floor_per_source"] == \
        next(c for c in T["compartments"] if c["id"] == "marrow_HSC")["production_rule"]["min_qualified_persons_per_source"]


def test_precedence_matches_fixture_and_conflict_rule_retired():
    assert C["gate"]["precedence"] == FX["precedence"]
    assert not any("conflicting" in p for p in C["gate"]["precedence"])


def resolve(req_states, sup_states, bulk_states):
    """The gate, implemented straight from the contract tables: used to prove the rules are
    total and deterministic over every combination of states."""
    req = [C["gate"]["required_compartment"][s] for s in req_states]
    sup = [C["gate"]["supporting_compartment"][s] for s in sup_states]
    bulk = [C["gate"]["organ_bulk"][s] for s in bulk_states]
    if "flagged" in req + sup + bulk:
        return "flagged"
    if "insufficient_evidence" in req + bulk:
        return "insufficient_evidence"
    return "eligible_for_exploratory_ranking"


def test_gate_is_total_and_deterministic_over_every_state_combination():
    BULK = set(C["gate"]["organ_bulk"])
    for r, s, b in product(EVID, EVID, BULK):
        out = resolve([r], [s], [b])
        assert out in GATE_STATES, (r, s, b)
        if "positive" in (r, s) or b == "above_threshold":
            assert out == "flagged", (r, s, b)
        elif r in UNASSESSABLE | {"negative_inadequate"} or b in {
                "below_threshold_inadequate", "unmeasured"}:
            assert out == "insufficient_evidence", (r, s, b)
        else:
            assert out == "eligible_for_exploratory_ranking", (r, s, b)
    # an absent bulk organ (bone, marrow) must not block, and must not be called clearance
    assert C["gate"]["organ_bulk"]["absent"] == "not_applicable"
    assert resolve(["negative_adequate"], [], ["absent"]) == "eligible_for_exploratory_ranking"


def test_shared_thresholds_agree():
    assert C["units"]["min_cells_per_person"] == T["floors"]["min_cells_per_person"] == FX["min_cells_per_donor"]
    th = C["thresholds"]
    assert FX["detect_fraction"] == th["detection_fraction"]["scRNA"]["primary"]
    assert FX["enrichment_ratio"] == th["tumor"]["enrichment_ratio"]["primary"]
    assert FX["feature_presence_rule"] == C["feature_presence_rule"]["name"] == \
        T["sources"]["census"]["feature_presence_rule"]
    for a in th["detection_fraction"].values():
        if isinstance(a, dict):
            assert a["primary"] not in a["sensitivity"] and len(a["sensitivity"]) == 2


def test_every_accepted_assay_has_a_threshold():
    keys = set(C["thresholds"]["detection_fraction"])
    for c in T["compartments"]:
        assert c["role"] in {"required", "supporting", "penalty"}, c["id"]
        for a in c["accepted_assays"]:
            assert ASSAY_KEY[a] in keys, (c["id"], a)


def test_census_labels_never_shared_within_an_organ():
    seen = {}
    for c in T["compartments"]:
        for lab in c.get("census_labels", []):
            assert (c["organ"], lab) not in seen, (c["id"], seen.get((c["organ"], lab)))
            seen[(c["organ"], lab)] = c["id"]


def test_organ_bulk_covers_every_tier_a_organ_and_never_clears_a_cell_type():
    ob = T["organ_bulk"]["organs"]
    tier_a_organs = {c["organ"] for c in T["compartments"] if c["tier"] == "A"}
    assert tier_a_organs <= set(ob), tier_a_organs - set(ob)
    no_bulk = set(C["bulk_normal"]["no_bulk_organs"])
    for organ, spec in ob.items():
        if organ in no_bulk:
            assert spec["tissues"] == [] and spec["absent_reason"]
        else:
            assert spec["tissues"], organ
            # at least one mapped tissue must be able to supply a clearance
            assert any(t["clears"] for t in spec["tissues"]), organ
            for t in spec["tissues"]:
                assert t["clears"] == (
                    t["donors"] >= C["thresholds"]["bulk_normal"]["min_donors_for_clearance"]), t
    # bulk is organ level only, and the contract says so in the states and the precedence
    assert C["bulk_normal"]["level"] == "organ"
    assert any("NEVER clears a cell-type" in p for p in C["bulk_normal"]["precedence_vs_single_cell"])
    assert any("never overrides a bulk positive" in p.lower() or
               "NEVER overrides a bulk positive" in p
               for p in C["bulk_normal"]["precedence_vs_single_cell"])
    # every organ with GTEx coverage needs both halves: a required cell-type compartment too
    required_organs = {c["organ"] for c in T["compartments"]
                       if c["tier"] == "A" and c["role"] == "required"}
    for organ in set(ob) - no_bulk:
        assert organ in required_organs, organ


def test_bulk_threshold_has_a_sensitivity_grid_and_a_stated_rationale():
    b = C["thresholds"]["bulk_normal"]
    assert b["primary" if "primary" in b else "expressed"]["primary"] == 1.0
    assert b["expressed"]["sensitivity"] == [0.5, 5.0]
    assert "convention, not a standard" in b["rationale"]
    assert "None is a validated CAR-T safety threshold" in open(
        REPO / "config" / "decision_contract.yaml").read()


def test_tumor_axis_labels_are_total():
    t = C["tumor_terms"]
    assert {"not_evaluable", "not_detected", "low", "moderate", "high_malignant",
            "high_median_low_prevalence"} <= set(t)
    # exhaustive over (evaluable?, median bucket, majority_detected)
    def label(n_evaluable, median, majority, any_detected):
        if n_evaluable == 0:
            return "not_evaluable"
        if not any_detected:
            return "not_detected"
        if median >= 0.50:
            return "high_malignant" if majority else "high_median_low_prevalence"
        return "moderate" if median >= 0.10 else "low"
    seen = set()
    for n in (0, 3):
        for median in (0.0, 0.05, 0.3, 0.9):
            for majority in (True, False):
                for any_detected in (True, False):
                    seen.add(label(n, median, majority, any_detected))
    assert seen == {"not_evaluable", "not_detected", "low", "moderate", "high_malignant",
                    "high_median_low_prevalence"}
    assert "Tested" in t["totality"]
    # zero evaluable patients is not absence from the tumor
    assert "NOT reported as absent" in t["not_evaluable"]
    # and a patient with no non-malignant reference is never malignant_restricted by default
    loc = t["localization"]
    assert "not_assessable" in loc["nonmalignant_reference_required"]
    assert "never the\n      default" in loc["nonmalignant_reference_required"] or \
        "never the default" in " ".join(loc["nonmalignant_reference_required"].split())
    assert "not_assessable" in loc["cohort_not_assessable"]


def test_adt_requires_a_verified_positive_control():
    q = C["thresholds"]["adt"]["qualified_antibody"]
    keys = {k for item in q for k in item}
    assert {"exact_gene_mapping", "isotype_control", "positive_control_passed"} == keys
    assert "qc_failed" in C["thresholds"]["adt"]["failed_or_unverified"]
    assert "never negative evidence" in C["thresholds"]["adt"]["failed_or_unverified"]
    reg = T["adt_positive_controls"]
    assert reg["status"] == "empty_for_pilot" and reg["entries"] == []


def test_freeze_pins_both_rule_files():
    rf = B["rule_files"]
    assert rf["decision_contract"]["path"] == "config/decision_contract.yaml"
    assert rf["liability_tiers"]["path"] == "config/liability_tiers.yaml"
    for k in ("decision_contract", "liability_tiers"):
        assert rf[k]["status_at_freeze"] == "approved_provisional"
        if B["status"] == "frozen":
            h = rf[k]["sha256_at_freeze"]
            assert isinstance(h, str) and len(h) == 64, k
            import hashlib
            actual = hashlib.sha256((REPO / rf[k]["path"]).read_bytes()).hexdigest()
            assert h == actual, f"{k}: frozen hash {h} != file {actual}"
    assert C["status"] == T["status"] == "approved_provisional"
    if B["status"] == "frozen":
        assert B["frozen_on"] and B["decision_contract"]["sha256_at_freeze"] == \
            rf["decision_contract"]["sha256_at_freeze"]


def test_benchmark_terms_are_defined_in_the_contract():
    tumor = set(C["tumor_terms"]) | set(C["tumor_terms"]["localization"])
    labels = {"consistent", "coverage_limited", "discordance", "failure", "recovered"}
    for b in B["benchmarks"]:
        for axis in ("tumor_signal", "localization"):
            for term in (b.get(axis) or {}).get("acceptable", []):
                assert term in tumor, (b["gene"], term)
        ls = b.get("liability_state") or {}
        assert set(ls.get("possible", [])) <= GATE_STATES
        assert set(ls.get("outcome_labels", {})) <= GATE_STATES
        assert set(ls.get("outcome_labels", {}).values()) <= labels
        assert "expected_percentile_band" not in (b.get("eligible_rank") or {}), b["gene"]
    ctl = B["controls"]["normal_tissue_liability"]
    ids = {c["id"] for c in T["compartments"]}
    for g in ctl["genes"]:
        assert g["required_trigger"] in ids, g
    assert set(ctl["outcome_labels"].values()) <= labels
    assert B["decision_contract"]["path"] == "config/decision_contract.yaml"
