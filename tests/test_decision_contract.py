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


def test_evidence_states_are_the_four():
    assert EVID == {"positive", "negative_adequate", "negative_inadequate", "unmeasured"}
    assert set(C["expression_state"]) - {"below_threshold"} == {
        "unmeasured", "undetected", "detected_below_threshold", "above_threshold"}


def test_gate_tables_cover_every_state():
    req, sup = C["gate"]["required_compartment"], C["gate"]["supporting_compartment"]
    assert set(req) == EVID and set(sup) == EVID
    assert req["positive"] == sup["positive"] == "flagged"
    # a supporting compartment never blocks and never clears
    assert not {"insufficient_evidence", "cleared"} & set(sup.values())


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
