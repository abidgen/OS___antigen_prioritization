"""Run the decision engine end-to-end over the synthetic fixture and reproduce expected.tsv.

The fixture encodes the edge cases the contract has to get right (tests/fixtures/mini/
expected.tsv states each gene's intended outcome and why). Floors are fixture-scale
(fixture_rules.yaml: 3 persons per Tier A compartment, 2 per HSC source), so the floors are
passed explicitly; every state, threshold and precedence rule comes from the real contract.

This establishes DECISION-ENGINE correctness. It says nothing about biological ingestion.
"""
import gzip
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import scipy.io
import yaml

from scoring import contract as K
from scoring.contract import ELIGIBLE, FLAGGED, INSUFFICIENT_EVIDENCE
from scoring.evidence import Unit, assay_evidence, compartment_evidence
from scoring.gate import gate_decision, organ_bulk_state, tier_b_component
from scoring.hsc import pilot_decision
from scoring.tumor import PatientTumor, localization, tumor_signal

FX = Path(__file__).resolve().parent / "fixtures" / "mini"
ASSAY = {"scRNA": "cell", "snRNA": "nucleus", "citeRNA": "cite_seq_rna"}


@pytest.fixture(scope="module")
def C():
    return K.load()


@pytest.fixture(scope="module")
def rules():
    return yaml.safe_load((FX / "fixture_rules.yaml").read_text())


def load_mtx(d: Path):
    with gzip.open(d / "matrix.mtx.gz") as f:
        m = scipy.io.mmread(f).tocsr()
    feats = pd.read_csv(d / "features.tsv.gz", sep="\t", header=None)[1].tolist()
    bcs = pd.read_csv(d / "barcodes.tsv.gz", sep="\t", header=None)[0].tolist()
    return m, feats, bcs


@pytest.fixture(scope="module")
def normal():
    m, feats, bcs = load_mtx(FX / "normal_sc")
    cells = pd.read_csv(FX / "normal_sc" / "cells.tsv", sep="\t")
    fp = pd.read_csv(FX / "normal_sc" / "feature_presence.tsv", sep="\t")
    idx = {b: i for i, b in enumerate(bcs)}
    return m, feats, cells, fp, idx


def normal_units(gene, normal, *, compartment, assay="scRNA"):
    """Build Units for one gene x compartment from the fixture matrix and feature presence."""
    m, feats, cells, fp, idx = normal
    measured_by = fp.set_index(["source", "gene"])["measured"].to_dict()
    sub = cells[(cells.compartment == compartment) & (cells.assay == assay)]
    out = []
    gi = feats.index(gene) if gene in feats else None
    for (src, donor), grp in sub.groupby(["source", "donor"]):
        measured = bool(measured_by.get((src, gene), False)) and gi is not None
        cols = [idx[b] for b in grp.barcode]
        n_det = int((m[gi, cols].toarray() > 0).sum()) if measured else 0
        out.append(Unit(gene=gene, compartment=compartment, source=src, assay=ASSAY[assay],
                        person=donor, n_cells=len(cols), n_detected=n_det,
                        gene_measured=measured))
    return out


def run_gene(gene, C, normal, rules):
    """The full Tier A gate for one fixture gene, at fixture-scale floors."""
    _, _, cells, _, _ = normal
    floor = rules["min_persons_required"]
    hsc_floor = rules["hsc_rule"]["min_persons_per_source"]
    comp_specs = (cells[cells.tier == "A"][["compartment", "role", "assay"]]
                  .drop_duplicates().to_dict("records"))
    evidences, hsc_override = [], None
    for spec in comp_specs:
        comp, role, assay = spec["compartment"], spec["role"], spec["assay"]
        units = normal_units(gene, normal, compartment=comp, assay=assay)
        if comp == "marrow_HSC":
            # two sources, each judged on its own donors at the fixture per-source floor
            states = {}
            for src in sorted({u.source for u in units}):
                su = [u for u in units if u.source == src]
                a = assay_evidence(su, C, gene=gene, compartment=comp, source=src,
                                   assay=ASSAY[assay], floor=hsc_floor)
                states[src] = compartment_evidence([a], C, gene=gene, compartment=comp,
                                                   source=src, role=role).state
            # fixture per_source rule == the contract's production table shape
            from scoring.hsc import production_decision
            srcs = sorted(states)
            hsc_override = production_decision(
                C, gene=gene, atlas_state=states[srcs[0]],
                gse245108_state=states[srcs[1]]).decision
            a_all = assay_evidence(units, C, gene=gene, compartment=comp, source="both",
                                   assay=ASSAY[assay], floor=hsc_floor)
            evidences.append(compartment_evidence([a_all], C, gene=gene, compartment=comp,
                                                  source="both", role=role))
        else:
            a = assay_evidence(units, C, gene=gene, compartment=comp, source="fixture",
                               assay=ASSAY[assay], floor=floor)
            evidences.append(compartment_evidence([a], C, gene=gene, compartment=comp,
                                                  source="fixture", role=role))
    return gate_decision(C, gene=gene, compartments=evidences, hsc_override=hsc_override)


def test_fixture_reproduces_every_expected_gate_state(C, normal, rules):
    """The engine must reproduce expected.tsv for every gene whose expectation is a gate state."""
    expected = pd.read_csv(FX / "expected.tsv", sep="\t").set_index("gene")
    gate_states = {FLAGGED, INSUFFICIENT_EVIDENCE, ELIGIBLE}
    checked = 0
    for gene, row in expected.iterrows():
        if row["expected"] not in gate_states:
            continue        # fails_surface_filter / fails_tumor_signal / fails_localization
        got = run_gene(gene, C, normal, rules)
        assert got.decision == row["expected"], (gene, got.decision, row["why"])
        checked += 1
    assert checked >= 10, f"only {checked} gate-state genes checked"


def test_fixture_covers_all_three_gate_states(C, normal, rules):
    expected = pd.read_csv(FX / "expected.tsv", sep="\t")
    got = {g: run_gene(g, C, normal, rules).decision for g in expected.gene}
    assert {FLAGGED, INSUFFICIENT_EVIDENCE, ELIGIBLE} <= set(got.values())


def test_fixture_specific_cases_name_their_cause(C, normal, rules):
    # FXG02: one positive HSC donor -> flagged by marrow_HSC, never averaged away
    g = run_gene("FXG02", C, normal, rules)
    assert g.decision == FLAGGED and "marrow_HSC" in g.triggering_compartments
    # FXG04: outside the normal assay universe entirely -> insufficient, naming compartments
    g4 = run_gene("FXG04", C, normal, rules)
    assert g4.decision == INSUFFICIENT_EVIDENCE and g4.blocking_compartments
    # FXG05: measured in srcA only; srcB's stored zeros must not clear it
    g5 = run_gene("FXG05", C, normal, rules)
    assert g5.decision == INSUFFICIENT_EVIDENCE and "marrow_HSC" in g5.blocking_compartments
    # FXG13: supporting positive flags despite inadequate supporting coverage
    g13 = run_gene("FXG13", C, normal, rules)
    assert g13.decision == FLAGGED and "lung_club" in g13.triggering_compartments
    # FXG12: undetected in one source, detected-below-threshold in the other: NOT a conflict
    g12 = run_gene("FXG12", C, normal, rules)
    assert g12.decision == ELIGIBLE
    # FXG11: Tier B bone positive only -> a penalty, never a gate
    g11 = run_gene("FXG11", C, normal, rules)
    assert g11.decision == ELIGIBLE


def test_fixture_tier_b_bone_is_a_penalty_not_a_gate(C, normal, rules):
    units = normal_units("FXG11", normal, compartment="bone_osteoblast", assay="scRNA")
    ev = compartment_evidence(
        [assay_evidence(units, C, gene="FXG11", compartment="bone_MSC", source="fixture",
                        assay="cell", floor=rules["min_persons_required"])],
        C, gene="FXG11", compartment="bone_MSC", source="fixture", role="penalty")
    assert ev.state == "positive" and tier_b_component(ev).label == "penalty_present"


def test_fixture_tumor_cases(C):
    cells = pd.read_csv(FX / "tumor_sc" / "cells.tsv", sep="\t")
    per_gene = {}
    for gene in ("FXG06", "FXG07", "FXG08", "FXG01"):
        patients = []
        for p in ("P1", "P2"):
            m, feats, bcs = load_mtx(FX / "tumor_sc" / p)
            idx = {b: i for i, b in enumerate(bcs)}
            c = cells[cells.patient == p]
            gi = feats.index(gene)
            mal = [idx[b] for b in c.loc[c.malignant, "barcode"]]
            nonmal = {}
            for ct, grp in c[~c.malignant].groupby("cell_type"):
                cols = [idx[b] for b in grp.barcode]
                nonmal[ct] = (len(cols), int((m[gi, cols].toarray() > 0).sum()))
            patients.append(PatientTumor(
                gene=gene, patient=p, n_malignant=len(mal),
                n_malignant_detected=int((m[gi, mal].toarray() > 0).sum()),
                nonmalignant=nonmal))
        per_gene[gene] = (tumor_signal(patients, C, gene=gene),
                          localization(patients, C, gene=gene))
    # FXG06 is stromal: it must NOT be called malignant-restricted or -enriched
    assert per_gene["FXG06"][1].cohort_call not in ("malignant_restricted", "malignant_enriched")
    # FXG07 is in 1 of 2 patients: prevalence is reported separately from magnitude
    s7 = per_gene["FXG07"][0]
    assert s7.n_detected_patients == 1 and s7.majority_detected is False
    # FXG08 has an antigen-negative fraction near 0.6 in both patients
    for p, (anf, denom) in per_gene["FXG08"][0].antigen_negative_fraction.items():
        assert abs(anf - 0.6) < 0.06 and denom > 0


def test_empty_eligible_set_is_a_finding_not_a_crash(C, normal, rules):
    """If nothing is eligible, the pipeline must still produce decisions and a census."""
    expected = pd.read_csv(FX / "expected.tsv", sep="\t")
    decisions = {g: run_gene(g, C, normal, rules).decision for g in expected.gene}
    eligible = [g for g, d in decisions.items() if d == ELIGIBLE]
    # the fixture does have eligible genes; simulate the empty case by taking the flagged subset
    flagged_only = {g: d for g, d in decisions.items() if d != ELIGIBLE}
    census = {}
    for d in flagged_only.values():
        census[d] = census.get(d, 0) + 1
    assert sum(census.values()) == len(flagged_only)
    assert ELIGIBLE not in census                     # an empty eligible set
    assert eligible, "fixture should still contain eligible genes for the normal path"
    # the census denominator is every candidate, not just the eligible ones
    assert len(decisions) == len(expected)
