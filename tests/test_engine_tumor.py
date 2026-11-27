"""Implementation tests for the tumor axes and benchmark/control classification."""
import pytest

from scoring import contract as K
from scoring.benchmarks import (ASSAY_SCOPE_ONLY, CONSISTENT, COVERAGE_LIMITED, DISCORDANCE,
                                FAILURE, RECOVERED, benchmark_outcome, classify_axis,
                                control_genes, gd2_proxy_genes, liability_control_outcome,
                                stromal_control_outcome)
from scoring.contract import ELIGIBLE, FLAGGED, INSUFFICIENT_EVIDENCE
from scoring.tumor import (HIGH_MALIGNANT, HIGH_MEDIAN_LOW_PREVALENCE, LOW, MALIGNANT_ENRICHED,
                           MALIGNANT_RESTRICTED, MIXED, MODERATE, NONMALIGNANT_DOMINANT,
                           NOT_ASSESSABLE, NOT_DETECTED, NOT_EVALUABLE, PatientTumor, SHARED,
                           bulk_signal, localization, patient_localization, tumor_signal)


@pytest.fixture(scope="module")
def C():
    return K.load()


def pt(patient, n_mal=100, f=0.0, nonmal=None, measured=True, n_indet=0):
    return PatientTumor(gene="G1", patient=patient, n_malignant=n_mal,
                        n_malignant_detected=int(round(f * n_mal)), gene_measured=measured,
                        nonmalignant=nonmal or {}, n_indeterminate=n_indet)


# ------------------------------------------------------------------ magnitude + prevalence
def test_zero_evaluable_tumor_patients(C):
    """Below the malignant-cell denominator, or gene unmeasured: not_evaluable, NOT absent."""
    thin = [pt(f"P{i}", n_mal=C.min_cells_per_person - 1, f=0.9) for i in range(11)]
    s = tumor_signal(thin, C, gene="G1")
    assert s.label == NOT_EVALUABLE and s.n_evaluable == 0 and s.median_f is None
    unmeasured = [pt(f"P{i}", n_mal=500, f=0.0, measured=False) for i in range(11)]
    assert tumor_signal(unmeasured, C, gene="G1").label == NOT_EVALUABLE
    # not_evaluable must be distinguishable from not_detected
    zero = [pt(f"P{i}", n_mal=500, f=0.0) for i in range(11)]
    assert tumor_signal(zero, C, gene="G1").label == NOT_DETECTED


def test_magnitude_categories_are_total_and_exclusive(C):
    cases = {
        0.0: NOT_DETECTED,      # nothing detected anywhere
        0.05: NOT_DETECTED,     # uniformly below tau: no patient is detected at all
        0.30: MODERATE,
        0.90: HIGH_MALIGNANT,
    }
    for f, expected in cases.items():
        patients = [pt(f"P{i}", n_mal=200, f=f) for i in range(11)]
        s = tumor_signal(patients, C, gene="G1")
        assert s.label == expected, (f, s.label)


def test_low_requires_at_least_one_detected_patient(C):
    # median 0.05 but one patient above tau -> low
    patients = [pt(f"P{i}", n_mal=200, f=0.05) for i in range(10)] + [pt("P10", n_mal=200, f=0.6)]
    s = tumor_signal(patients, C, gene="G1")
    assert s.label == LOW and s.n_detected_patients == 1


def test_exact_half_prevalence_is_not_a_majority(C):
    """majority is STRICTLY more than half: 5 of 10 detected is not a majority."""
    patients = [pt(f"P{i}", n_mal=200, f=0.9) for i in range(5)] + \
               [pt(f"Q{i}", n_mal=200, f=0.0) for i in range(5)]
    s = tumor_signal(patients, C, gene="G1")
    assert s.n_evaluable == 10 and s.n_detected_patients == 5
    assert s.majority_detected is False
    # one more detected patient tips it to a majority
    patients2 = [pt(f"P{i}", n_mal=200, f=0.9) for i in range(6)] + \
                [pt(f"Q{i}", n_mal=200, f=0.0) for i in range(4)]
    assert tumor_signal(patients2, C, gene="G1").majority_detected is True
    # 11 evaluable patients (the real cohort size): 6 detected is a majority, 5 is not
    odd6 = [pt(f"P{i}", n_mal=200, f=0.9) for i in range(6)] + \
           [pt(f"Q{i}", n_mal=200, f=0.0) for i in range(5)]
    odd5 = [pt(f"P{i}", n_mal=200, f=0.9) for i in range(5)] + \
           [pt(f"Q{i}", n_mal=200, f=0.0) for i in range(6)]
    assert tumor_signal(odd6, C, gene="G1").majority_detected is True
    assert tumor_signal(odd5, C, gene="G1").majority_detected is False


def test_high_median_low_prevalence_is_reachable_only_with_an_even_denominator(C):
    """The label needs median >= 0.50 AND no majority. With n even the median is the mean of
    the two middle patients, so the undetected half can sit just under tau while the detected
    half is near 1.0 and the median still clears 0.50. With n ODD the median IS a single
    patient's value, so median >= 0.50 forces a majority and the label is unreachable. The
    engine must produce the label in the first case and never in the second."""
    even = [pt(f"P{i}", n_mal=200, f=1.0) for i in range(5)] + \
           [pt(f"Q{i}", n_mal=200, f=0.09) for i in range(5)]      # 0.09 < tau = 0.10
    s = tumor_signal(even, C, gene="G1")
    assert s.n_evaluable == 10 and s.n_detected_patients == 5
    assert s.median_f == pytest.approx(0.545) and s.median_f >= C.high_malignant_median
    assert s.majority_detected is False and s.label == HIGH_MEDIAN_LOW_PREVALENCE
    # odd denominator: median >= 0.50 implies a majority, so the label cannot occur
    for n_hi in range(0, 12):
        odd = [pt(f"P{i}", n_mal=200, f=1.0) for i in range(n_hi)] + \
              [pt(f"Q{i}", n_mal=200, f=0.09) for i in range(11 - n_hi)]
        assert tumor_signal(odd, C, gene="G1").label != HIGH_MEDIAN_LOW_PREVALENCE, n_hi


def test_antigen_negative_fraction_carries_its_denominator(C):
    p = pt("P1", n_mal=250, f=0.4)
    assert p.antigen_negative_fraction == pytest.approx(0.6)
    s = tumor_signal([p] + [pt(f"P{i}", n_mal=250, f=0.4) for i in range(2, 12)], C, gene="G1")
    anf, denom = s.antigen_negative_fraction["P1"]
    assert anf == pytest.approx(0.6) and denom == 250
    # unmeasured gene has no fraction at all, not 1.0
    assert pt("P2", n_mal=250, f=0.0, measured=False).antigen_negative_fraction is None


def test_detection_threshold_boundary_per_patient(C):
    tau = C.tumor_detect_fraction
    at = PatientTumor(gene="G1", patient="P1", n_malignant=100, n_malignant_detected=10)
    below = PatientTumor(gene="G1", patient="P2", n_malignant=100, n_malignant_detected=9)
    from scoring.tumor import patient_detected
    assert patient_detected(at, C) is True and patient_detected(below, C) is False
    thin = PatientTumor(gene="G1", patient="P3", n_malignant=5, n_malignant_detected=5)
    assert patient_detected(thin, C) is None     # not evaluable, not False


# ------------------------------------------------------------------ localization
def test_missing_nonmalignant_reference_is_not_assessable(C):
    """Without a qualifying non-malignant class, malignant_restricted is never the default."""
    p = pt("P1", n_mal=300, f=0.8, nonmal={})
    lab, why = patient_localization(p, C)
    assert lab == NOT_ASSESSABLE and why == "no_qualifying_nonmalignant_reference"
    # a non-malignant class below the cell floor does not qualify either
    p2 = pt("P2", n_mal=300, f=0.8, nonmal={"macrophage": (10, 0)})
    assert patient_localization(p2, C)[0] == NOT_ASSESSABLE
    loc = localization([p, p2], C, gene="G1")
    assert loc.cohort_call == NOT_ASSESSABLE and loc.n_assessable == 0


def test_localization_categories(C):
    big = (200, 0)          # qualifying non-malignant class, nothing detected
    cases = [
        (0.8, {"mac": (200, 0)}, MALIGNANT_RESTRICTED),
        (0.8, {"mac": (200, 40)}, MALIGNANT_ENRICHED),        # 0.2 >= tau, 0.8 >= 2x0.2
        (0.3, {"mac": (200, 40)}, SHARED),                     # 0.3 < 2 x 0.2
        (0.05, {"mac": (200, 60)}, NONMALIGNANT_DOMINANT),
        (0.05, {"mac": (200, 2)}, NOT_DETECTED),
    ]
    for f, nonmal, expected in cases:
        assert patient_localization(pt("P", n_mal=300, f=f, nonmal=nonmal), C)[0] == expected, \
            (f, nonmal)


def test_cohort_localization_majority_else_mixed(C):
    restricted = [pt(f"P{i}", n_mal=300, f=0.8, nonmal={"mac": (200, 0)}) for i in range(6)]
    shared = [pt(f"Q{i}", n_mal=300, f=0.3, nonmal={"mac": (200, 40)}) for i in range(4)]
    assert localization(restricted + shared, C, gene="G1").cohort_call == MALIGNANT_RESTRICTED
    half = restricted[:3] + shared[:3]
    assert localization(half, C, gene="G1").cohort_call == MIXED


def test_enrichment_ratio_boundary(C):
    """ratio = 2.0: exactly twofold counts as enriched."""
    assert C.enrichment_ratio == 2.0
    exact = pt("P", n_mal=300, f=0.4, nonmal={"mac": (200, 40)})     # 0.4 == 2 x 0.2
    assert patient_localization(exact, C)[0] == MALIGNANT_ENRICHED
    under = pt("P", n_mal=300, f=0.39, nonmal={"mac": (200, 40)})
    assert patient_localization(under, C)[0] == SHARED


# ------------------------------------------------------------------ bulk (separate estimand)
def test_bulk_signal_is_relative_and_per_cohort(C):
    values = {f"S{i}": (5.0 if i < 30 else 0.1) for i in range(53)}
    pctl = {f"S{i}": 1.0 for i in range(53)}
    b = bulk_signal(values, pctl, gene="G1", cohort="GSE21257")
    assert b.n_samples == 53 and b.n_detected == 30 and b.majority_detected
    missing = bulk_signal({f"S{i}": None for i in range(53)}, pctl, gene="G1", cohort="GSE21257")
    assert missing.missing_probe and missing.n_samples == 0 and not missing.majority_detected


# ------------------------------------------------------------------ benchmarks and controls
def test_benchmark_axes_use_the_frozen_expectations(C):
    o = benchmark_outcome(C, gene="LRRC15", tumor_signal=HIGH_MALIGNANT,
                          localization=MALIGNANT_RESTRICTED, liability_state=ELIGIBLE)
    assert o.axes["tumor_signal"].label == CONSISTENT
    assert o.axes["localization"].label == CONSISTENT
    assert o.axes["liability_state"].label == CONSISTENT
    # LRRC15 flagged is a prespecified discordance, not a failure
    assert benchmark_outcome(C, gene="LRRC15", liability_state=FLAGGED
                             ).axes["liability_state"].label == DISCORDANCE
    # a stromal localization call for LRRC15 is a recorded failure
    assert benchmark_outcome(C, gene="LRRC15", localization=NONMALIGNANT_DOMINANT
                             ).axes["localization"].label == FAILURE


def test_erbb2_eligible_is_a_discordance_and_flagged_is_expected(C):
    assert benchmark_outcome(C, gene="ERBB2", liability_state=FLAGGED
                             ).axes["liability_state"].label == CONSISTENT
    assert benchmark_outcome(C, gene="ERBB2", liability_state=ELIGIBLE
                             ).axes["liability_state"].label == DISCORDANCE
    assert benchmark_outcome(C, gene="ERBB2", liability_state=INSUFFICIENT_EVIDENCE
                             ).axes["liability_state"].label == COVERAGE_LIMITED


def test_alpl_is_scored_as_recovery_neither_way(C):
    o = benchmark_outcome(C, gene="ALPL", tumor_signal=HIGH_MALIGNANT,
                          localization=MALIGNANT_RESTRICTED, liability_state=FLAGGED)
    assert o.counts_as_recovery is False
    assert all(a.label == ASSAY_SCOPE_ONLY for a in o.axes.values())


def test_unassessable_benchmark_outcomes_are_coverage_limited_not_failure(C):
    assert benchmark_outcome(C, gene="CD276", tumor_signal=NOT_EVALUABLE
                             ).axes["tumor_signal"].label == COVERAGE_LIMITED
    assert benchmark_outcome(C, gene="LRRC15", localization=NOT_ASSESSABLE
                             ).axes["localization"].label == COVERAGE_LIMITED
    # high median but not a majority: a prevalence discordance, not a failure
    assert benchmark_outcome(C, gene="CD276", tumor_signal=HIGH_MEDIAN_LOW_PREVALENCE
                             ).axes["tumor_signal"].label == DISCORDANCE


def test_rank_is_descriptive_and_percentile_needs_twenty_eligible(C):
    o = benchmark_outcome(C, gene="LRRC15", liability_state=ELIGIBLE, rank=3, n_eligible=12)
    assert o.rank == 3 and o.percentile is None            # n < 20: ordinal only
    o2 = benchmark_outcome(C, gene="LRRC15", liability_state=ELIGIBLE, rank=5, n_eligible=100)
    assert o2.percentile == pytest.approx(0.05)
    assert "eligible_rank" not in o2.axes                  # not an evaluation axis


def test_eleven_controls_are_present_and_classified(C):
    cg = control_genes(C)
    assert len(cg["stromal_signal"]) == 5 and len(cg["normal_tissue_liability"]) == 6
    assert len(cg["stromal_signal"]) + len(cg["normal_tissue_liability"]) == 11
    # liability control: recovered ONLY when flagged by the compartment it tests
    assert liability_control_outcome(C, gene="CD34", gate_state=FLAGGED,
                                     triggering_compartments=("marrow_HSC",)).label == RECOVERED
    assert liability_control_outcome(C, gene="CD34", gate_state=FLAGGED,
                                     triggering_compartments=("heart_endothelium",)
                                     ).label == FAILURE
    # insufficient evidence is never recovery
    assert liability_control_outcome(C, gene="NPHS1", gate_state=INSUFFICIENT_EVIDENCE
                                     ).label == COVERAGE_LIMITED
    assert liability_control_outcome(C, gene="NPHS1", gate_state=ELIGIBLE).label == FAILURE
    # stromal control: ranking as malignant-restricted is a failure
    assert stromal_control_outcome(C, gene="PTPRC",
                                   cohort_localization=MALIGNANT_RESTRICTED).label == FAILURE
    assert stromal_control_outcome(C, gene="PTPRC",
                                   cohort_localization=NONMALIGNANT_DOMINANT).label == CONSISTENT


def test_gd2_proxy_is_separate_from_the_candidate_set(C):
    assert sorted(gd2_proxy_genes(C)) == ["B4GALNT1", "ST8SIA1"]
    benches = {b["gene"] for b in C.benchmarks["benchmarks"]}
    assert not benches & set(gd2_proxy_genes(C))
