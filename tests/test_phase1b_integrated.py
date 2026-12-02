"""Regression tests for the corrected full-feature tumour evidence and the integrated outputs.

These enforce SEMANTICS, not stored numbers where a number would just be a copy of the output:
a gene the assay measured must never be recorded as unmeasured, missing evidence must never be
recorded as a zero, and every candidate must appear in every integrated table. Each test skips
if its input has not been generated, so the suite still runs on a clean checkout.
"""
import hashlib
from pathlib import Path

import pandas as pd
import pytest

from scoring import contract as K

REPO = Path(__file__).resolve().parents[1]
IP = REPO / "data" / "interim" / "phase1b"

MEASURED_STATES = {"measured_undetected", "measured_detected_below_threshold",
                   "meets_detection_threshold_in_at_least_one_patient",
                   "measured_no_evaluable_patient"}


@pytest.fixture(scope="module")
def C():
    return K.load()


def need(p: Path):
    if not p.exists():
        pytest.skip(f"{p.relative_to(REPO)} not generated")
    return p


# ------------------------------------------------------------------ full feature availability
def test_full_feature_universe_is_identical_across_all_eleven_archives():
    """Feature availability is a cohort property only because every patient archive carries the
    same CellRanger feature space. If that ever stops being true it must be handled per
    patient, so the check is asserted rather than assumed."""
    a = pd.read_csv(need(IP / "tumor_feature_availability_per_patient.tsv"), sep="\t")
    assert len(a) == 11
    assert a.identical_to_BC10.astype(str).isin(["True", "true"]).all()
    assert set(a.n_feature_rows) == {32864}
    assert set(a.n_unique_symbols) == {32832}


def test_full_feature_summary_covers_every_measured_candidate():
    f = pd.read_csv(need(IP / "tumor_full_feature_gene_summary.tsv"), sep="\t")
    surf = f[f.is_surfaceome_candidate.astype(str).isin(["True", "true"])]
    assert len(surf) == 2801 and surf.gene.is_unique
    measured = surf[surf.in_cellranger_reference.astype(str).isin(["True", "true"])]
    assert len(measured) == 2687
    assert set(measured.feature_status) <= MEASURED_STATES
    # the 452 recovered genes carry real per-patient evidence
    rec = surf[surf.filter_status == "removed_by_min_3_cell_filter"]
    assert len(rec) == 452
    assert (rec.n_evaluable_patients == 11).all(), "all 11 patients are evaluable for them"
    assert set(rec.feature_status) <= MEASURED_STATES


def test_missing_is_never_recorded_as_undetected():
    """The feature-presence rule, enforced on the output: a gene absent from the assay's
    reference must be `unmeasured`, never `undetected`, and must carry no detection fraction."""
    f = pd.read_csv(need(IP / "tumor_full_feature_gene_summary.tsv"), sep="\t")
    unmeasured = f[f.feature_status == "unmeasured_absent_from_reference"]
    assert len(unmeasured) == 114
    assert not unmeasured.in_cellranger_reference.astype(str).isin(["True", "true"]).any()
    assert unmeasured.median_detection_fraction.isna().all()
    assert (unmeasured.tumor_signal == "unmeasured_in_cohort").all()
    assert (unmeasured.localization == "not_assessable").all()
    assert int(unmeasured.n_patients_meeting_threshold.sum()) == 0
    # and the converse: a measured-undetected gene has a REAL zero, with a denominator
    und = f[f.feature_status == "measured_undetected"]
    assert len(und) > 0
    assert (und.n_evaluable_patients > 0).all()
    assert (und.median_detection_fraction == 0).all()
    assert (und.total_malignant_umis == 0).all()


def test_full_feature_per_patient_rows_use_the_primary_cell_labels():
    p = pd.read_parquet(need(IP / "tumor_full_feature_patient_expression.parquet"))
    assert p.gene.nunique() == 2689          # 2,801 + 2 proxies - 114 absent
    assert p.patient.nunique() == 11
    assert len(p) == p.gene.nunique() * 11
    # the malignant denominator must be the primary classification's, identical per patient
    per_patient = p.groupby("patient").n_malignant.nunique()
    assert (per_patient == 1).all(), "the malignant denominator varies within a patient"
    assert int(p.groupby("patient").n_malignant.first().sum()) == 31135
    # a detection count can never exceed its denominator
    assert (p.n_malignant_detected <= p.n_malignant).all()


# ------------------------------------------------------------------ attrition
def test_eligible40_attrition_separates_availability_from_expression():
    a = pd.read_csv(need(IP / "eligible40_attrition.tsv"), sep="\t")
    d = pd.read_csv(need(IP / "eligible40_integrated.tsv"), sep="\t")
    assert len(d) == 40 and d.gene.is_unique
    # all 40 were measured by the assay; 17 were removed by preprocessing, not unmeasured
    assert (d.feature_availability == "measured_by_assay").all()
    assert int((d.preprocessing_filter_status == "removed_by_min_3_cell_filter").sum()) == 17
    assert set(d.full_feature_status) <= MEASURED_STATES
    # the threshold criterion must name the approved threshold explicitly
    thr = a[a.criterion.str.contains("detection-fraction threshold")]
    assert len(thr) == 1, "the attrition step must state the approved threshold"
    assert "at least 1 patient" in thr.criterion.iloc[0] or ">= 1 patient" in thr.criterion.iloc[0]
    # unavailable evidence is not counted as a biological failure
    topo = a[a.criterion.str.startswith("extracellular")]
    assert "UNAVAILABLE" in topo.note.iloc[0]
    assert (d.surface_topology.str.startswith("unavailable")).all()
    # Tier B bone is never a qualified negative, and HSC clearance stays provisional
    assert not d.tier_b_bone_MSC_is_qualified_negative.any()
    assert (d.tier_b_bone_MSC_state == "negative_inadequate").all()
    assert (d.hsc_status.str.contains("provisional")).all()
    assert (d.hsc_status.str.contains("not_production_clearance")).all()


# ------------------------------------------------------------------ integrated evidence
def test_integrated_evidence_table_has_exactly_the_candidate_universe():
    T = pd.read_csv(need(IP / "integrated_pilot_candidate_evidence.tsv.gz"), sep="\t")
    assert len(T) == 2801 and T.gene.is_unique
    u = pd.read_csv(need(IP / "candidate_universe.tsv"), sep="\t", comment="#")
    surf = set(u[u.candidate.astype(str).isin(["True", "true"])].gene)
    assert set(T.gene) == surf
    # GD2 proxies are NOT in it and live in their own file
    E = pd.read_csv(need(IP / "integrated_pilot_proxy_and_control_evidence.tsv"), sep="\t")
    proxies = E[E.record_type == "gd2_proxy_enzyme"]
    assert len(proxies) == 2
    assert not proxies.gene.isin(T.gene).any()
    assert proxies.never_ranked_against_protein_candidates.all()


def test_integrated_evidence_distinguishes_every_required_state():
    T = pd.read_csv(need(IP / "integrated_pilot_candidate_evidence.tsv.gz"), sep="\t")
    assert set(T.tumour_feature_availability) == {"measured_by_assay",
                                                  "unmeasured_absent_from_reference"}
    assert set(T.tumour_observed_state) == MEASURED_STATES.intersection(
        set(T.tumour_observed_state)) | {"unmeasured_absent_from_reference"}
    assert int((T.tumour_observed_state == "unmeasured_absent_from_reference").sum()) == 114
    assert int((T.tumour_observed_state == "measured_undetected").sum()) > 0
    assert int((T.tumour_observed_state == "measured_detected_below_threshold").sum()) > 0
    # unavailable evidence is explicit and is never a biological failure
    assert (T.extracellular_topology == "unavailable_uniprot_topology_not_ingested").all()
    assert not T.extracellular_topology_is_biological_failure.any()
    assert not T.tier_b_bone_MSC_is_qualified_negative.any()
    assert (T.hsc_status.str.contains("not_production_clearance")).all()
    assert set(T.protein_evidence) <= {"rna_only", "measured_ADT_unqualified",
                                       "imputed_infinityflow"}
    # non-evaluable patients are named rather than implied
    assert "tumour_nonevaluable_patients" in T.columns
    # the gate decision is one of exactly the three contract states
    assert set(T.liability_decision) == {"flagged", "insufficient_evidence",
                                         "eligible_for_exploratory_ranking"}
    assert int((T.liability_decision == "eligible_for_exploratory_ranking").sum()) == 40


def test_the_two_counts_of_114_are_different_sets():
    """114 candidates are absent from the CellRanger reference, and 114 are on the pediatric
    atlas ADT panel. The numbers coincide; the sets must not be conflated."""
    T = pd.read_csv(need(IP / "integrated_pilot_candidate_evidence.tsv.gz"), sep="\t")
    absent = set(T.loc[T.tumour_feature_availability == "unmeasured_absent_from_reference",
                       "gene"])
    adt = set(T.loc[T.protein_evidence == "measured_ADT_unqualified", "gene"])
    assert len(absent) == 114 and len(adt) == 114
    assert absent.isdisjoint(adt)


# ------------------------------------------------------------------ classification sensitivity
def test_per_patient_classification_sensitivity_is_propagated():
    """A burden-percentile variant must recompute the high-burden consensus membership, not
    inherit the primary one, and the propagated primary must reproduce the stored primary."""
    s = pd.read_csv(need(IP / "classification_downstream_summary.tsv"), sep="\t")
    prop = s[s.consensus == "propagated"]
    assert len(prop) >= 5
    primary = s[s.is_primary.astype(str).isin(["True", "true"])]
    assert len(primary) == 1
    assert int(primary.malignant.iloc[0]) == 31135
    assert int(primary.non_malignant.iloc[0]) == 43816
    assert int(primary.indeterminate.iloc[0]) == 24056
    assert int(primary.evaluable_patients.iloc[0]) == 11
    pr = pd.read_csv(need(IP / "classification_consensus_propagation.tsv"), sep="\t")
    # per patient, per variant: the consensus membership is recorded, and it MOVES with the
    # percentile (that is what propagation means)
    piv = pr.pivot_table(index="patient", columns="variant",
                         values="n_high_burden_consensus_members", aggfunc="first")
    p90 = [c for c in piv.columns if "p90" in c][0]
    p99 = [c for c in piv.columns if "p99" in c][0]
    assert (piv[p90] >= piv[p99]).all(), "a lower percentile must admit at least as many"
    assert (piv[p90] > piv[p99]).any(), "membership must actually change with the percentile"
    # the marker-only variant must be labelled as having no CNV evidence
    mo = s[s.variant == "marker_only_NO_cnv"]
    assert len(mo) == 1 and not bool(mo.has_cnv_evidence.iloc[0])


def test_classification_variants_do_not_rescue_any_candidate():
    """No CNV-based variant produces a benchmark at high_malignant, a stromal-control failure,
    or a liability-eligible candidate at moderate/high. Recorded so a later change is visible."""
    s = pd.read_csv(need(IP / "classification_downstream_summary.tsv"), sep="\t")
    cnv = s[s.has_cnv_evidence.astype(str).isin(["True", "true"])]
    assert (cnv.n_benchmarks_high_malignant == 0).all()
    assert (cnv.n_benchmarks_malignant_restricted_or_enriched == 0).all()
    assert (cnv.n_stromal_controls_failing == 0).all()
    assert (cnv.n_eligible40_moderate_or_high == 0).all()


def test_doublet_sensitivity_preserves_the_primary_and_states_its_scope():
    a = pd.read_csv(need(IP / "doublet_method_agreement.tsv"), sep="\t")
    assert len(a) == 11
    # both methods are reported with their own counts, and the four cells of agreement
    for col in ("scrublet_doublets", "scdblfinder_doublets", "both", "either",
                "scrublet_only", "scdblfinder_only", "neither"):
        assert col in a.columns
    assert (a.both <= a[["scrublet_doublets", "scdblfinder_doublets"]].min(axis=1)).all()
    assert (a.either == a.scrublet_doublets + a.scdblfinder_doublets - a.both).all()
    assert (a.neither == a.n_qc_passing_cells - a.either).all()
    d = pd.read_csv(need(IP / "doublet_downstream_sensitivity.tsv"), sep="\t")
    assert set(d.variant) == {"primary_scrublet_only", "exclude_scdblfinder_doublets"}
    i = pd.read_csv(need(IP / "doublet_cnv_impact.tsv"), sep="\t")
    # the rerun criteria are recorded per patient, so the targeted-rerun decision is auditable
    assert {"reference_change_material", "consensus_change_material"} <= set(i.columns)


# ------------------------------------------------------------------ localization scenarios
def test_localization_scenarios_report_continuous_evidence_not_only_categories():
    l = pd.read_csv(need(IP / "localization_bounds.tsv"), sep="\t")
    for col in ("pooled_f_malignant", "pooled_f_established_nonmalignant",
                "pooled_f_indeterminate_named_mesenchymal",
                "pooled_f_indeterminate_uncertain_proliferating",
                "enrichment_ratio_primary",
                "enrichment_ratio_scenario_as_nonmalignant", "all_groups_below_tau"):
        assert col in l.columns, col
    # named mesenchymal lineages are kept separate from uncertain/proliferating
    assert (l.pooled_f_indeterminate_named_mesenchymal
            != l.pooled_f_indeterminate_uncertain_proliferating).any()
    # most eligible candidates sit below tau everywhere, so category stability is not evidence
    el = l[l.is_liability_eligible.astype(str).isin(["True", "true"])]
    assert int(el.all_groups_below_tau.sum()) >= 20
    # LRRC15's enrichment is not robust to the least favourable scenario
    r = l[l.gene == "LRRC15"]
    if len(r):
        assert float(r.enrichment_ratio_primary.iloc[0]) >= 2.0
        assert float(r.enrichment_ratio_scenario_as_nonmalignant.iloc[0]) < 2.0


# ------------------------------------------------------------------ bulk
def test_gse21257_bulk_is_53_samples_and_separate_from_localization():
    b = pd.read_csv(need(IP / "gse21257_bulk_expression.tsv"), sep="\t")
    measured = b[b.bulk_state == "measured"]
    assert set(measured.n_samples) == {53}
    assert (measured.n_detected_primary <= 53).all()
    # the prespecified threshold sensitivity is present and ordered as percentiles require
    assert (measured.n_detected_sensitivity_low >= measured.n_detected_primary).all()
    assert (measured.n_detected_primary >= measured.n_detected_sensitivity_high).all()
    # unmapped probes carry no gene-level evidence, never a zero
    unmapped = b[b.bulk_state == "unmapped_on_gpl10295"]
    assert unmapped.prevalence.isna().all()
    assert (unmapped.n_samples == 0).all()


def test_gse16091_holdout_is_still_untouched_by_the_bulk_analysis():
    """GSE16091 must stay off the development graph: nothing staged, nothing referenced."""
    assert not (REPO / "data" / "raw" / "GSE16091").exists()
    for f in sorted((REPO / "scripts" / "phase1b").glob("*.py")):
        assert "GSE16091" not in f.read_text() or "Do not access GSE16091" in f.read_text() \
            or "NOT touched" in f.read_text() or "not touched" in f.read_text(), f.name


# ------------------------------------------------------------------ manifests
def _manifest_entries(man: Path) -> dict:
    """{published path: (sha256, bytes)} for the hash lines of a manifest."""
    entries = {}
    for line in man.read_text().splitlines():
        parts = line.split()
        if len(parts) == 3 and len(parts[0]) == 64 and parts[1].isdigit():
            entries[parts[2]] = (parts[0], int(parts[1]))
    return entries


def test_every_manifest_is_well_formed_and_nonempty():
    mans = sorted(IP.glob("*MANIFEST*.txt"))
    if not mans:
        pytest.skip("no manifest generated")
    for m in mans:
        e = _manifest_entries(m)
        assert e, f"{m.name} has no sha256/bytes/path lines"
        assert m.read_text().startswith("#"), f"{m.name} has no header comment"


def test_the_primary_tumour_phase_manifest_still_verifies_exactly():
    """The primary tumour analysis must not have been silently regenerated."""
    m = need(IP / "TUMOR_PHASE_MANIFEST.txt")
    e = _manifest_entries(m)
    assert len(e) >= 30
    for rel, (digest, size) in e.items():
        f = REPO / rel
        assert f.exists(), f"{rel} recorded in TUMOR_PHASE_MANIFEST.txt is missing"
        assert f.stat().st_size == size, f"{rel} changed size since the manifest was published"
        assert hashlib.sha256(f.read_bytes()).hexdigest() == digest, (
            f"{rel} CHANGED: a primary tumour-phase result was overwritten")


def test_drift_from_a_published_manifest_is_always_superseded_in_writing():
    """A file may differ from a published manifest only when a LATER versioned manifest covers
    the same path and states what it supersedes. Silent overwriting fails here."""
    mans = sorted(IP.glob("*MANIFEST*.txt"))
    if not mans:
        pytest.skip("no manifest generated")
    superseding = {}
    for m in mans:
        head = "\n".join(l for l in m.read_text().splitlines() if l.startswith("#"))
        if "SUPERSEDES" in head.upper():
            for rel in _manifest_entries(m):
                superseding.setdefault(rel, []).append((m.name, head))
    for m in mans:
        for rel, (digest, _size) in _manifest_entries(m).items():
            f = REPO / rel
            if not f.exists():
                continue
            if hashlib.sha256(f.read_bytes()).hexdigest() == digest:
                continue
            assert rel in superseding, (
                f"{rel} differs from {m.name} and no superseding manifest covers it")
            names = [n for n, _ in superseding[rel]]
            assert any(n != m.name for n in names), (
                f"{rel} drifted from {m.name} and only {m.name} covers it")


def test_the_manifest_tool_refuses_to_overwrite_a_published_snapshot():
    """Regression for the defect this replaced: make_manifest.sh rewrote every manifest with a
    new timestamp on each run, so a published snapshot could vanish without trace."""
    tool = REPO / "scripts" / "phase1b" / "make_manifest.py"
    assert tool.exists(), "the manifest tool must be the immutable Python version"
    assert not (REPO / "scripts" / "phase1b" / "make_manifest.sh").exists(), (
        "the overwriting shell version must be gone")
    src = tool.read_text()
    assert "not overwritten (immutable snapshot)" in src
    assert "--verify-only" in src


def test_the_four_manifest_groups_are_separately_identified():
    """A correction to one stage must not rewrite another stage's record, so each output group
    has its own manifest."""
    for name in ("TUMOR_PHASE_MANIFEST.txt", "FULL_FEATURE_MANIFEST.txt",
                 "SENSITIVITY_MANIFEST_v2.txt", "INTEGRATED_PILOT_MANIFEST.txt"):
        need(IP / name)
    tp = set(_manifest_entries(IP / "TUMOR_PHASE_MANIFEST.txt"))
    ff = set(_manifest_entries(IP / "FULL_FEATURE_MANIFEST.txt"))
    ip_ = set(_manifest_entries(IP / "INTEGRATED_PILOT_MANIFEST.txt"))
    assert tp.isdisjoint(ff), "the full-feature correction must not re-record primary outputs"
    assert tp.isdisjoint(ip_)


def test_the_verifier_never_exits_zero_on_a_tree_it_did_not_check():
    """Regression for a defect in the verifier itself: `sys.argv[1]` was taken as the output
    directory, so `make_manifest.py --verify-only` set the directory to the literal string
    "--verify-only", globbed no manifests, found no drift and exited 0 without checking
    anything. A verifier that passes silently is worse than no verifier."""
    import subprocess
    import sys as _sys
    tool = REPO / "scripts" / "phase1b" / "make_manifest.py"
    src = tool.read_text()
    assert "sys.argv[1] if len(sys.argv) > 1" not in src, (
        "a flag must not be consumable as the output directory")
    # a directory that does not exist must fail loudly, never verify-nothing-and-pass
    r = subprocess.run([_sys.executable, "-I", str(tool),
                        str(REPO / "no_such_output_dir"), "--verify-only"],
                       capture_output=True, text=True)
    assert r.returncode != 0, "a missing output directory must not exit 0"
    # the real tree still verifies, and still exits 1 while SENSITIVITY_MANIFEST v1 is superseded
    r = subprocess.run([_sys.executable, "-I", str(tool), str(IP), "--verify-only"],
                       capture_output=True, text=True, cwd=REPO)
    assert "TUMOR_PHASE_MANIFEST.txt" in r.stdout, "the primary manifest must be checked"
    assert "34 verified | OK" in r.stdout, (
        "all 34 primary tumour-phase outputs must still verify exactly:\n" + r.stdout)


def test_the_measured_candidate_universe_reconciles_and_excludes_gd2_proxies():
    """Regression for a reporting error: the gene summary carries 2,803 rows -- the 2,801
    surfaceome candidates PLUS the two GD2 synthesis-enzyme proxies, which have no liability
    decision because they are never ranked against protein candidates. A crosstab against the
    gate silently drops a NaN gate, so a binned table summed to 2,687 while the prose said
    2,689 measured 'candidates'. The proxies must be excluded explicitly, not incidentally."""
    import pandas as pd
    g = pd.read_csv(need(IP / "tumor_full_feature_gene_summary.tsv"), sep="\t")
    dec = pd.read_csv(need(IP / "liability_candidate_decisions.tsv"), sep="\t")

    assert len(dec) == 2801 and dec.gene.nunique() == 2801
    assert len(g) == 2803, "the summary should carry the 2,801 candidates plus the 2 GD2 proxies"

    extra = sorted(set(g.gene) - set(dec.gene))
    assert extra == ["B4GALNT1", "ST8SIA1"], (
        f"only the GD2 proxies may lack a liability decision; found {extra}")

    measured = g[g.in_cellranger_reference == True]                       # noqa: E712
    cand = measured[measured.gene.isin(set(dec.gene))]
    unmeasured = g[(g.in_cellranger_reference == False)                   # noqa: E712
                   & g.gene.isin(set(dec.gene))]
    assert len(cand) == 2687, len(cand)
    assert len(unmeasured) == 114, len(unmeasured)
    assert len(cand) + len(unmeasured) == 2801

    # the proxies must never be counted as candidates, in either direction
    assert not cand.gene.isin(["B4GALNT1", "ST8SIA1"]).any()

    # and the diagnostic's two headline counts must hold on the candidate universe alone
    assert int((cand.median_detection_fraction >= 0.10).sum()) == 238
    assert int((cand.median_detection_fraction >= 0.50).sum()) == 19
    # every candidate clearing the moderate floor is gate-flagged: that IS the finding
    gate = dec.set_index("gene").decision
    clearing = cand[cand.median_detection_fraction >= 0.10].gene.map(gate)
    assert (clearing == "flagged").all(), (
        "a non-flagged candidate clears the moderate floor: the empty-set diagnosis changed")


def test_the_external_signature_comparison_holds():
    """The README's strongest claim is that an independently published nine-gene osteosarcoma
    surface-target signature is largely removed by this pilot's Tier A gate. Pin it, so the
    claim cannot drift away from the evidence table it rests on.

    Source: Moquin-Beaudry et al., Nat Commun 2026, doi:10.1038/s41467-026-74603-x (GSE293065).
    Gene symbols only; none of that study's data is ingested here."""
    import pandas as pd
    nine = ["FRMD6", "ANKH", "LRRC15", "PTH1R", "MXRA8", "CLMP", "MMP14", "RHBDL2", "IFITM5"]
    dec = pd.read_csv(need(IP / "liability_candidate_decisions.tsv"), sep="\t").set_index("gene")
    g = pd.read_csv(need(IP / "tumor_full_feature_gene_summary.tsv"), sep="\t").set_index("gene")

    present = [x for x in nine if x in dec.index]
    assert len(present) == 7, f"expected 7 of the 9 in the surfaceome universe, got {present}"
    assert set(nine) - set(present) == {"FRMD6", "IFITM5"}

    states = dec.loc[present, "decision"]
    assert (states == "flagged").sum() == 6
    assert states.loc["LRRC15"] == "eligible_for_exploratory_ranking"
    assert int(dec.loc["ANKH", "n_triggering"]) == 24, "ANKH must trigger every assayed compartment"
    assert int(dec.loc["LRRC15", "n_triggering"]) == 0

    # the point of the comparison: these are not low-expression misses, they clear the floor
    flagged = [x for x in present if states.loc[x] == "flagged"]
    assert (g.loc[flagged, "median_detection_fraction"] >= 0.10).all(), (
        "the comparison's force depends on these clearing the tumour floor and being flagged "
        "anyway")


def test_the_two_source_hsc_production_rule_was_exercised_and_only_shrinks():
    """The pilot cleared all 40 on one source under an approved provisional bound. The approved
    two-source production rule must be evaluable, must never emit the pilot's provisional state,
    and must never GROW the cleared set -- its table has no path that upgrades a non-clearing
    combination."""
    import pandas as pd
    t = pd.read_csv(need(IP / "hsc_production_decision.tsv"), sep="\t")
    dec = pd.read_csv(need(IP / "liability_candidate_decisions.tsv"), sep="\t")
    assert len(t) == 2801

    assert (t.floor_applied == 5).all(), "production applies 5 qualified donors per source"
    assert not (t.production_hsc_decision == "cleared_provisional").any(), (
        "the pilot's provisional state must not leak into a production decision")
    assert set(t.production_hsc_decision) <= {"cleared", "flagged", "insufficient_evidence"}

    # a positive in EITHER source flags; clearance needs both negative_adequate
    pos = t[(t.atlas_state == "positive") | (t.gse245108_state == "positive")]
    assert (pos.production_hsc_decision == "flagged").all()
    cl = t[t.production_hsc_decision == "cleared"]
    assert (cl.atlas_state == "negative_adequate").all()
    assert (cl.gse245108_state == "negative_adequate").all()

    # unmeasured is never an implied zero
    un = t[t.atlas_state == "unmeasured"]
    assert (un.production_hsc_decision == "insufficient_evidence").all()

    # the second source must actually discriminate, or the rule is ceremonial
    newly = t[(t.atlas_state == "negative_adequate") & (t.gse245108_state == "positive")]
    assert len(newly) == 126, len(newly)

    # the 40 gate survivors all clear, and the set did not grow
    e40 = set(dec.loc[dec.decision == "eligible_for_exploratory_ranking", "gene"])
    f = t[t.gene.isin(e40)]
    assert len(f) == 40
    assert (f.production_hsc_decision == "cleared").all()
    assert e40.isdisjoint(set(newly.gene)), "no gate survivor may be among the newly flagged"


def test_topology_is_evidence_not_a_gate_and_gpi_anchors_are_handled():
    """Extracellular accessibility became an evidence state. Two things must not regress:
    a GPI-anchored protein must not be called non-extracellular (ALPL, this project's own
    benchmark, has no transmembrane TOPO_DOM), and an inferred annotation must not be reported
    as if it were experimental."""
    import pandas as pd
    t = pd.read_csv(need(IP / "candidate_topology_evidence.tsv"), sep="\t")
    assert len(t) == 2801

    # GPI case: a TOPO_DOM-only rule would get these wrong
    for g in ("ALPL", "FOLR1"):
        r = t[t.gene == g].iloc[0]
        assert r.topology_state == "extracellular_gpi_anchored", (g, r.topology_state)
        assert bool(r.is_gpi_anchored) is True

    # the experimental/inferred split must be kept, not collapsed to a boolean
    ann = t[t.topology_state == "extracellular_domain_annotated"]
    assert set(ann.evidence_basis.dropna()) <= {"experimental", "inferred_sequence_model"}
    assert (ann.evidence_basis == "inferred_sequence_model").sum() > \
           (ann.evidence_basis == "experimental").sum(), (
        "most membrane topology is predicted; if this flips, re-read the annotation basis")

    # unavailable stays absent evidence
    assert "unavailable_no_reviewed_uniprot_entry" in set(t.topology_state)

    # the structural finding about the gate survivors
    dec = pd.read_csv(need(IP / "liability_candidate_decisions.tsv"), sep="\t")
    e40 = set(dec.loc[dec.decision == "eligible_for_exploratory_ranking", "gene"])
    f = t[t.gene.isin(e40)]
    assert len(f) == 40
    small = f[f.max_ectodomain_residues.notna() & (f.max_ectodomain_residues < 50)]
    assert len(small) == 14, len(small)
    assert "CCKAR" in set(small.gene), (
        "CCKAR meets the tumour detection threshold AND has a tiny ectodomain: that combination "
        "is the point of this evidence layer")


def test_decision_packets_rest_on_a_premise_that_still_holds():
    """The packets exist because six published targets clear this pipeline's tumour floor and
    are removed by the liability gate. If either half of that stopped being true the packets
    would be making an argument the data no longer supports, so pin both halves."""
    import pandas as pd
    SIX = ["MXRA8", "MMP14", "PTH1R", "ANKH", "CLMP", "RHBDL2"]
    pk = REPO / "results" / "decision_packets"
    assert pk.is_dir(), "run scripts/phase1b/decision_packets.py"

    dec = pd.read_csv(need(IP / "liability_candidate_decisions.tsv"), sep="\t").set_index("gene")
    gene = pd.read_csv(need(IP / "tumor_full_feature_gene_summary.tsv"), sep="\t").set_index("gene")

    for g in SIX:
        assert (pk / f"{g}.md").is_file(), g
        assert dec.loc[g, "decision"] == "flagged", g
        assert gene.loc[g, "median_detection_fraction"] >= 0.10, (
            f"{g} no longer clears the tumour floor: the packets' premise is gone")
    assert dec.loc["LRRC15", "decision"] != "flagged", "LRRC15 is the one survivor of the nine"
    assert int(dec.loc["ANKH", "n_triggering"]) == 24

    # every packet must carry the no-clinical-claim disclaimer; these name real published targets
    for g in SIX:
        t = (pk / f"{g}.md").read_text()
        assert "clinically unsafe" in t and "not a toxicity prediction" in t, g
        assert "no causal or clinical claims" in t, g

    # the uncomfortable comparison must survive regeneration, not be quietly dropped
    readme = (pk / "README.md").read_text()
    assert "1.71" in readme and "lower enrichment" in readme, (
        "the survivor's weaker enrichment ratio is reported on purpose; do not remove it")


def test_the_interactive_views_empty_target_region_claim_holds():
    """The published figure shades the region a viable candidate would occupy and its caption
    says nothing is in it. That is a claim about every candidate, not only eligible ones, and
    it is the figure's whole point -- so pin it here rather than only inside the app."""
    import pandas as pd
    dec = pd.read_csv(need(IP / "liability_candidate_decisions.tsv"), sep="\t")
    gene = pd.read_csv(need(IP / "tumor_full_feature_gene_summary.tsv"), sep="\t")
    m = dec.merge(gene[["gene", "median_detection_fraction", "in_cellranger_reference"]],
                  on="gene")
    m = m[m.in_cellranger_reference == True]                            # noqa: E712
    box = m[(m.median_detection_fraction >= 0.10) & (m.n_triggering <= 2)]
    assert len(box) == 0, (
        f"a candidate now sits in the shaded 'target region': {sorted(box.gene)}. "
        f"app/dashboard.py's caption claims that region is empty and must be corrected.")

    html = REPO / "results" / "candidate_landscape.html"
    assert html.is_file(), "run app/dashboard.py"
    # collapse whitespace: the caption is prose in HTML, so line wrapping is arbitrary and a
    # phrase can straddle a newline
    t = " ".join(html.read_text().split())
    assert "not a toxicity prediction" in t and "no causal or clinical claims" in t, (
        "the standalone figure is shareable on its own; it must carry its own disclaimers")
    assert "composite rank is computed or implied" in t
