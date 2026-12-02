"""Real-input ingestion tests: the staged biological data, not the synthetic fixture.

These check that ingestion preserves identity and does not turn missing evidence into zeros.
Each test skips if its input is not staged, so the suite still runs on a clean checkout.
"""
from pathlib import Path

import pandas as pd
import pytest

from scoring import contract as K

REPO = Path(__file__).resolve().parents[1]
IP = REPO / "data" / "interim" / "phase1b"
RAW = REPO / "data" / "raw"


@pytest.fixture(scope="module")
def C():
    return K.load()


def need(p: Path):
    if not p.exists():
        pytest.skip(f"{p.relative_to(REPO)} not generated")
    return p


# ------------------------------------------------------------------ candidate universe
def test_candidate_universe_is_the_full_surfaceome_and_keeps_unmeasured_genes():
    u = pd.read_csv(need(IP / "candidate_universe.tsv"), sep="\t", comment="#")
    cand = u[u.candidate.astype(str).isin(["True", "true"])]
    assert len(cand) == 2801 and cand.gene.is_unique
    # genes Census never measured are still candidates
    absent = cand[~cand.in_census_extract.astype(str).isin(["True", "true"])]
    assert len(absent) == 32
    assert absent.candidate.astype(str).isin(["True", "true"]).all()
    # the eleven prespecified benchmark/control genes are all inside the denominator
    assert int(cand.benchmark.astype(str).isin(["True", "true"]).sum()) == 5
    assert int(cand.control_stromal.astype(str).isin(["True", "true"]).sum()) == 5
    assert int(cand.control_liability.astype(str).isin(["True", "true"]).sum()) == 6
    # GD2 proxy enzymes are not protein candidates
    assert int(u.gd2_proxy.astype(str).isin(["True", "true"]).sum()) == 0


# ------------------------------------------------------------------ atlas (counts <-> metadata)
def test_atlas_count_to_metadata_join_was_verified():
    jc = pd.read_csv(need(IP / "atlas_join_check.tsv"), sep="\t")
    assert set(jc.assay) == {"RNA", "ADT"}
    assert jc.colnames_identical_to_meta_rownames.astype(str).str.upper().eq("TRUE").all()
    assert (jc.n_cells == jc.n_meta_cells).all() and (jc.n_cells == 90710).all()
    assert (jc.n_only_in_counts == 0).all() and (jc.n_only_in_meta == 0).all()


def test_atlas_label_transfer_and_imputed_assays_are_excluded():
    ex = pd.read_csv(need(IP / "atlas_excluded_assays.tsv"), sep="\t")
    reasons = dict(zip(ex.assay, ex.reason))
    assert reasons["predicted_ADT_Stuart"] == "imputed_protein_never_merged"
    assert all(v == "label_transfer_prediction" for k, v in reasons.items()
               if k.startswith("prediction.score"))
    assert reasons["SCT"] == "normalized_derivative_of_RNA"


def test_atlas_cell_counts_reproduce_the_recorded_facts():
    ev = pd.read_csv(need(IP / "atlas_evidence.tsv"), sep="\t")
    cells = ev[["compartment", "donor", "enrichment", "n_cells"]].drop_duplicates()
    per = cells.groupby("compartment").n_cells.sum()
    assert per["marrow_HSC"] == 4826        # liability_tiers floor_facts
    assert per["bone_MSC"] == 588
    assert ev.donor.nunique() == 9
    # MSC: 7 of 9 donors reach the 20-cell minimum (config note)
    msc = cells[cells.compartment == "bone_MSC"].groupby("donor").n_cells.sum()
    assert int((msc >= 20).sum()) == 7


def test_atlas_adt_panel_overlap_is_measured_through_the_antibody_map(C):
    """The audited figures. An earlier run compared antibody names (Hu.CD101) to HGNC symbols
    and wrongly reported 0 overlap; the antibody->gene map gives 114 for the atlas panel.
    Separately, 114 is the ATLAS panel alone, not the union across both panels (160)."""
    a = pd.read_csv(need(IP / "adt_surfaceome_pediatric_atlas.tsv"), sep="\t")
    g = pd.read_csv(need(IP / "adt_surfaceome_gse245108.tsv"), sep="\t")
    u = pd.read_csv(need(IP / "adt_surfaceome_union.tsv"), sep="\t")
    assert len(a) == 114 and len(g) == 118 and len(u) == 160
    assert len(set(a.gene) & set(g.gene)) == 72
    # the stored Phase 0b column is the atlas panel, not the union
    surf = pd.read_csv(REPO / "data/interim/phase0b/surfaceome_measurability_by_protein.tsv",
                       sep="\t")
    assert set(surf.loc[surf.adt_exact.astype(bool), "hgnc_symbol"].dropna()) == set(a.gene)
    f = pd.read_csv(need(IP / "atlas_features.tsv"), sep="\t")
    f["measured"] = f.measured.astype(str).str.upper().eq("TRUE")
    assert int(f[(f.assay == "RNA") & f.measured].gene.nunique()) == 2694


def test_adt_is_unqualified_so_the_pilot_gate_stays_rna_only(C):
    """The gate is RNA-only because no positive-control pair is registered, NOT because the
    panel is empty. Unqualified ADT must neither flag nor clear."""
    reg = C.tiers["adt_positive_controls"]
    assert reg["status"] == "empty_for_pilot" and reg["entries"] == []
    pe = pd.read_csv(need(IP / "candidate_protein_evidence.tsv"), sep="\t")
    assert not pe.adt_qualified.any()
    on_panel = pe[pe.on_any_adt_panel.astype(str).isin(["True", "true"])]
    assert len(on_panel) == 160
    assert (on_panel.adt_qc == "qc_failed_no_positive_control").all()
    # candidates on the atlas panel report measured protein, for reporting only
    assert int((pe.protein_evidence == "measured_ADT_unqualified").sum()) == 114


# ------------------------------------------------------------------ Census
def test_census_feature_presence_is_applied_before_aggregation():
    d = pd.read_parquet(need(IP / "census_donor_evidence.parquet"))
    unmeasured = d[~d.gene_measured]
    assert len(unmeasured) > 0
    # an unmeasured (person, dataset, gene) must carry no detection and no fraction
    assert (unmeasured.n_detected == 0).all()
    assert unmeasured.detection_fraction.isna().all()
    # a measured row's fraction is a real number
    meas = d[d.gene_measured]
    assert meas.detection_fraction.notna().all()
    assert (meas.detection_fraction <= 1.0).all()


def test_census_compartments_are_the_configured_seventeen(C):
    cmp_ev = pd.read_csv(need(IP / "census_compartment_evidence.tsv"), sep="\t")
    configured = set(C.compartment_ids(tier="A")) - {"marrow_HSC",
                                                     "marrow_early_progenitors"}
    assert set(cmp_ev.compartment) == configured
    assert cmp_ev.gene.nunique() == 2769          # genes present in the extract matrices
    # brain pericytes and endothelium stay separate
    assert {"brain_pericyte", "brain_endothelium"} <= set(cmp_ev.compartment)


def test_census_assays_are_not_pooled(C):
    a = pd.read_csv(need(IP / "census_assay_evidence.tsv"), sep="\t")
    # every row's assay must be accepted for its compartment by config
    for comp, g in a.groupby("compartment"):
        accepted = {"cell": "cell", "nucleus": "nucleus"}
        allowed = set(C.compartment(comp)["accepted_assays"])
        assert set(g.assay) <= allowed, (comp, set(g.assay) - allowed)
    # snRNA rows only exist for the three compartments that accept it
    sn = set(a[a.assay == "nucleus"].compartment)
    assert sn <= {"heart_cardiomyocyte", "brain_pericyte", "brain_endothelium"}
    # each row's tau matches its assay's configured threshold
    for assay, g in a.groupby("assay"):
        assert set(g.tau.round(6)) == {round(C.detection_threshold(assay), 6)}


# ------------------------------------------------------------------ GTEx
def test_gtex_tissue_mapping_and_donor_counts_match_config(C):
    t = pd.read_csv(need(IP / "gtex_tissue_evidence.tsv"), sep="\t")
    cfg = {x["smtsd"]: x for s in C.organ_bulk.values() for x in s["tissues"]}
    assert set(t.tissue) == set(cfg)
    for tissue, g in t.groupby("tissue"):
        assert set(g.donors) == {cfg[tissue]["donors"]}
        assert set(g.clears_capable) == {bool(cfg[tissue]["clears"])}
    # Kidney - Medulla may flag but never clear
    med = t[t.tissue == "Kidney - Medulla"]
    assert not med.clears_capable.any() and med.donors.iloc[0] < C.bulk_min_donors_for_clearance


def test_gtex_absent_genes_are_unmeasured_not_zero():
    t = pd.read_csv(need(IP / "gtex_tissue_evidence.tsv"), sep="\t")
    absent = t[~t.in_gtex_gene_model]
    assert absent.gene.nunique() == 60
    assert absent.median_tpm.isna().all()        # no zeros substituted
    assert not absent.above_threshold.any()
    o = pd.read_csv(need(IP / "gtex_organ_evidence.tsv"), sep="\t")
    for gene in absent.gene.unique()[:5]:
        states = set(o[(o.gene == gene) & (~o.organ.isin(["bone", "bone_marrow"]))].organ_state)
        assert states == {"unmeasured"}


def test_gtex_bone_and_marrow_bulk_are_absent_and_do_not_block(C):
    o = pd.read_csv(need(IP / "gtex_organ_evidence.tsv"), sep="\t")
    for organ in sorted(C.no_bulk_organs):
        assert set(o[o.organ == organ].organ_state) == {"absent"}
    dec = pd.read_csv(need(IP / "liability_candidate_decisions.tsv"), sep="\t")
    # absence is recorded as a note, never as a blocking organ
    assert dec.blocking_organs.fillna("").str.contains("bone").sum() == 0
    assert dec.notes.fillna("").str.contains("bulk:bone:absent").any()


# ------------------------------------------------------------------ tumor inputs
def test_gse152048_archives_are_patient_resolved_and_skip_mac_junk():
    s = pd.read_csv(need(IP / "gse152048_ingest_check.tsv"), sep="\t")
    assert len(s) == 11
    assert s.orientation_genes_x_cells.astype(str).str.upper().eq("TRUE").all()
    assert s.dir_matches_patient.astype(str).str.upper().eq("TRUE").all()
    assert int(s.n_barcodes.sum()) == 130761      # raw, pre-QC, from the 11 GEO archives
    assert int(s.n_mac_junk.sum()) == 37          # skipped, not read as data
    assert s.n_features.nunique() == 1 and int(s.n_features.iloc[0]) == 32864


def test_gse21257_is_53_samples_on_one_platform():
    m = pd.read_csv(need(IP / "gse21257_ingest_check.tsv"), sep="\t")
    assert int(m.n_samples.iloc[0]) == 53 and m.platform.iloc[0] == "GPL10295"
    assert int(m.n_missing_values.iloc[0]) == 0
    assert not bool(m.any_negative.iloc[0])


def test_gse16091_holdout_is_untouched():
    assert not (RAW / "GSE16091").exists()
    for p in IP.glob("*"):
        if p.is_file() and p.suffix in (".tsv", ".parquet"):
            assert "16091" not in p.name


# ------------------------------------------------------------------ the integrated gate
def test_coverage_census_covers_the_full_denominator():
    c = pd.read_csv(need(IP / "coverage_census.tsv"), sep="\t")
    assert int(c.n_candidates.sum()) == 2801
    assert set(c.decision) == {"flagged", "insufficient_evidence",
                               "eligible_for_exploratory_ranking"}
    assert set(c.denominator) == {2801}
    dec = pd.read_csv(need(IP / "liability_candidate_decisions.tsv"), sep="\t")
    assert len(dec) == 2801 and dec.gene.is_unique
    for state, n in zip(c.decision, c.n_candidates):
        assert int((dec.decision == state).sum()) == n


def test_missingness_is_recorded_even_for_flagged_candidates():
    dec = pd.read_csv(need(IP / "liability_candidate_decisions.tsv"), sep="\t")
    flagged = dec[dec.decision == "flagged"]
    # a flagged candidate can still have blocking-compartment missingness recorded
    assert flagged.blocking_compartments.fillna("").str.len().gt(0).any()


def test_benchmarks_and_controls_on_the_liability_axis():
    r = pd.read_csv(need(IP / "benchmark_liability_report.tsv"), sep="\t")
    b = r[r.kind == "benchmark"].set_index("gene")
    assert b.loc["LRRC15", "liability_state"] == "eligible_for_exploratory_ranking"
    assert b.loc["LRRC15", "liability_label"] == "consistent"
    assert b.loc["ALPL", "liability_label"] == "assay_scope_check"
    assert not bool(b.loc["ALPL", "counts_as_recovery"])
    for g in ("FOLR1", "CD276", "ERBB2"):
        assert b.loc[g, "liability_state"] == "flagged"
        assert b.loc[g, "liability_label"] == "consistent"
    ctl = r[r.kind == "control_liability"]
    assert len(ctl) == 6 and (ctl.liability_label == "recovered").all()
    # the two tumor axes must be reported as pending, never as passes
    assert (b.tumor_signal_axis == "pending_tumor_processing").all()
    stromal = r[r.kind == "control_stromal"]
    assert len(stromal) == 5
    assert (stromal.localization_axis == "pending_tumor_processing").all()
    assert (stromal.liability_label == "not_scored_at_this_axis").all()


# ------------------------------------------------------------------ denominator reconciliation
def test_candidate_denominator_reconciles_across_stages():
    """2,801 surfaceome candidates + 2 GD2 proxies = 2,803 requested. 566 are absent from the
    FILTERED tumour matrix, leaving 2,237 in it. The 566 are NOT one thing: 114 are absent from
    the CellRanger reference and genuinely unmeasured, and 452 were measured and removed by a
    preprocessing filter. No candidate is dropped from the evidence table."""
    r = pd.read_csv(need(IP / "candidate_denominator_reconciliation.tsv"), sep="\t")
    surf = r[r.in_surfaceome_candidate_universe.astype(str).isin(["True", "true"])]
    proxy = r[r.is_gd2_proxy.astype(str).isin(["True", "true"])]
    assert len(surf) == 2801
    assert len(proxy) == 2 and not proxy.in_surfaceome_candidate_universe.any()
    assert len(r) == 2803
    in_matrix = r[r.in_filtered_tumour_matrix.astype(str).isin(["True", "true"])]
    assert len(in_matrix) == 2237
    assert len(surf[surf.in_filtered_tumour_matrix.astype(str).isin(["True", "true"])]) == 2235
    # the semantic split of the 566
    unmeasured = r[r.feature_availability == "unmeasured_absent_from_reference"]
    recovered = r[r.preprocessing_filter_status == "removed_by_min_3_cell_filter"]
    assert len(unmeasured) == 114, "genes absent from the CellRanger reference"
    assert len(recovered) == 452, "genes measured but removed by the >=3-cell filter"
    assert len(unmeasured) + len(recovered) + len(in_matrix) == len(r)
    # a recovered gene is MEASURED, never 'unmeasured'
    assert (recovered.feature_availability == "measured_by_assay").all()
    assert (recovered.tumour_assessment_status == "evaluable_from_full_feature_recovery").all()
    assert not recovered.full_feature_status.str.startswith("unmeasured").any()
    # all 11 benchmark and control genes were measured by the assay
    for col in ("is_benchmark", "is_stromal_control", "is_liability_control"):
        sub = r[r[col].astype(str).isin(["True", "true"])]
        assert (sub.feature_availability == "measured_by_assay").all(), col


def test_feature_availability_is_distinct_from_observed_expression():
    """A gene removed by a preprocessing filter is measured. The semantic distinction must be
    carried by two separate fields, not collapsed into one 'unmeasured' bucket."""
    r = pd.read_csv(need(IP / "candidate_denominator_reconciliation.tsv"), sep="\t")
    assert {"feature_availability", "preprocessing_filter_status",
            "full_feature_status"} <= set(r.columns)
    assert set(r.feature_availability) == {"measured_by_assay",
                                           "unmeasured_absent_from_reference"}
    assert set(r.preprocessing_filter_status) == {"retained_in_filtered_matrix",
                                                  "removed_by_min_3_cell_filter",
                                                  "absent_from_cellranger_reference"}
    # the ONLY genes with an unmeasured observed state are the reference-absent ones
    unmeas_obs = r[r.full_feature_status == "unmeasured_absent_from_reference"]
    assert set(unmeas_obs.feature_availability) == {"unmeasured_absent_from_reference"}
    # and every measured gene carries a real observation
    meas = r[r.feature_availability == "measured_by_assay"]
    assert set(meas.full_feature_status) <= {
        "measured_undetected", "measured_detected_below_threshold",
        "meets_detection_threshold_in_at_least_one_patient",
        "measured_no_evaluable_patient"}


def test_liability_denominator_is_unchanged_by_the_tumour_analysis():
    """The liability census denominator must stay 2,801 regardless of tumour measurability."""
    c = pd.read_csv(need(IP / "coverage_census.tsv"), sep="\t")
    assert int(c.n_candidates.sum()) == 2801 and set(c.denominator) == {2801}
    r = pd.read_csv(need(IP / "candidate_denominator_reconciliation.tsv"), sep="\t")
    surf = r[r.in_surfaceome_candidate_universe.astype(str).isin(["True", "true"])]
    absent = surf[~surf.in_filtered_tumour_matrix.astype(str).isin(["True", "true"])]
    assert len(absent) == 566
    dec = pd.read_csv(need(IP / "liability_candidate_decisions.tsv"), sep="\t")
    assert absent.gene.isin(dec.gene).all()
