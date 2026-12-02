"""Implementation tests for lineage annotation and malignant-cell classification.

Synthetic data only: these establish that the classification rule behaves as
docs/malignant_cell_classification_spec.md says, independently of any biological input.
"""
import numpy as np
import pandas as pd
import pytest

from scoring.annotate import (ALSO_STROMAL_CONTROLS, MALIGNANCY_CANDIDATE_LINEAGES, MARKERS,
                              REFERENCE_LINEAGES, annotate, score_markers)
from scoring.malignancy import (CONF_DISCORDANT, CONF_INSUFFICIENT, CONF_LINEAGE_AND_CNV,
                                CONF_NONMALIGNANT, CONF_UNCERTAIN_AND_CNV, INDETERMINATE,
                                MALIGNANT, NON_MALIGNANT, classify,
                                cnv_burden_from_residuals, consensus_correlation,
                                evaluable_patients, evidence_confidence,
                                marker_only_classification)


# ------------------------------------------------------------------ annotation
def test_reference_lineages_exclude_tumor_lineage_and_osteoclasts():
    """Fibroblast/osteoblast/MSC must never be a CNV reference in an osteosarcoma, and
    osteoclasts are non-malignant but excluded from the reference set."""
    assert set(REFERENCE_LINEAGES) == {"T_NK", "myeloid", "B_plasma", "endothelial"}
    for forbidden in ("fibroblast", "osteoblastic", "chondroblastic", "osteoclast"):
        assert forbidden not in REFERENCE_LINEAGES
    # mesenchymal programs are malignancy CANDIDATES, never calls
    assert "osteoblastic" in MALIGNANCY_CANDIDATE_LINEAGES
    assert "osteoclast" not in MALIGNANCY_CANDIDATE_LINEAGES
    # an ambiguous marker profile is not evidence of being normal: `uncertain` stays a
    # candidate and must earn a malignant call from CNV evidence
    assert "uncertain" in MALIGNANCY_CANDIDATE_LINEAGES
    # pericytes are mesenchymal: candidates, and never a CNV reference
    assert "myocyte_pericyte" in MALIGNANCY_CANDIDATE_LINEAGES
    assert "myocyte_pericyte" not in REFERENCE_LINEAGES


def test_no_benchmark_or_candidate_gene_defines_a_lineage():
    """A lineage panel must not contain a benchmark gene, or the annotation would be circular
    with respect to that benchmark's outcome."""
    from scoring import contract as K
    C = K.load()
    benchmarks = {b["gene"] for b in C.benchmarks["benchmarks"]}
    all_markers = {g for v in MARKERS.values() for g in v}
    assert not (benchmarks & all_markers), benchmarks & all_markers
    # the only control genes used as markers are the canonical lineage ones, declared up front
    ctl = C.benchmarks["controls"]
    controls = {g["gene"] for g in ctl["stromal_signal"]["genes"]} | \
               {g["gene"] for g in ctl["normal_tissue_liability"]["genes"]}
    overlap = controls & all_markers
    assert overlap == ALSO_STROMAL_CONTROLS, overlap
    # ALPL appears in the osteoblastic panel only if it is not a benchmark -- it IS one, so it
    # must be absent
    assert "ALPL" not in all_markers or "ALPL" not in benchmarks


def fake_adata(n_per_cluster=60):
    import anndata as ad
    genes = sorted({g for v in MARKERS.values() for g in v})
    lineages = ["T_NK", "myeloid", "endothelial", "osteoblastic"]
    rows, obs_cluster = [], []
    rng = np.random.default_rng(0)
    for ci, lin in enumerate(lineages):
        idx = [genes.index(g) for g in MARKERS[lin] if g in genes]
        for _ in range(n_per_cluster):
            v = rng.normal(0.1, 0.05, len(genes))
            v[idx] += 3.0                      # the cluster's own panel is high
            rows.append(v)
            obs_cluster.append(str(ci))
    X = np.clip(np.array(rows), 0, None)
    a = ad.AnnData(X=X.astype(np.float32),
                   obs=pd.DataFrame({"leiden": pd.Categorical(obs_cluster)},
                                    index=[f"c{i}" for i in range(len(rows))]),
                   var=pd.DataFrame(index=pd.Index(genes, name="gene")))
    a.layers["lognorm"] = a.X.copy()
    return a, lineages


def test_annotation_recovers_engineered_lineages_at_cluster_level():
    a, lineages = fake_adata()
    res = annotate(a, cluster_key="leiden")
    assigned = res.cluster_table.assigned_lineage.tolist()
    assert assigned == lineages, assigned
    assert res.cluster_table.reference_eligible.tolist() == [True, True, True, False]
    assert res.cluster_table.malignancy_candidate.tolist() == [False, False, False, True]
    assert (res.obs.lineage.value_counts().reindex(lineages) == 60).all()


def test_ambiguous_cluster_is_uncertain_not_forced():
    a, _ = fake_adata()
    # flatten one cluster's signal so no panel wins by more than the margin
    mask = (a.obs.leiden == "3").to_numpy()
    a.X[mask] = 0.1
    a.layers["lognorm"] = a.X.copy()
    res = annotate(a, cluster_key="leiden", min_margin=0.15)
    assert res.cluster_table.loc["3", "assigned_lineage"] in ("uncertain", "other")
    assert not res.cluster_table.loc["3", "reference_eligible"]


# ------------------------------------------------------------------ CNV evidence
def test_cnv_burden_is_scaled_by_the_reference_cells():
    genes = [f"g{i}" for i in range(200)]
    ref_cells = [f"r{i}" for i in range(50)]
    mal_cells = [f"m{i}" for i in range(50)]
    rng = np.random.default_rng(0)
    R = pd.DataFrame(rng.normal(0, 0.05, (200, 100)), index=genes,
                     columns=ref_cells + mal_cells)
    R.loc[genes[:60], mal_cells] += 0.8          # a gain over the first 60 genes
    burden = cnv_burden_from_residuals(R, pd.Index(ref_cells))
    assert burden[ref_cells].mean() < 0.4
    assert burden[mal_cells].mean() > burden[ref_cells].mean() + 0.2
    with pytest.raises(ValueError):
        cnv_burden_from_residuals(R, pd.Index(["nope"]))


def test_consensus_correlation_separates_coherent_from_incoherent_high_burden():
    genes = [f"g{i}" for i in range(200)]
    rng = np.random.default_rng(1)
    cols = [f"m{i}" for i in range(40)] + ["odd"]
    R = pd.DataFrame(rng.normal(0, 0.05, (200, 41)), index=genes, columns=cols)
    R.loc[genes[:60], [f"m{i}" for i in range(40)]] += 1.0      # shared profile
    R.loc[genes[140:], "odd"] += 1.0                             # a different profile
    corr = consensus_correlation(R, pd.Index([f"m{i}" for i in range(40)]))
    assert corr[[f"m{i}" for i in range(40)]].min() > 0.3
    assert corr["odd"] < 0.3


# ------------------------------------------------------------------ the rule
def cells(spec):
    lineage = pd.Series({k: v[0] for k, v in spec.items()})
    burden = pd.Series({k: v[1] for k, v in spec.items()})
    corr = pd.Series({k: v[2] for k, v in spec.items()})
    return lineage, burden, corr


def test_classification_rule_matches_the_specification():
    lineage, burden, corr = cells({
        "immune_quiet":   ("T_NK", 0.05, 0.0),      # reference lineage, low burden
        "endo_quiet":     ("endothelial", 0.08, 0.1),
        "osteoclast":     ("osteoclast", 0.07, 0.0),
        "tumor":          ("osteoblastic", 0.60, 0.8),
        "tumor_fibro":    ("fibroblast", 0.55, 0.5),
        "immune_highcnv": ("myeloid", 0.70, 0.6),   # doublet/ambient -> indeterminate
        "mes_lowcnv":     ("osteoblastic", 0.05, 0.0),   # reactive stroma -> indeterminate
        "highcnv_uncorr": ("osteoblastic", 0.65, 0.05),  # incoherent -> indeterminate
        "unclear":        ("uncertain", 0.30, 0.2),
    })
    out = classify(lineage, burden, corr, reference_threshold=0.10)
    got = out.cell_class.to_dict()
    assert got["immune_quiet"] == got["endo_quiet"] == got["osteoclast"] == NON_MALIGNANT
    assert got["tumor"] == got["tumor_fibro"] == MALIGNANT
    for k in ("immune_highcnv", "mes_lowcnv", "highcnv_uncorr", "unclear"):
        assert got[k] == INDETERMINATE, k
    r = out.classification_reason.to_dict()
    assert r["immune_highcnv"] == "non_tumor_lineage_but_high_cnv"
    assert r["mes_lowcnv"] == "tumor_candidate_lineage_but_low_cnv"
    assert r["highcnv_uncorr"] == "high_cnv_but_uncorrelated_with_consensus"


def test_mesenchymal_identity_alone_never_establishes_malignancy():
    """The central guard: without CNV support, an osteoblastic cell is not malignant."""
    lineage, burden, corr = cells({f"c{i}": ("osteoblastic", 0.02, 0.9) for i in range(50)})
    out = classify(lineage, burden, corr, reference_threshold=0.10)
    assert (out.cell_class == INDETERMINATE).all()
    assert MALIGNANT not in set(out.cell_class)
    # and the naive marker-only alternative WOULD have called them all malignant
    naive = marker_only_classification(lineage)
    assert (naive == MALIGNANT).all()


def test_missing_cnv_evidence_is_indeterminate_not_malignant():
    lineage, burden, corr = cells({"a": ("osteoblastic", np.nan, np.nan)})
    out = classify(lineage, burden, corr, reference_threshold=0.10)
    assert out.cell_class.iloc[0] == INDETERMINATE
    assert out.classification_reason.iloc[0] == "no_cnv_evidence"


def test_correlation_threshold_boundary():
    lineage, burden, corr = cells({"at": ("osteoblastic", 0.5, 0.3),
                                   "above": ("osteoblastic", 0.5, 0.3001)})
    out = classify(lineage, burden, corr, reference_threshold=0.1, correlation_min=0.3)
    assert out.cell_class["at"] == INDETERMINATE        # strictly greater than
    assert out.cell_class["above"] == MALIGNANT


def test_evaluability_excludes_indeterminate_from_both_sides():
    classes = pd.Series([MALIGNANT] * 25 + [NON_MALIGNANT] * 30 + [INDETERMINATE] * 40
                        + [MALIGNANT] * 10)
    patients = pd.Series(["P1"] * 95 + ["P2"] * 10)
    t = evaluable_patients(classes, patients, min_cells=20).set_index("patient")
    assert t.loc["P1", MALIGNANT] == 25 and bool(t.loc["P1", "evaluable"])
    assert t.loc["P2", MALIGNANT] == 10 and not bool(t.loc["P2", "evaluable"])
    assert t.loc["P1", INDETERMINATE] == 40
    assert t.loc["P1", "pct_indeterminate"] == pytest.approx(42.11, abs=0.01)


# ------------------------------------------------------------------ evidence confidence
def test_evidence_confidence_annotates_without_changing_the_class():
    lineage, burden, corr = cells({
        "strong":     ("osteoblastic", 0.60, 0.80),
        "cnv_only":   ("uncertain", 0.60, 0.80),
        "immune_hi":  ("myeloid", 0.70, 0.60),
        "mes_lo":     ("osteoblastic", 0.02, 0.00),
        "normal":     ("T_NK", 0.04, 0.00),
        "no_cnv":     ("osteoblastic", np.nan, np.nan),
    })
    res = classify(lineage, burden, corr, reference_threshold=0.10)
    conf = evidence_confidence(res, reference_threshold=0.10)
    assert conf["strong"] == CONF_LINEAGE_AND_CNV
    assert conf["cnv_only"] == CONF_UNCERTAIN_AND_CNV
    assert conf["immune_hi"] == CONF_DISCORDANT
    assert conf["mes_lo"] == CONF_DISCORDANT
    assert conf["normal"] == CONF_NONMALIGNANT
    assert conf["no_cnv"] == CONF_INSUFFICIENT
    # the three primary classes are untouched by the annotation
    assert set(res.cell_class) <= {MALIGNANT, NON_MALIGNANT, INDETERMINATE}
    assert res.cell_class["strong"] == res.cell_class["cnv_only"] == MALIGNANT


def test_leave_marker_out_drops_only_the_named_genes():
    from scoring.annotate import MARKERS, panels_without
    p = panels_without({"PECAM1", "CDH5", "CALCR"})
    assert set(p) == set(MARKERS)
    assert "PECAM1" not in p["endothelial"] and "CDH5" not in p["endothelial"]
    assert "CALCR" not in p["osteoclast"]
    # every other marker survives, so the check isolates the dependency
    assert sum(len(v) for v in p.values()) == sum(len(v) for v in MARKERS.values()) - 3
    assert p["endothelial"] and p["osteoclast"], "panels must not be emptied"


def test_consensus_correlation_removes_self_correlation_bias():
    """A cell inside the consensus must not be scored against a mean containing itself."""
    genes = [f"g{i}" for i in range(300)]
    rng = np.random.default_rng(7)
    # a SMALL consensus set, where the bias is worst: 6 members
    members = [f"m{i}" for i in range(6)]
    others = [f"o{i}" for i in range(20)]
    R = pd.DataFrame(rng.normal(1.0, 0.05, (300, 26)), index=genes, columns=members + others)
    # each member carries mostly its OWN private pattern, with only a weak shared component
    R.loc[genes[:40], members] += 0.15
    for i, m in enumerate(members):
        R.loc[genes[40 + i * 20: 60 + i * 20], m] += 1.0
    H = pd.Index(members)
    biased = consensus_correlation(R, H, leave_one_out=False)
    loo = consensus_correlation(R, H, leave_one_out=True)
    # the bias inflates members' scores; removing it must lower them
    assert (loo[members] < biased[members]).all()
    assert (biased[members] - loo[members]).mean() > 0.05
    # non-members are untouched by the correction
    assert np.allclose(biased[others], loo[others], atol=1e-6)
    # with a large consensus the correction becomes negligible
    big = [f"b{i}" for i in range(200)]
    RB = pd.DataFrame(rng.normal(1.0, 0.05, (300, 200)), index=genes, columns=big)
    RB.loc[genes[:40], :] += 0.8
    hb = consensus_correlation(RB, pd.Index(big), leave_one_out=False)
    hl = consensus_correlation(RB, pd.Index(big), leave_one_out=True)
    assert abs(float((hb - hl).mean())) < 0.02


def test_consensus_correlation_handles_degenerate_inputs():
    genes = [f"g{i}" for i in range(50)]
    R = pd.DataFrame(1.0, index=genes, columns=["a", "b"])     # zero variance everywhere
    out = consensus_correlation(R, pd.Index(["a"]))
    assert out.isna().all()
    assert consensus_correlation(R, pd.Index([])).isna().all()
