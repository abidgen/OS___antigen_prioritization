"""The mini fixture is deterministic, parses in the real formats, and actually contains the
engineered cases that expected.tsv relies on. These tests check the DATA, not a scoring
implementation (none exists yet); tests/test_decision_contract.py checks the rules."""
import filecmp
import gzip
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import scipy.io

REPO = Path(__file__).resolve().parents[1]
FX = REPO / "tests" / "fixtures" / "mini"
GEN = REPO / "scripts" / "fixtures" / "make_mini_fixture.py"


def load_mtx(d: Path):
    with gzip.open(d / "matrix.mtx.gz") as f:
        m = scipy.io.mmread(f).tocsc()
    feats = pd.read_csv(d / "features.tsv.gz", sep="\t", header=None)[1].tolist()
    bcs = pd.read_csv(d / "barcodes.tsv.gz", sep="\t", header=None)[0].tolist()
    assert m.shape == (len(feats), len(bcs))
    return m, feats, bcs


def frac(m, feats, bcs, gene, mask_bcs):
    gi = feats.index(gene)
    idx = [i for i, b in enumerate(bcs) if b in mask_bcs]
    return float((m[gi, idx].toarray() > 0).mean())


def test_regenerates_byte_identical(tmp_path):
    subprocess.run([sys.executable, "-I", str(GEN), str(tmp_path)], check=True,
                   capture_output=True)
    cmp = filecmp.dircmp(FX, tmp_path)
    def diffs(c):
        return c.diff_files + c.left_only + c.right_only + [
            x for sub in c.subdirs.values() for x in diffs(sub)]
    assert diffs(cmp) == []


@pytest.fixture(scope="module")
def normal():
    m, feats, bcs = load_mtx(FX / "normal_sc")
    cells = pd.read_csv(FX / "normal_sc" / "cells.tsv", sep="\t")
    return m, feats, bcs, cells


def donor_cells(cells, comp, donor, source=None):
    c = cells[(cells.compartment == comp) & (cells.donor == donor)]
    if source:
        c = c[c.source == source]
    return set(c.barcode)


def test_every_donor_compartment_meets_min_cells(normal):
    _, _, _, cells = normal
    assert cells.groupby(["source", "compartment", "donor"]).size().min() >= 20


def test_fxg02_single_hsc_donor_positive(normal):
    m, feats, bcs, cells = normal
    assert frac(m, feats, bcs, "FXG02", donor_cells(cells, "marrow_HSC", "A2")) >= 0.10
    for d in ("A1", "A3", "B1", "B2"):
        assert frac(m, feats, bcs, "FXG02", donor_cells(cells, "marrow_HSC", d)) == 0.0


def test_fxg04_outside_normal_universe(normal):
    _, feats, _, _ = normal
    assert "FXG04" not in feats


def test_fxg05_unmeasured_in_srcB_is_missing_not_negative(normal):
    m, feats, bcs, cells = normal
    fp = pd.read_csv(FX / "normal_sc" / "feature_presence.tsv", sep="\t")
    meas = fp.set_index(["source", "gene"])["measured"]
    assert not meas[("srcB", "FXG05")] and meas[("srcA", "FXG05")]
    for d in ("B1", "B2"):   # stored zeros that must NOT be read as undetected
        assert frac(m, feats, bcs, "FXG05", donor_cells(cells, "marrow_HSC", d)) == 0.0
    assert fp["measured"].sum() == len(fp) - 1   # FXG05 in srcB is the only unmeasured pair


def test_fxg12_below_threshold_in_both_sources(normal):
    m, feats, bcs, cells = normal
    b1 = frac(m, feats, bcs, "FXG12", donor_cells(cells, "marrow_HSC", "B1"))
    assert 0.0 < b1 < 0.10
    for d in ("A1", "A2", "A3", "B2"):
        assert frac(m, feats, bcs, "FXG12", donor_cells(cells, "marrow_HSC", d)) == 0.0


def test_fxg13_supporting_positive_with_inadequate_coverage(normal):
    m, feats, bcs, cells = normal
    club = cells[cells.compartment == "lung_club"]
    assert set(club.role) == {"supporting"} and club.donor.nunique() == 2   # < floor 3
    assert frac(m, feats, bcs, "FXG13", donor_cells(cells, "lung_club", "C1")) >= 0.10
    other = set(cells.loc[cells.compartment != "lung_club", "barcode"])
    assert frac(m, feats, bcs, "FXG13", other) == 0.0


def test_fxg11_bone_only(normal):
    m, feats, bcs, cells = normal
    tier_a = set(cells.loc[cells.tier == "A", "barcode"])
    assert frac(m, feats, bcs, "FXG11", tier_a) == 0.0
    assert frac(m, feats, bcs, "FXG11", set(cells.loc[cells.compartment == "bone_osteoblast",
                                                         "barcode"])) >= 0.5


def test_tumor_cases():
    cells = pd.read_csv(FX / "tumor_sc" / "cells.tsv", sep="\t")
    out = {}
    for p in ("P1", "P2"):
        m, feats, bcs = load_mtx(FX / "tumor_sc" / p)
        c = cells[cells.patient == p]
        mal, non = set(c.loc[c.malignant, "barcode"]), set(c.loc[~c.malignant, "barcode"])
        out[p] = {g: (frac(m, feats, bcs, g, mal), frac(m, feats, bcs, g, non))
                  for g in ("FXG06", "FXG07", "FXG08")}
    assert out["P1"]["FXG06"][1] > 3 * out["P1"]["FXG06"][0]          # stromal, not malignant
    assert out["P1"]["FXG07"][0] > 0.5 and out["P2"]["FXG07"][0] == 0  # 1 of 2 patients
    for p in ("P1", "P2"):
        assert abs(out[p]["FXG08"][0] - 0.4) < 0.05                    # antigen-negative 0.6


def test_normal_bulk_exercises_the_organ_level_half_of_the_gate():
    """The GTEx-like bulk fixture must actually separate above- from below-threshold at the
    contract's bulk threshold, and must carry the organs the gate requires."""
    import yaml
    rules = yaml.safe_load(open(FX / "fixture_rules.yaml"))
    tau = rules["bulk_expressed_tpm"]
    tpm = pd.read_csv(FX / "normal_bulk" / "tpm.tsv", sep="\t").set_index("symbol")
    samples = pd.read_csv(FX / "normal_bulk" / "samples.tsv", sep="\t")
    by_tissue = samples.groupby("tissue")["sample"].apply(list).to_dict()
    med = {t: tpm[cols].median(axis=1) for t, cols in by_tissue.items()}
    # every Tier A organ with GTEx coverage is represented
    organs = {t.split(" - ")[0] for t in by_tissue}
    assert organs == {"Lung", "Heart", "Brain", "Kidney", "Liver"}
    # donor count per tissue reaches the fixture-scale clearance minimum
    assert samples.groupby("tissue")["donor"].nunique().min() >= \
        rules["bulk_min_donors_for_clearance"]
    # FXG03: lung-restricted, above threshold in lung only -> organ bulk flags, as does lung_AT2
    assert med["Lung"]["FXG03"] >= tau
    assert all(med[t]["FXG03"] < tau for t in by_tissue if t != "Lung")
    # FXHK1: above threshold in every organ
    assert all(med[t]["FXHK1"] >= tau for t in by_tissue)
    # the eligible cases must be below threshold in every organ, or bulk alone would flag them
    for g in ("FXG01", "FXG07", "FXG08", "FXG11", "FXG12"):
        assert all(med[t][g] < tau for t in by_tissue), g
    # FXG11 is bone-only: bone has no bulk tissue, which must not block it (absent != blocking)
    assert "bone" in rules["bulk_organs_without_tissue"]


def test_expected_covers_every_gene_and_gate_state():
    e = pd.read_csv(FX / "expected.tsv", sep="\t")
    feats = pd.read_csv(FX / "tumor_sc" / "P1" / "features.tsv.gz", sep="\t", header=None)[1]
    assert set(e.gene) == set(feats)
    assert {"flagged", "insufficient_evidence", "eligible_for_exploratory_ranking"} <= set(e.expected)
    assert np.all(e.gene_id.str.startswith("ENSFX"))   # never a real Ensembl ID
