"""The real-data Tier B bone smoke test must honour the missing-evidence rule.

Checks the generated table, not the engine (tests/test_engine_*.py cover the engine). Skips if
the derived table has not been generated, so the suite runs on a clean checkout.
"""
from pathlib import Path

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "data" / "interim" / "phase1" / "bone_smoke_test.tsv"

pytestmark = pytest.mark.skipif(
    not OUT.exists(), reason="run scripts/phase1/bone_smoke_test.py first")


@pytest.fixture(scope="module")
def df():
    return pd.read_csv(OUT, sep="\t", comment="#")


@pytest.fixture(scope="module")
def header():
    return "\n".join(l for l in OUT.read_text().splitlines() if l.startswith("#"))


def test_absent_marker_rows_are_missing_evidence_never_zero(df):
    absent = df[~df.reported_in_table]
    assert len(absent) > 0
    assert (absent.expression_state == "unmeasured").all()
    assert absent.pct_1.isna().all()
    # and never a Tier B zero
    assert absent.tier_b_value.isna().all()
    assert (absent.tier_b_label == "not_assessed").all()


def test_pooled_fractions_can_flag_but_never_clear(df):
    """No per-donor unit exists, so coverage can never be adequate: no row may be a cleared
    Tier B component (value 0.0)."""
    assert (df.n_qualified_persons <= 1).all()
    assert (df.floor > 1).all()
    assert not (df.tier_b_value == 0.0).any(), "a pooled fraction must never clear"
    assert set(df.tier_b_label) <= {"not_assessed", "penalty_present"}
    assert not df.donor_resolved.any()


def test_threshold_comes_from_the_contract(df):
    from scoring import contract as K
    tau = K.load().detection_threshold("cell")
    assert (df.tau == tau).all()
    above = df[df.above_threshold]
    assert (above.pct_1 >= tau).all()
    assert (above.expression_state == "above_threshold").all()
    assert (above.tier_b_label == "penalty_present").all()


def test_reference_limitations_are_recorded_on_every_row(df):
    assert (df.growth_plate_coverage == "none").all()
    assert (df.reference_state == "elderly_osteoarthritic_femoral_head").all()


def test_header_states_the_scope_and_the_non_independence(header):
    for phrase in ("NOT ingestion of GSE253355", "NOT a pilot scoring input",
                   "MISSING EVIDENCE", "coverage-limited by construction",
                   "AGAINST safety", "is NOT\n#   independent corroboration"):
        assert phrase in header, phrase


def test_published_fraction_is_represented_without_quantization(df):
    """pct.1 >= tau and the engine's penalty must agree EXACTLY. An earlier version used the
    20-cell floor as the denominator, which quantized the fraction to steps of 0.05 and
    promoted 21 observations in [0.076, 0.099] to above threshold (846 vs 825)."""
    n_above = int(df.above_threshold.sum())
    n_penalty = int((df.tier_b_label == "penalty_present").sum())
    assert n_above == n_penalty == 825
    assert df.pct1_denominator.dropna().eq(1000).all()
    assert df.n_cells_is_representation.all()
    # every reported fraction is reproduced exactly on that denominator
    rep = df[df.reported_in_table]
    assert ((rep.pct_1 * 1000).round() - rep.pct_1 * 1000).abs().max() < 1e-6
    # and the two columns agree row by row, not just in total
    assert (rep.above_threshold == (rep.pct_1 >= rep.tau)).all()
    assert ((rep.tier_b_label == "penalty_present") == (rep.pct_1 >= rep.tau)).all()


def test_candidate_universe_is_the_full_surfaceome(df):
    assert df.gene.nunique() == 2801      # approved HGNC symbols, Phase 0b mapping
