"""The clinical-table checker accepts the committed transcription and rejects planted errors.
Needs the staged source PDF (data/raw is not versioned): skipped when it is absent."""
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
CHECK = REPO / "scripts" / "phase0b" / "gse152048_clinical_check.py"
TSV = REPO / "config" / "gse152048_clinical.tsv"
PDF = REPO / "data/raw/GSE152048_paper/2026-11-25/41467_2020_20059_MOESM1_ESM.pdf"

pytestmark = pytest.mark.skipif(not PDF.exists(), reason="source PDF not staged; run fetch_epmc_supp.sh")


def run(tsv: Path) -> int:
    return subprocess.run([sys.executable, "-I", str(CHECK), str(PDF), str(tsv)],
                          capture_output=True).returncode


def test_committed_table_passes():
    assert run(TSV) == 0


@pytest.mark.parametrize("old,new", [
    ("BC6\tConventional\tPrimary\tUlna", "BC6\tConventional\tPrimary\tFemur"),   # wrong bone
    ("MTX,IFO,AP\t8*7.5", "MTX,AP,IFO\t8*7.5"),                                  # reordered regimen
    ("\t>=90%\t15\n", "\t<90%\t15\n"),                                           # necrosis flipped
    ("BC17\tChondroblastic\tMetastasis_lung", "BC17\tChondroblastic\tPrimary"),  # lesion type
    ("\t5.5*5*3\t", "\t5.5*5*4\t"),                                              # size
])
def test_planted_error_is_caught(tmp_path, old, new):
    text = TSV.read_text()
    assert old in text
    bad = tmp_path / "bad.tsv"
    bad.write_text(text.replace(old, new, 1))
    assert run(bad) != 0
