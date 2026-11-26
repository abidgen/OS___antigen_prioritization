#!/usr/bin/env python3
"""Verify config/gse152048_clinical.tsv cell-by-cell against the source PDF's text.

Usage:
    python3 -I gse152048_clinical_check.py <MOESM1_ESM.pdf> <gse152048_clinical.tsv>

Needs `pdftotext` (poppler) on PATH. For each patient, takes the block of lines in Supplementary
Table 1 from that patient's ID to the next ID (the table wraps regimens and "(Lung)" onto
continuation lines) and requires every transcribed value to appear in it. Also checks that the
table holds exactly the 11 GEO patient IDs. Exits non-zero on any mismatch.
"""
import re
import subprocess
import sys

import pandas as pd

GEO_PATIENTS = {"BC2", "BC3", "BC5", "BC6", "BC10", "BC11", "BC16", "BC17", "BC20", "BC21",
                "BC22"}


def table_blocks(pdf: str) -> dict:
    text = subprocess.run(["pdftotext", "-layout", pdf, "-"], check=True,
                          capture_output=True, text=True).stdout
    start = text.index("Supplementary Table 1.")
    end = text.index("Abbreviations:", start)
    lines = text[start:end].splitlines()
    blocks, cur = {}, None
    for ln in lines:
        m = re.match(r"\s*(BC\d+)\s", ln)
        if m:
            cur = m.group(1)
            blocks[cur] = []
        if cur:
            blocks[cur].append(ln)
    return {k: re.sub(r"\s+", " ", " ".join(v)) for k, v in blocks.items()}


def expected_tokens(r) -> list:
    lesion = {"Primary": ["Primary"], "Recurrent": ["Recurrent"],
              "Metastasis_lung": ["Metastasis", "(Lung)"]}[r["lesion_type"]]
    nec = {"<90%": "< 90%", ">=90%": "≥ 90%"}[r["necrosis_rate"]]
    # multi-word values are checked word by word: the PDF wraps them onto continuation lines,
    # which interleaves them with other columns
    return [*r["pathological_type"].split(), *lesion, r["location"],
            f"{r['preop_chemo_cycles']} times", r["size_cm"], nec, f"{r['ki67_pct']}%"]


DRUGS = re.compile(r"\b(MTX|AP|IFO|IE|GT)\b")


def main() -> None:
    pdf, tsv = sys.argv[1], sys.argv[2]
    tab = pd.read_csv(tsv, sep="\t", comment="#", dtype=str)
    blocks = table_blocks(pdf)
    errs = []
    if set(tab["patient"]) != GEO_PATIENTS:
        errs.append(f"patient set differs from GEO: {sorted(set(tab['patient']) ^ GEO_PATIENTS)}")
    if set(blocks) != GEO_PATIENTS:
        errs.append(f"PDF table patient set differs from GEO: {sorted(set(blocks) ^ GEO_PATIENTS)}")
    for _, r in tab.iterrows():
        blk = blocks.get(r["patient"], "")
        for tok in expected_tokens(r):
            if tok not in blk:
                errs.append(f"{r['patient']}: {tok!r} not found in source row: {blk!r}")
        # regimen: the ordered drug sequence in the row must equal the transcription exactly,
        # and its length must equal the stated cycle count
        seq = DRUGS.findall(blk)
        want = r["preop_chemo_regimen"].split(",")
        if seq != want:
            errs.append(f"{r['patient']}: regimen {want} != source sequence {seq}")
        if len(want) != int(r["preop_chemo_cycles"]):
            errs.append(f"{r['patient']}: {len(want)} regimen entries vs "
                        f"{r['preop_chemo_cycles']} cycles")
    if errs:
        print("\n".join(errs))
        sys.exit(1)
    print(f"OK: {len(tab)} patients, every transcribed value found in the source table")
    print(tab.groupby("lesion_type").size().to_string())
    print(f"treatment-naive patients: {int((tab['preop_chemo_cycles'].astype(int) == 0).sum())}")


if __name__ == "__main__":
    main()
