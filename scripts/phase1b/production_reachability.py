#!/usr/bin/env python
"""Can any deferred production dataset produce a rankable candidate?

This asks the question that gates the production phase, and it is a question about
STRUCTURE rather than about effort. The production plan defers four tumour-side resources
(TARGET-OS, GSE39058, GSE16091, DepMap/CCLE) and two normal-side ones (expanded normal
single-cell coverage, HPA protein). The pilot ended with an empty exploratory set. Before
spending the ingestion effort, establish what each class of resource could change.

The decision contract's precedence rules are what make this answerable in advance:

  rule 1  any measured Tier A positive                  -> flagged
  rule 2  else any unassessable required compartment     -> insufficient_evidence
  rule 3  else                                           -> eligible_for_exploratory_ranking

Rule 2 keys on *unassessable*, not on *positive*. So adding normal-tissue evidence is NOT
monotone in the way it first appears: assessing a previously unassayed compartment and
finding it negative PROMOTES a candidate from insufficient_evidence to eligible. The
eligible set can therefore grow, not only shrink. That is worth stating plainly because the
opposite is easy to assume.

The question this script settles is whether that growth could ever matter: are the
insufficient_evidence candidates genes with real tumour expression that are merely
unassayed in a normal compartment, or are they genes with no tumour signal at all?

Reads only committed pilot outputs. Changes nothing. Freezes no threshold.

The held-out cohort GSE16091 is named here only as one of the deferred resources being
reasoned about; it is **not touched**. Nothing is read from it, no path to it is opened, and
the argument below is about what it *could* contribute, which is bulk expression replication
only. It stays off the development graph.
"""
import sys
from pathlib import Path

import pandas as pd

IP = Path("data/interim/phase1b")
MODERATE_FLOOR = 0.10          # frozen tumour threshold; not modified here
HIGH_MALIGNANT = 0.50          # frozen tumour threshold; not modified here


def main() -> int:
    dec = pd.read_csv(IP / "liability_candidate_decisions.tsv", sep="\t")
    gene = pd.read_csv(IP / "tumor_full_feature_gene_summary.tsv", sep="\t")

    d = dec.merge(
        gene[["gene", "median_detection_fraction", "tumor_signal", "in_cellranger_reference"]],
        on="gene", how="left",
    )

    # ---- the set that normal-side production work would promote -------------------------
    ie = d[(d.decision == "insufficient_evidence") & (d.in_cellranger_reference == True)]  # noqa: E712
    print(f"insufficient_evidence and measured in the tumour assay: {len(ie)}")
    print("\ntumour signal of the promotable set:")
    print(ie.tumor_signal.value_counts().to_string())

    n_moderate = int((ie.median_detection_fraction >= MODERATE_FLOOR).sum())
    n_high = int((ie.median_detection_fraction >= HIGH_MALIGNANT).sum())
    max_det = float(ie.median_detection_fraction.max())
    print(f"\n  reaching the moderate floor ({MODERATE_FLOOR}): {n_moderate}")
    print(f"  reaching high_malignant ({HIGH_MALIGNANT}):  {n_high}")
    print(f"  highest tumour detection fraction in the whole set: {max_det:.4f}")

    # None of them carries a Tier A positive, so each would clear under rule 3 if its
    # blocking compartment were assessed negative. The eligible set would grow from 40 to
    # as many as 40 + len(ie) -- and gain no rankable candidate.
    n_already_positive = int((ie.n_triggering > 0).sum())
    print(f"\n  already Tier A positive somewhere (would flag, not clear): {n_already_positive}")
    print(f"  so the eligible set could grow from 40 to as many as {40 + len(ie) - n_already_positive}")
    print(f"  rankable candidates that growth would add: {n_moderate}")

    assert n_moderate == 0, (
        "a promotable candidate now clears the tumour floor: the production phase is no longer "
        "structurally blocked and this analysis must be redone")
    assert max_det < 0.01, (
        f"highest promotable tumour detection is {max_det}, no longer negligible; re-read the finding")

    # ---- the set that tumour-side production work would speak to -----------------------
    flagged = d[(d.decision == "flagged") & (d.in_cellranger_reference == True)]  # noqa: E712
    clears = flagged[flagged.median_detection_fraction >= MODERATE_FLOOR]
    print(f"\nflagged candidates clearing the tumour floor: {len(clears)}")
    print("  these are what a bulk replication cohort would corroborate. Rule 1 makes a measured")
    print("  Tier A positive final: it is never averaged against a negative, so no amount of")
    print("  additional TUMOUR evidence can return any of them to the eligible set.")

    print("\n" + "=" * 78)
    print("CONCLUSION")
    print("=" * 78)
    print("""
No deferred production dataset can produce a rankable candidate.

  Tumour-side (TARGET-OS, GSE39058, GSE16091, DepMap/CCLE) adds evidence on the axis that
  is not binding. The candidates with real tumour expression are already flagged, and
  rule 1 is final: a measured Tier A positive is never overridden by tumour evidence.

  Normal-side (expanded normal single-cell, HPA protein) can promote candidates out of
  insufficient_evidence, so the eligible set can grow substantially -- but every promotable
  candidate is undetected in the tumour, the highest detection fraction among them being
  {max_det:.4f}. Growing the eligible set by an order of magnitude would add no rankable
  candidate.

This is a structural result about the current evidence and contract, not a resourcing
problem, and it is not an argument for relaxing any threshold. It says that the production
phase as specified -- expand ingestion, freeze the scoring contract, apply weights -- cannot
reach a ranking, and so should be re-scoped rather than started.
""".format(max_det=max_det))
    print("Caveat: 'undetected in the tumour' is a statement about this 11-patient 10x dataset")
    print("at the frozen detection threshold. It conflates true absence with dropout, and a")
    print("deeper or protein-level assay could move genes off the floor. That possibility is")
    print("exactly what an external protein anchor would test, and it is not in scope here.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
