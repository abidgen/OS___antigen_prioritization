#!/usr/bin/env python3
"""Per-donor marrow_HSC RNA detection fractions from GSE245108, for the two-source HSC rule.

The cross-study label mapping this implements was fixed in writing BEFORE this script was run,
in docs/hsc_label_mapping.md. Read that first: it records why HSC-1 and HSC-2 are unioned, why
AML libraries and pooled TNC libraries are excluded, why one CD34-enriched library is taken per
donor, and that only the atlas carries the pediatric age match.

This script changes no threshold and no pilot result. It adds a SECOND source of marrow_HSC
evidence so the already-approved and already-implemented hsc.production rule can be evaluated.

Usage:
  PYTHONPATH=src python3 -I scripts/phase1b/gse245108_marrow_evidence.py \
      data/raw/GSE245108 data/interim/phase1b
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

HSC_LABELS = {"HSC-1", "HSC-2"}          # Zhang Level 3; see mapping Decision 1
MIN_CELLS_PER_PERSON = 20                # config/decision_contract.yaml floors
# Decision 7: exactly one CD34-enriched library per donor. annotation library -> (donor, h5 stem)
CD34_LIBRARY = {
    "CD34-1":           ("WM22", "CD34-1"),
    "CD34-2":           ("WF32", "CD34-2"),
    "CD34-3":           ("BF32", "CD34-3"),
    "CD34-4":           ("BM32", "CD34-4"),
    "BF21_032123_CD34": ("BF21", "BF21-CD34"),
    "BM27_120522_CD34": ("BM27", "BM27-CD34"),
    "WF26_031423_CD34": ("WF26", "WF26-CD34"),
    "WM34_120522_CD34": ("WM34", "WM34-CD34"),
}


def main() -> None:
    raw, out = Path(sys.argv[1]), Path(sys.argv[2])
    ann = pd.read_csv(raw / "GSE245108_Level3R-Titrated-Titration-Annotation.txt.gz",
                      sep="\t", usecols=["UID", "Cluster"])

    # Decision 3: AML excluded BY NAME, before any count or expression value is taken.
    n0 = len(ann)
    ann = ann[~ann.UID.str.contains("AML", case=False, na=False)]
    print(f"AML exclusion by name: {n0 - len(ann)} of {n0} annotated cells removed")

    hsc = ann[ann.Cluster.isin(HSC_LABELS)].copy()
    hsc["library"] = hsc.UID.str.split(".").str[-1]
    hsc["barcode"] = hsc.UID.str.split(".").str[0]
    print(f"marrow_HSC cells (HSC-1 u HSC-2), all libraries: {len(hsc)}")

    # Decision 4 + 7: keep only the one CD34 library per donor; everything else is dropped and
    # the loss is reported, never silently absorbed.
    keep = hsc[hsc.library.isin(CD34_LIBRARY)].copy()
    dropped = hsc[~hsc.library.isin(CD34_LIBRARY)].library.value_counts()
    print(f"kept {len(keep)} HSC cells in the 8 CD34 libraries; dropped {len(hsc) - len(keep)}:")
    print("  " + ", ".join(f"{k}={v}" for k, v in dropped.items()))
    keep["donor"] = keep.library.map(lambda x: CD34_LIBRARY[x][0])

    universe = pd.read_csv(out / "liability_candidate_decisions.tsv", sep="\t").gene.tolist()
    print(f"\ncandidate universe: {len(universe)} genes")

    rows, feature_sets = [], {}
    for lib, (donor, stem) in CD34_LIBRARY.items():
        bcs = set(keep.loc[keep.library == lib, "barcode"])
        h5 = raw / f"GSE245108_{stem}_filtered_feature_bc_matrix.h5"
        a = sc.read_10x_h5(h5, gex_only=True)
        a.var_names_make_unique()
        feature_sets[donor] = set(a.var_names)

        present = [b for b in a.obs_names if b in bcs]
        assert len(present) >= MIN_CELLS_PER_PERSON, f"{donor}: only {len(present)} HSC barcodes"
        if len(present) < len(bcs):
            print(f"  {donor}: {len(bcs) - len(present)} annotated HSC barcodes absent from the "
                  f"filtered matrix (annotation covers a superset)")
        a = a[present].copy()

        # feature_presence_rule: a gene the dataset never measured is MISSING, never a zero.
        genes = [g for g in universe if g in a.var_names]
        X = a[:, genes].X
        detected = np.asarray((X > 0).sum(axis=0)).ravel()
        rows.append(pd.DataFrame({
            "gene": genes, "compartment": "marrow_HSC", "donor": donor,
            "n_cells": a.n_obs, "n_detected": detected.astype(int),
            "strata": f"cd34_enriched:{lib}", "detection_fraction": detected / a.n_obs,
            "assay": "cite_seq_rna", "source": "gse245108"}))
        print(f"  {donor:<5} {a.n_obs:>5} HSC cells | {len(genes):>5} of {len(universe)} "
              f"candidates measured | library {lib}")

    ev = pd.concat(rows, ignore_index=True)
    f = out / "marrow_donor_evidence_gse245108.tsv"
    ev.to_csv(f, sep="\t", index=False)

    common = set.intersection(*feature_sets.values())
    allgenes = set.union(*feature_sets.values())
    print(f"\nfeature universe identical across the 8 donors: {len(common) == len(allgenes)}")
    print(f"candidates measured in every donor: {len(set(universe) & common)} of {len(universe)}")
    print(f"candidates measured in NO donor (unmeasured, not zero): "
          f"{len(set(universe) - allgenes)}")

    q = ev[ev.n_cells >= MIN_CELLS_PER_PERSON]
    print(f"\nqualified donor-units: {q.donor.nunique()} donors "
          f"(floor_per_source = 5) -> floor {'MET' if q.donor.nunique() >= 5 else 'NOT met'}")
    print(f"wrote {f}  ({len(ev)} donor x gene rows)")


if __name__ == "__main__":
    main()
