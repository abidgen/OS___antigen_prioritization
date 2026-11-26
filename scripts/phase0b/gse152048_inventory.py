#!/usr/bin/env python3
"""GSE152048 per-patient matrix inventory, read straight from the staged tarballs (no extraction).

Usage:
    python3 -I gse152048_inventory.py <data/raw/GSE152048> <config/gse152048_clinical.tsv> <out_tsv>

For each GSE152048_BC{n}.matrix.tar.gz: barcodes, features and the MatrixMarket header
(rows x cols x nonzeros). Only header lines are read from matrix.mtx.gz — no expression values.
Also lists macOS metadata members (`._*`, `.DS_Store`) that ingestion must skip, and joins the
clinical table so cell counts sit next to lesion type and chemotherapy.
"""
import gzip
import io
import sys
import tarfile

import pandas as pd


def gz_lines(tf, m):
    return gzip.open(io.BytesIO(tf.extractfile(m).read()), "rt")


def main() -> None:
    raw, clin_path, out = sys.argv[1:4]
    clin = pd.read_csv(clin_path, sep="\t", comment="#", dtype=str)
    rows = []
    for pid in clin["patient"]:
        path = f"{raw}/GSE152048_{pid}.matrix.tar.gz"
        with tarfile.open(path, "r:gz") as tf:
            mem = {m.name: m for m in tf.getmembers() if m.isfile()}
            junk = sorted(n for n in mem if n.split("/")[-1].startswith("._")
                          or n.endswith(".DS_Store"))
            real = {n.split("/")[-1]: m for n, m in mem.items() if n not in junk}
            need = {"barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"}
            if not need <= set(real):
                raise SystemExit(f"{pid}: missing {need - set(real)}")
            n_bc = sum(1 for _ in gz_lines(tf, real["barcodes.tsv.gz"]))
            feats = pd.read_csv(gz_lines(tf, real["features.tsv.gz"]), sep="\t", header=None)
            with gz_lines(tf, real["matrix.mtx.gz"]) as f:
                line = f.readline()
                while line.startswith("%"):
                    line = f.readline()
                n_genes, n_cells, nnz = map(int, line.split())
        if n_cells != n_bc or n_genes != len(feats):
            raise SystemExit(f"{pid}: header {n_genes}x{n_cells} vs files {len(feats)}x{n_bc}")
        rows.append({"patient": pid, "cells": n_cells, "genes": n_genes, "nonzeros": nnz,
                     "feature_cols": feats.shape[1],
                     "feature_id_example": feats.iloc[0, 0],
                     "junk_members": len(junk)})
    inv = pd.DataFrame(rows).merge(
        clin[["patient", "pathological_type", "lesion_type", "preop_chemo_cycles"]], on="patient")
    inv.to_csv(out, sep="\t", index=False)
    print(inv.to_string(index=False))
    print(f"\ntotal cells: {inv['cells'].sum():,} across {len(inv)} patients; "
          f"gene universes identical: {inv['genes'].nunique() == 1}")


if __name__ == "__main__":
    main()
