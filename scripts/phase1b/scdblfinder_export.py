#!/usr/bin/env python3
"""Item 4a: export per-patient QC-passing cells BEFORE Scrublet removal, for scDblFinder.

    python3 -I scdblfinder_export.py <repo> <out_dir>

The primary pipeline removes Scrublet-predicted doublets before caching each patient object, so
the caches cannot support an independent doublet call. The pre-removal audit dumps
(`doublet_scores/<patient>.tsv.gz`) name exactly the QC-passing cells as they stood before
removal, and the raw tarballs hold their counts. This script joins the two and writes a
MatrixMarket triple per patient for the R side.

Nothing is re-QC'd: the cell set is taken from the recorded audit, not recomputed.
"""
import gzip
import io
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp


def is_mac_junk(name: str) -> bool:
    base = Path(name).name
    return base.startswith("._") or base == ".DS_Store" or name.startswith("__MACOSX")


def main() -> None:
    repo = Path(sys.argv[1]).resolve()
    out = Path(sys.argv[2])
    dest = out / "scdbl_input"
    dest.mkdir(parents=True, exist_ok=True)
    raw = repo / "data" / "raw" / "GSE152048"

    rows = []
    for tar_path in sorted(raw.glob("GSE152048_BC*.matrix.tar.gz")):
        patient = tar_path.name.split("_")[1].split(".")[0]
        dump = out / "doublet_scores" / f"{patient}.tsv.gz"
        if not dump.exists():
            print(f"  {patient}: no pre-removal dump, skipped")
            continue
        want = pd.read_csv(dump, sep="\t")
        mtx_f = dest / f"{patient}.mtx.gz"
        if mtx_f.exists():
            print(f"  {patient}: cached ({len(want):,} cells)")
            rows.append(dict(patient=patient, n_cells=len(want), cached=True))
            continue
        with tarfile.open(tar_path) as tf:
            real = [m for m in tf.getnames() if not is_mac_junk(m)]
            def one(sfx):
                h = [m for m in real if Path(m).name == sfx]
                assert len(h) == 1, f"{patient}: {h}"
                return h[0]
            with gzip.open(io.BytesIO(tf.extractfile(one("matrix.mtx.gz")).read())) as f:
                X = scipy.io.mmread(f).T.tocsr()          # cells x genes
            feats = pd.read_csv(io.BytesIO(tf.extractfile(one("features.tsv.gz")).read()),
                                sep="\t", header=None, compression="gzip")
            bcs = pd.read_csv(io.BytesIO(tf.extractfile(one("barcodes.tsv.gz")).read()),
                              sep="\t", header=None, compression="gzip")[0].tolist()
        ids = pd.Index([f"{patient}_{b}" for b in bcs])
        idx = ids.get_indexer(pd.Index(want.cell))
        assert (idx >= 0).all(), f"{patient}: {(idx < 0).sum()} audited cells not in the tarball"
        Xs = X[idx].tocsc()                               # genes x cells for R
        scipy.io.mmwrite(str(dest / f"{patient}.mtx"), Xs.T.tocoo(), field="integer")
        with open(dest / f"{patient}.mtx", "rb") as fi, gzip.open(mtx_f, "wb") as fo:
            fo.write(fi.read())
        (dest / f"{patient}.mtx").unlink()
        pd.Series(want.cell.values).to_csv(dest / f"{patient}.cells.tsv", sep="\t",
                                           index=False, header=False)
        pd.Series(feats[1].astype(str).values).to_csv(dest / f"{patient}.genes.tsv", sep="\t",
                                                      index=False, header=False)
        print(f"  {patient}: {Xs.shape[0]:,} cells x {Xs.shape[1]:,} genes written")
        rows.append(dict(patient=patient, n_cells=len(want), cached=False))
    man = pd.DataFrame(rows)
    man.to_csv(out / "scdbl_input_manifest.tsv", sep="\t", index=False)
    print(f"\n{len(man)} patients exported, {int(man.n_cells.sum()):,} QC-passing cells "
          f"(pre-Scrublet-removal)")


if __name__ == "__main__":
    main()
