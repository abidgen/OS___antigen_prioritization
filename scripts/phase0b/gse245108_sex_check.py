#!/usr/bin/env python3
"""Sex-gene check of GSE245108 library -> donor assignments (production prerequisite).

CD34-1/CD271-1 -> WM22 and CD34-2/CD271-2 -> WF32 rest on GSM order only (gse245108_hsc_donors.py).
Donor codes encode sex (W/B = race, M/F = sex), so a library's XIST and chrY expression either
agrees with its assigned donor or it does not. Libraries with documented assignments are run
as positive controls (CD34-3 = BF32, CD34-4 = BM32 via the GEO adt: field; BF21-CD34, WM34-CD34
via the file name). Only sex genes are read: no candidate expression.

The check can confirm the SEX of each library and that the -1 and -2 libraries differ in sex.
It cannot tell apart two donors of the same sex; WM22 (male) and WF32 (female) differ, so a
swap between them would be detected.

Usage: python -I gse245108_sex_check.py <raw_dir> <out_tsv>
"""
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

YGENES = ["RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "ZFY", "USP9Y"]
LIBS = [  # library, assigned donor, evidence
    ("CD34-1", "WM22", "inferred_gsm_order"), ("CD271-1", "WM22", "inferred_gsm_order"),
    ("CD34-2", "WF32", "inferred_gsm_order"), ("CD271-2", "WF32", "inferred_gsm_order"),
    ("CD34-3", "BF32", "geo_adt_field (control)"), ("CD34-4", "BM32", "geo_adt_field (control)"),
    ("BF21-CD34", "BF21", "file_name (control)"), ("WM34-CD34", "WM34", "file_name (control)"),
]


def read_10x(p: Path):
    with h5py.File(p, "r") as f:
        m = f["matrix"]
        X = sp.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=m["shape"][:])
        names = [x.decode() for x in m["features"]["name"][:]]
        ftype = [x.decode() for x in m["features"]["feature_type"][:]]
    return X.T.tocsc(), np.array(names), np.array(ftype)   # cells x features


def main() -> None:
    raw, out = Path(sys.argv[1]), sys.argv[2]
    rows = []
    for lib, donor, ev in LIBS:
        p = raw / f"GSE245108_{lib}_filtered_feature_bc_matrix.h5"
        X, names, ftype = read_10x(p)
        gex = ftype == "Gene Expression"
        xi = np.where(gex & (names == "XIST"))[0]
        yi = np.where(gex & np.isin(names, YGENES))[0]
        if len(xi) != 1 or len(yi) < 3:
            sys.exit(f"{lib}: sex genes not found")
        xist = np.asarray(X[:, xi].sum(axis=1)).ravel()
        ysum = np.asarray(X[:, yi].sum(axis=1)).ravel()
        fx, fy = (xist > 0).mean(), (ysum > 0).mean()
        call = ("female" if fx >= 0.2 and fy < 0.1 else "male" if fy >= 0.2 and fx < 0.1
                else "mixed_or_low")
        expected = {"M": "male", "F": "female"}[donor[1]]
        rows.append({"library": lib, "assigned_donor": donor, "assignment_evidence": ev,
                     "n_cells": X.shape[0], "frac_xist_pos": round(fx, 4),
                     "frac_chrY_pos": round(fy, 4), "expression_sex": call,
                     "donor_code_sex": expected, "concordant": call == expected})
    t = pd.DataFrame(rows)
    t.to_csv(out, sep="\t", index=False)
    print(t.to_string(index=False))
    ok = t["concordant"].all()
    print("PASS: every library's sex agrees with its assigned donor" if ok
          else "FAIL: at least one library disagrees with its assigned donor")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
