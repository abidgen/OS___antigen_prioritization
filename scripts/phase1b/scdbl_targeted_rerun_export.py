#!/usr/bin/env python3
"""Item 4d: targeted inferCNV re-export for patients whose CNV inputs the additional
scDblFinder doublets would materially change.

    python3 -I scdbl_targeted_rerun_export.py <repo> <out_dir>

`scdblfinder_sensitivity.py` applies two prespecified criteria -- a CNV reference set losing
> 10% of its cells or falling below the 50-cell floor, or a high-burden consensus losing > 10%
of its members. Only patients that trip one of them are re-exported here, so the fully
propagated analysis is targeted rather than a blanket rerun of all 11.

The exported object is the primary one minus the scDblFinder-additional doublets. Nothing else
changes: the same lineage annotation, the same reference/observation rule, the same gene order.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

REF_LINEAGES = ("T_NK", "myeloid", "B_plasma", "endothelial")
MIN_REFERENCE_CELLS = 50


def main() -> None:
    repo, out = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
    sys.path.insert(0, str(repo / "src"))
    import anndata as ad

    imp = pd.read_csv(out / "doublet_cnv_impact.tsv", sep="\t")
    need = imp[imp.reference_change_material | imp.consensus_change_material]
    if need.empty:
        print("no patient trips the prespecified criteria; no targeted rerun")
        return
    pats = need.patient.astype(str).tolist()
    print(f"targeted rerun for {len(pats)} patient(s): {', '.join(pats)}")
    print(need[["patient", "reference_fraction_lost", "consensus_fraction_lost",
                "reference_change_material", "consensus_change_material"]].to_string(
                    index=False))

    adata = ad.read_h5ad(out / "tumor_classified.h5ad")
    dest = out / "infercnv_input_scdbl"
    dest.mkdir(exist_ok=True)
    rows = []
    for p in pats:
        sdf = pd.read_csv(out / "scdbl_output" / f"{p}.tsv.gz", sep="\t").set_index("cell")
        dbl = set(sdf.index[sdf.scdbl_class.eq("doublet")])
        m = (adata.obs.patient.astype(str) == p).to_numpy()
        sub = adata[m].copy()
        keep = ~sub.obs_names.isin(dbl)
        sub = sub[keep].copy()
        is_ref = sub.obs.lineage.isin(REF_LINEAGES).to_numpy()
        d = dest / p
        d.mkdir(exist_ok=True)
        counts = sub.layers["counts"]
        counts = counts.tocsr() if sp.issparse(counts) else sp.csr_matrix(counts)
        scipy.io.mmwrite(str(d / "counts.mtx"), counts.T.astype(np.int32))
        pd.Series(sub.var_names).to_csv(d / "genes.tsv", sep="\t", header=False, index=False)
        pd.Series(sub.obs_names).to_csv(d / "cells.tsv", sep="\t", header=False, index=False)
        pd.DataFrame({"cell": sub.obs_names,
                      "group": np.where(is_ref, "reference", "observation")}).to_csv(
            d / "annotations.tsv", sep="\t", header=False, index=False)
        rows.append(dict(patient=p, n_cells_primary=int(m.sum()), n_cells_rerun=sub.n_obs,
                         n_excluded=int(m.sum() - sub.n_obs),
                         n_reference=int(is_ref.sum()),
                         reference_sufficient=int(is_ref.sum()) >= MIN_REFERENCE_CELLS))
        print(f"  {p}: {int(m.sum()):,} -> {sub.n_obs:,} cells "
              f"({int(m.sum() - sub.n_obs):,} excluded), reference {int(is_ref.sum()):,}")
    man = pd.DataFrame(rows)
    man.to_csv(out / "infercnv_scdbl_input_manifest.tsv", sep="\t", index=False)
    print(f"\nwrote {len(rows)} input directories under {dest}")


if __name__ == "__main__":
    main()
