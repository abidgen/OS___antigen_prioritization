#!/usr/bin/env python3
"""Rebuild the two pediatric-atlas assay panels from the staged Zenodo objects.

Usage:
    python3 -I atlas_panels.py <20250917_cite.zip> <adata_spatial_annotated.h5ad> <out_dir>

Writes:
  adt_panel_zenodo18632238.tsv  adt_feature, in_all_runs — the antibody NAME (features column 2)
                                of every "Antibody Capture" feature in the filtered matrices of
                                the 16 CellRanger runs, sorted (Python codepoint order);
                                in_all_runs = 1 if present in all runs.
  xenium_panel_476.tsv          feature, n_cells_by_counts — the spatial object's var index and
                                its per-gene cell count, in var order. Read with h5py: no matrix
                                is loaded.
These are the inputs to adt_gene_map.py and surfaceome_overlap.py.
"""
import gzip
import io
import sys
import zipfile

import h5py
import pandas as pd


def adt_panel(cite_zip: str) -> pd.DataFrame:
    runs = {}
    with zipfile.ZipFile(cite_zip) as z:
        members = sorted(m for m in z.namelist()
                         if m.endswith("filtered_feature_bc_matrix/features.tsv.gz")
                         and not m.startswith("__MACOSX"))
        for m in members:
            f = pd.read_csv(io.BytesIO(gzip.decompress(z.read(m))), sep="\t", header=None,
                            names=["id", "name", "type"])
            runs[m] = f.loc[f["type"] == "Antibody Capture", "name"].tolist()
    if len(runs) != 16:
        raise SystemExit(f"expected 16 CellRanger runs, found {len(runs)}")
    sets = [set(v) for v in runs.values()]
    names = sorted(set().union(*sets))
    return pd.DataFrame({"adt_feature": names,
                         "in_all_runs": [int(all(a in s for s in sets)) for a in names]})


def xenium_panel(h5ad: str) -> pd.DataFrame:
    with h5py.File(h5ad, "r") as f:
        v = f["var"]
        idx = [x.decode() if isinstance(x, bytes) else x for x in v[v.attrs["_index"]][:]]
        n = v["n_cells_by_counts"][:]
    return pd.DataFrame({"feature": idx, "n_cells_by_counts": n})


def main() -> None:
    cite_zip, h5ad, out = sys.argv[1:4]
    a = adt_panel(cite_zip)
    a.to_csv(f"{out}/adt_panel_zenodo18632238.tsv", sep="\t", index=False)
    x = xenium_panel(h5ad)
    x.to_csv(f"{out}/xenium_panel_476.tsv", sep="\t", index=False)
    print(f"ADT: {len(a)} antibodies, {int(a['in_all_runs'].sum())} in all 16 runs; "
          f"Xenium: {len(x)} genes")


if __name__ == "__main__":
    main()
