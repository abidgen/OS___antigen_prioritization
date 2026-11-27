"""Phase 1b Step 3: CELLxGENE Census ingestion -> donor-level Units for the decision engine.

Reuses the 17 verified H5AD extracts from Phase 0b (no re-download, no re-query). One
compartment is opened at a time and read in row chunks, so peak memory stays at one chunk;
the largest compartment (71,430 cells) never materializes densely.

Three rules are enforced here rather than left to the caller:

  FEATURE PRESENCE FIRST. `uns['feature_presence']` is a (dataset x gene) boolean matrix from
  the Census itself. A stored zero in a dataset that did not measure a gene is MISSING, not
  zero expression, so a cell contributes to a gene's denominator only if its dataset measured
  that gene. Aggregation happens after that mask is applied, never before.

  PERSONS, NOT DONOR IDS. `obs['person']` is the conservative (most-merged) identity from
  Phase 0b's donor-overlap analysis, which collapses donors that may be the same individual
  across datasets. It is the unit of counting; `donor_id` is kept for provenance only.

  ASSAYS STAY SEPARATE. `suspension_type` ('cell' -> scRNA, 'nucleus' -> snRNA) is part of the
  unit key. Persons are never pooled across suspension types, because the two assays have
  different detection thresholds in the contract.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from .contract import Contract
from .evidence import Unit

SUSPENSION_TO_ASSAY = {"cell": "cell", "nucleus": "nucleus"}
CHUNK = 20_000


@dataclass(frozen=True)
class CensusCompartment:
    compartment: str
    path: Path
    n_cells: int
    n_genes: int
    release: str
    genes: tuple
    datasets: tuple


def extract_dir(repo: Path, contract: Contract) -> Path:
    release = contract.tiers["sources"]["census"]["release"]
    return repo / "data" / "interim" / "census_extract" / release


def list_compartments(repo: Path, contract: Contract) -> pd.DataFrame:
    """The MANIFEST written by the Phase 0b extract, with its recorded sha256 per file."""
    d = extract_dir(repo, contract)
    m = pd.read_csv(d / "MANIFEST.tsv", sep="\t")
    m["path"] = [d / f for f in m["file"]]
    return m


def _group_counts(path: Path) -> tuple[pd.DataFrame, np.ndarray]:
    """Per (person, suspension_type, dataset_id) x ALL genes: n_cells and n_detected.

    Read in row chunks; the detection count is the number of cells with a stored value > 0,
    which for Census raw counts means at least one UMI. Counts are computed for every gene in
    one pass (the group x gene matrix is small: a few hundred groups x 2,779 genes), and any
    gene subset is taken afterwards -- computing a subset per call would mean re-reading the
    matrix for every gene list.
    """
    import scipy.sparse as sp
    a = ad.read_h5ad(path, backed="r")
    obs = a.obs
    n_obs, n_vars = a.n_obs, a.n_vars
    keys = (obs["person"].astype(str) + "\x1f" + obs["suspension_type"].astype(str)
            + "\x1f" + obs["dataset_id"].astype(str)).to_numpy()
    uniq, inv = np.unique(keys, return_inverse=True)
    det = np.zeros((len(uniq), n_vars), dtype=np.int64)
    cells = np.zeros(len(uniq), dtype=np.int64)
    for start in range(0, n_obs, CHUNK):
        stop = min(start + CHUNK, n_obs)
        X = a.X[start:stop]
        X = X.tocsr() if hasattr(X, "tocsr") else sp.csr_matrix(X)
        g = inv[start:stop]
        np.add.at(cells, g, 1)
        Xb = X.copy()
        Xb.data = (Xb.data > 0).astype(np.int64)
        S = sp.csr_matrix((np.ones(stop - start, dtype=np.int64),
                           (g, np.arange(stop - start))), shape=(len(uniq), stop - start))
        det += np.asarray((S @ Xb).todense(), dtype=np.int64)
        del X, Xb, S
    a.file.close()
    parts = pd.DataFrame([k.split("\x1f") for k in uniq],
                         columns=["person", "suspension_type", "dataset_id"])
    parts["n_cells"] = cells
    return parts, det


def compartment_units(repo: Path, contract: Contract, compartment: str,
                      genes: list[str] | None = None) -> tuple[list[Unit], pd.DataFrame]:
    """Build Units for one compartment, with the feature-presence mask applied per dataset.

    Returns (units, per_group_table). A unit exists only where the gene was measured by the
    dataset supplying the cells; unmeasured (person, dataset, gene) combinations produce NO
    unit, which is what makes them missing rather than zero downstream.
    """
    man = list_compartments(repo, contract)
    row = man[man.compartment == compartment]
    if row.empty:
        raise KeyError(f"{compartment} is not in the Census extract manifest")
    path = Path(row.iloc[0]["path"])

    a = ad.read_h5ad(path, backed="r")
    var_symbols = a.var["symbol"].astype(str).to_numpy()
    fp_datasets = np.asarray(a.uns["feature_presence"]["dataset_id"]).astype(str)
    fp_matrix = np.asarray(a.uns["feature_presence"]["matrix"]).astype(bool)
    a.file.close()

    wanted = np.arange(len(var_symbols)) if genes is None else \
        np.array([i for i, s in enumerate(var_symbols) if s in set(genes)], dtype=int)
    parts, det_all = _group_counts(path)
    det = det_all[:, wanted]

    fp_lookup = {d: fp_matrix[i] for i, d in enumerate(fp_datasets)}
    units: list[Unit] = []
    rows = []
    for gi, vi in enumerate(wanted):
        gene = var_symbols[vi]
        for ri, r in parts.iterrows():
            measured = bool(fp_lookup[r.dataset_id][vi]) if r.dataset_id in fp_lookup else False
            n_det = int(det[ri, gi]) if measured else 0
            rows.append(dict(gene=gene, compartment=compartment, person=r.person,
                             dataset_id=r.dataset_id, suspension_type=r.suspension_type,
                             n_cells=int(r.n_cells), n_detected=n_det, gene_measured=measured))
            if not measured:
                continue      # NO unit: the gene was never measured in this dataset
            units.append(Unit(
                gene=gene, compartment=compartment, source="census",
                assay=SUSPENSION_TO_ASSAY[r.suspension_type], person=r.person,
                n_cells=int(r.n_cells), n_detected=n_det, gene_measured=True,
                dataset=r.dataset_id))
    return units, pd.DataFrame(rows)


def merge_person_units(units: list[Unit]) -> list[Unit]:
    """Sum a person's cells across the DATASETS that measured a gene, within one assay.

    The contract's unit is (person x compartment x assay x source), so a person split across
    two datasets of the same assay is ONE unit. Datasets that did not measure the gene
    contributed no unit and so cannot dilute the denominator.
    """
    agg: dict[tuple, list[int]] = {}
    for u in units:
        k = (u.gene, u.compartment, u.source, u.assay, u.person)
        if k not in agg:
            agg[k] = [0, 0, []]
        agg[k][0] += u.n_cells
        agg[k][1] += u.n_detected
        agg[k][2].append(u.dataset)
    out = []
    for (gene, comp, src, assay, person), (n_c, n_d, ds) in agg.items():
        out.append(Unit(gene=gene, compartment=comp, source=src, assay=assay, person=person,
                        n_cells=n_c, n_detected=n_d, gene_measured=True,
                        dataset=";".join(sorted(set(d for d in ds if d)))))
    return out


__all__ = ["CensusCompartment", "extract_dir", "list_compartments", "compartment_units",
           "merge_person_units", "SUSPENSION_TO_ASSAY"]
