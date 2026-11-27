"""Phase 1b Step 4: GTEx v10 ingestion -> organ-level bulk states.

Reuses the staged files only (no download):
  GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz   published per-tissue medians
  GTEx_Analysis_v10_RNASeQCv2.4.2_gene_tpm.gct.gz          per-sample TPM (donor distribution)
  GTEx_Analysis_v10_Annotations_*                          sample and subject attributes

Three things this module is careful about:

  TISSUE NAMING. `config/liability_tiers.yaml organ_bulk` names tissues by SMTSD
  ("Brain - Anterior cingulate cortex (BA24)"); the GCT column header is an underscored
  variant ("Brain_Anterior_cingulate_cortex_BA24"). The mapping is derived by a single
  deterministic normalization and then CHECKED: if any configured tissue fails to resolve to
  exactly one column, the loader raises rather than silently dropping a liability tissue.

  GENE IDENTITY. GTEx names genes as versioned Ensembl IDs (ENSG00000223972.5). The version
  suffix is stripped before matching. A candidate with no row is `unmeasured` -- absent from
  the GTEx gene model -- and never zero.

  TPM IS RELATIVE. The median TPM is compared against the configured threshold and nothing
  more. It is not an absolute transcript count and not a surface-protein density.
"""
from __future__ import annotations

import gzip
import re
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from .contract import Contract
from .gate import OrganBulk, organ_bulk_state

GCT_MEDIAN = "GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz"
SAMPLE_ATTR = "GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt"
SUBJECT_ATTR = "GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt"


def normalize_tissue(name: str) -> str:
    """SMTSD -> the GCT column spelling. One rule, applied to both sides and then verified."""
    s = name.replace(" - ", "_").strip()
    s = re.sub(r"[()]", "", s)
    s = re.sub(r"\s+", "_", s)
    return s


def gtex_dir(repo: Path) -> Path:
    return repo / "data" / "raw" / "gtex_v10"


def read_median_tpm(repo: Path, contract: Contract,
                    genes: list[str] | None = None) -> tuple[pd.DataFrame, dict]:
    """Published median TPM for the configured liability tissues only.

    Returns (frame indexed by gene symbol with one column per SMTSD, tissue_column_map).
    """
    path = gtex_dir(repo) / GCT_MEDIAN
    with gzip.open(path, "rt") as f:
        f.readline()                       # "#1.2"
        f.readline()                       # dimensions
        header = f.readline().rstrip("\n").split("\t")
    columns = header[2:]
    by_norm = {}
    for c in columns:
        by_norm.setdefault(c, []).append(c)

    wanted: dict[str, str] = {}
    problems = []
    for organ, spec in contract.organ_bulk.items():
        for t in spec["tissues"]:
            smtsd = t["smtsd"]
            norm = normalize_tissue(smtsd)
            hits = by_norm.get(norm, [])
            if len(hits) != 1:
                problems.append(f"{smtsd!r} -> {norm!r}: {len(hits)} matching GCT columns")
            else:
                wanted[smtsd] = hits[0]
    if problems:
        raise RuntimeError("GTEx tissue mapping failed; refusing to drop a liability tissue:\n  "
                           + "\n  ".join(problems))

    usecols = ["Name", "Description"] + sorted(set(wanted.values()))
    df = pd.read_csv(path, sep="\t", skiprows=2, usecols=usecols)
    df["gene_id"] = df["Name"].str.replace(r"\.\d+$", "", regex=True)   # strip the version
    if genes is not None:
        df = df[df["Description"].isin(set(genes))]
    # one row per symbol: GTEx can carry several Ensembl IDs per symbol, so the row with the
    # highest median across the liability tissues is kept and the collision is reported.
    cols = sorted(set(wanted.values()))
    df["_max"] = df[cols].max(axis=1)
    dups = df["Description"].duplicated(keep=False)
    collisions = (df.loc[dups, ["Description", "gene_id", "_max"]]
                  .sort_values(["Description", "_max"], ascending=[True, False]))
    df = (df.sort_values("_max", ascending=False)
            .drop_duplicates("Description", keep="first")
            .set_index("Description"))
    out = df[cols].rename(columns={v: k for k, v in wanted.items()})
    meta = {"tissue_column_map": wanted, "gene_id": df["gene_id"].to_dict(),
            "symbol_collisions": collisions, "path": str(path)}
    return out, meta


def expression_sample_ids(repo: Path) -> set[str]:
    """The sample IDs that actually carry expression: the per-sample GCT's header.

    SampleAttributes lists EVERY GTEx sample, including assays that are not RNA-seq (WGS,
    methylation and so on). Counting donors from the annotations alone therefore overstates
    RNA-seq coverage -- for Lung, 738 annotated donors against 604 with expression. The donor
    counts in config/liability_tiers.yaml were built by Phase 0b's gtex_inventory.py from the
    intersection with this header, which is the number that matters for a bulk negative, so
    the same intersection is applied here.
    """
    with gzip.open(gtex_dir(repo) / "GTEx_Analysis_v10_RNASeQCv2.4.2_gene_tpm.gct.gz", "rt") as f:
        f.readline()
        f.readline()
        header = f.readline().rstrip("\n").split("\t")
    return set(header[2:])


def donor_counts(repo: Path, contract: Contract) -> pd.DataFrame:
    """Sample and donor counts per liability tissue, over RNA-seq samples that carry expression.

    The configured `donors` numbers came from this same source in Phase 0b; recomputing them
    here means a config that drifts from the data is caught rather than trusted.
    """
    sa = pd.read_csv(gtex_dir(repo) / SAMPLE_ATTR, sep="\t", usecols=["SAMPID", "SMTSD"],
                     dtype=str)
    sa = sa[sa["SAMPID"].isin(expression_sample_ids(repo))]
    sa["SUBJID"] = sa["SAMPID"].str.split("-").str[:2].str.join("-")
    wanted = {t["smtsd"] for spec in contract.organ_bulk.values() for t in spec["tissues"]}
    sa = sa[sa["SMTSD"].isin(wanted)]
    return (sa.groupby("SMTSD").agg(samples=("SAMPID", "nunique"),
                                    donors=("SUBJID", "nunique")).reset_index())


@dataclass(frozen=True)
class GtexEvidence:
    organ_states: dict               # gene -> {organ: OrganBulk}
    medians: pd.DataFrame
    meta: dict


def organ_states(repo: Path, contract: Contract, genes: list[str],
                 threshold: float | None = None) -> GtexEvidence:
    """The organ-level half of the Tier A requirement, for every gene x configured organ."""
    med, meta = read_median_tpm(repo, contract, genes=genes)
    states: dict[str, dict[str, OrganBulk]] = {}
    for gene in genes:
        row = med.loc[gene] if gene in med.index else None
        per_organ = {}
        for organ, spec in contract.organ_bulk.items():
            medians = {}
            for t in spec["tissues"]:
                medians[t["smtsd"]] = (None if row is None else
                                       (None if pd.isna(row[t["smtsd"]]) else
                                        float(row[t["smtsd"]])))
            per_organ[organ] = organ_bulk_state(contract, gene=gene, organ=organ,
                                                medians=medians, threshold=threshold)
        states[gene] = per_organ
    return GtexEvidence(organ_states=states, medians=med, meta=meta)


__all__ = ["normalize_tissue", "read_median_tpm", "donor_counts", "organ_states",
           "expression_sample_ids",
           "GtexEvidence", "gtex_dir"]
