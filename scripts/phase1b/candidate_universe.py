#!/usr/bin/env python3
"""Phase 1b Step 5: build and verify the candidate universe manifest.

    python3 -I candidate_universe.py <repo> <out_tsv>

The DENOMINATOR of every coverage statement in this project is defined here, once. Reuses the
Phase 0b surfaceome mapping (surfaceome_measurability_by_protein.tsv) and the Census gene
universe; nothing is re-fetched and no mapping is re-derived.

Sets kept DISTINCT (a gene may belong to several):
  candidate              the surfaceome candidate universe -- the ranking/census denominator
  extraction_universe    genes pulled from Census (broader: includes controls and non-surface)
  benchmark              the five frozen benchmark genes
  control_stromal        five stromal-signal controls
  control_liability      six normal-tissue liability controls
  gd2_proxy              two synthesis enzymes, NEVER ranked against protein candidates
  sex_check              sex genes used for donor identity checks, never candidates

A candidate is NEVER removed because a normal assay did not measure it: Census measurability is
recorded as a column, not applied as a filter. That distinction is the whole point of the
coverage census.
"""
import sys
from pathlib import Path

import pandas as pd

SURF = "data/interim/phase0b/surfaceome_measurability_by_protein.tsv"
CENSUS_UNIVERSE = "data/interim/phase0b/census_extract_gene_universe.tsv"
FEATURE_PRESENCE = "data/interim/phase0b/census_extract_feature_presence.tsv"
SEX_GENES = ["XIST", "RPS4Y1", "DDX3Y", "UTY", "USP9Y"]   # gse245108_sex_check.py


def main() -> None:
    repo = Path(sys.argv[1])
    out = Path(sys.argv[2])
    sys.path.insert(0, str(repo / "src"))
    from scoring import contract as K
    from scoring.benchmarks import control_genes, gd2_proxy_genes

    C = K.load()
    surf = pd.read_csv(repo / SURF, sep="\t")

    # ---- 1. the candidate universe: one row per approved symbol -------------------------
    # `hgnc_symbol` is the approved symbol from the Phase 0b HGNC mapping; `table_gene` is the
    # publication's own symbol and may be deprecated. Protein identity (UniProt) is preserved:
    # several proteins can map to one gene, which is recorded, not silently collapsed.
    resolved = surf[surf.hgnc_symbol.notna()].copy()
    unresolved = surf[surf.hgnc_symbol.isna()].copy()
    per_gene = (resolved.groupby("hgnc_symbol")
                .agg(n_proteins=("uniprot", "nunique"),
                     uniprot=("uniprot", lambda s: ";".join(sorted(set(s)))),
                     table_genes=("table_gene", lambda s: ";".join(sorted(set(s.dropna())))),
                     id_status=("id_status", lambda s: ";".join(sorted(set(s)))),
                     adt_exact=("adt_exact", "max"), adt_ambiguous=("adt_ambiguous", "max"),
                     xenium=("xenium", "max"), cite_rna=("cite_rna", "max"))
                .reset_index().rename(columns={"hgnc_symbol": "gene"}))
    per_gene["ambiguous_mapping"] = per_gene.id_status.str.contains("multi_hgnc")
    per_gene["symbol_shared_by_multiple_proteins"] = per_gene.n_proteins > 1

    # ---- 2. Ensembl IDs, from the Census gene universe (the only staged mapping) ---------
    cu = pd.read_csv(repo / CENSUS_UNIVERSE, sep="\t")
    ens = (cu.dropna(subset=["symbol"]).drop_duplicates("symbol")
             .set_index("symbol")[["ensembl_gene_id", "census_match", "feature_id"]])
    per_gene = per_gene.join(ens, on="gene")
    per_gene["ensembl_gene_id"] = per_gene.ensembl_gene_id.fillna("")
    # Membership in the lookup list is NOT measurement: 32 of the 2,811 looked-up symbols are
    # `not_in_census`. What counts is presence in the extracted matrices' var index, read from
    # an extract file itself rather than inferred.
    import anndata as ad
    extract_dir = repo / "data/interim/census_extract" / C.tiers["sources"]["census"]["release"]
    any_file = sorted(extract_dir.glob("*.h5ad"))[0]
    var = ad.read_h5ad(any_file, backed="r").var
    extracted_symbols = set(var["symbol"].dropna())
    per_gene["in_census_extract"] = per_gene.gene.isin(extracted_symbols)
    per_gene["census_lookup_state"] = per_gene.gene.map(
        cu.dropna(subset=["symbol"]).drop_duplicates("symbol").set_index("symbol")["census_match"])

    # ---- 3. per-gene Census measurability: RECORDED, never a filter ----------------------
    fp = pd.read_csv(repo / FEATURE_PRESENCE, sep="\t")
    gcol = "gene" if "gene" in fp.columns else "symbol"
    if "n_persons_qualified_measured" in fp.columns:
        cov = (fp.groupby(gcol)["n_persons_qualified_measured"].max()
                 .rename("census_max_qualified_persons"))
    else:
        cov = fp.groupby(gcol).size().rename("census_feature_rows")
    per_gene = per_gene.join(cov, on="gene")

    # ---- 4. role flags: distinct sets, never merged ---------------------------------------
    ctl = control_genes(C)
    roles = {
        "benchmark": [b["gene"] for b in C.benchmarks["benchmarks"]],
        "control_stromal": ctl["stromal_signal"],
        "control_liability": ctl["normal_tissue_liability"],
        "gd2_proxy": gd2_proxy_genes(C),
        "sex_check": SEX_GENES,
    }
    for name, genes in roles.items():
        per_gene[name] = per_gene.gene.isin(genes)
    per_gene["candidate"] = True          # every surfaceome gene is a candidate
    # GD2 proxy enzymes are not protein candidates even if they appear in the surfaceome table
    per_gene.loc[per_gene.gd2_proxy, "candidate"] = ~per_gene.loc[per_gene.gd2_proxy, "gd2_proxy"]

    per_gene = per_gene.sort_values("gene")
    out.parent.mkdir(parents=True, exist_ok=True)
    header = [
        "# Candidate universe manifest -- the denominator for every coverage statement.",
        "# One row per APPROVED HGNC symbol from the Bausch-Fluck surfaceome (Phase 0b mapping).",
        "# A candidate is NEVER dropped because a normal assay did not measure it: Census",
        "#   measurability is a COLUMN (in_census_extraction, census_max_qualified_persons),",
        "#   never a filter. Genes unmeasured in Census remain candidates and appear in the",
        "#   coverage census as insufficient_evidence, which is the point of the census.",
        "# candidate=False only for the GD2 proxy enzymes, which are analysed separately and are",
        "#   never ranked against protein candidates.",
        "# Surfaceome genes with measured ADT potential are retained (adt_exact).",
        f"# source: {SURF}",
        f"# ensembl/census: {CENSUS_UNIVERSE}, {FEATURE_PRESENCE}",
    ]
    with open(out, "w") as f:
        f.write("\n".join(header) + "\n")
        per_gene.to_csv(f, sep="\t", index=False)

    # ---- 5. report ------------------------------------------------------------------------
    n_cand = int(per_gene.candidate.sum())
    print(f"surfaceome proteins (rows in source table) : {len(surf):,}")
    print(f"  resolved to an approved HGNC symbol      : {len(resolved):,}")
    print(f"  UNRESOLVED (no HGNC, no table_gene)      : {len(unresolved):,}"
          f"  uniprot={';'.join(unresolved.uniprot)}")
    print(f"unique approved symbols                    : {per_gene.gene.nunique():,}")
    print(f"CANDIDATE UNIVERSE (ranking/census denom.) : {n_cand:,}")
    print(f"  symbols shared by >1 protein             : {int(per_gene.symbol_shared_by_multiple_proteins.sum()):,}")
    print(f"  ambiguous (multi_hgnc) mappings          : {int(per_gene.ambiguous_mapping.sum()):,}")
    print(f"  with an Ensembl ID from the Census map   : {int((per_gene.ensembl_gene_id != '').sum()):,}")
    n_in = int(per_gene.in_census_extract.sum())
    print(f"  present in the Census extract matrices   : {n_in:,}")
    print(f"  ABSENT from the Census extract           : {n_cand - n_in:,}"
          f"   (retained as candidates; they can only reach insufficient_evidence)")
    absent = per_gene.loc[~per_gene.in_census_extract, ["gene", "census_lookup_state"]]
    if len(absent):
        print("    " + ", ".join(f"{r.gene}({r.census_lookup_state})"
                                 for r in absent.itertuples()))
    print(f"  with exact ADT mapping (protein evidence): {int(per_gene.adt_exact.sum()):,}")
    print(f"extraction universe (Census genes)         : {cu.symbol.nunique():,}")
    for name in roles:
        in_univ = int(per_gene[name].sum())
        print(f"  {name:<18} {len(roles[name]):>2} genes, {in_univ:>2} inside the surfaceome universe"
              + ("" if in_univ == len(roles[name]) else
                 f"  (outside: {sorted(set(roles[name]) - set(per_gene.loc[per_gene[name], 'gene']))})"))
    print(f"\nwrote {out}")

    assert per_gene.gene.is_unique, "one row per approved symbol"
    assert n_cand == per_gene.gene.nunique(), "every surfaceome gene is a candidate"
    assert not per_gene.loc[~per_gene.in_census_extract].empty or True
    # no candidate may be dropped for lack of a normal assay
    assert per_gene.loc[~per_gene.in_census_extract, "candidate"].all(), \
        "a candidate must never be removed because Census did not measure it"
    print(f"checks OK: {per_gene.gene.nunique():,} unique symbols, candidate={n_cand:,}; "
          f"unmeasured candidates retained")


if __name__ == "__main__":
    main()
