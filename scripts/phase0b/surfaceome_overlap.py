#!/usr/bin/env python3
"""Per-assay measurability of the Bausch-Fluck in silico surfaceome in the normal references.

Usage:
    python3 -I surfaceome_overlap.py <surfaceome.xlsx> <hgnc_complete_set.txt> \
        <adt_gene_map.tsv> <xenium_panel.tsv> <cite.zip> <out_prefix> \
        [--sheet NAME] [--header-row N] [--expect-rows N] [--accession-col NAME] [--gene-col NAME]

For the staged PNAS Dataset S1 (pnas.1808790115.sd01.xls) the surfaceome is sheet
`11.7_Surfaceome`, whose row 0 is a title and row 1 the header:
    --sheet 11.7_Surfaceome --header-row 1 --expect-rows 2886

Answers ONE question per assay: can this assay measure this surfaceome protein's gene at all?
That is measurability, not gate eligibility. Eligibility also needs compartment coverage,
QC and an observed result (see tier_coverage.py and, later, the gate itself).

Assays are reported SEPARATELY and never merged:
    adt_exact      144-antibody CITE-seq panel, mapping_status == exact only
    adt_ambiguous  gene appears only in multi_gene / isoform_specific ADT mappings
    xenium         476-gene Xenium panel (spatial RNA)
    cite_rna       whole-transcriptome CITE-seq RNA (features.tsv of the CellRanger runs)

Identifier handling: surfaceome rows are keyed by UniProt accession and mapped to HGNC via
HGNC `uniprot_ids`. Accessions mapping to 0 or >1 HGNC genes are KEPT and flagged
(`id_status`), with the table's own gene column as a fallback that is also flagged. Nothing is
silently dropped, and nothing ambiguous is silently resolved.

Writes <out_prefix>_by_protein.tsv and <out_prefix>_summary.tsv.
"""
import argparse
import gzip
import io
import zipfile

import pandas as pd


def cite_features(zpath: str) -> pd.DataFrame:
    """Gene features of every filtered_feature_bc_matrix in the zip; must be identical."""
    sets = {}
    with zipfile.ZipFile(zpath) as z:
        members = [m for m in z.namelist()
                   if m.endswith("filtered_feature_bc_matrix/features.tsv.gz")]
        for m in members:
            with z.open(m) as f:
                df = pd.read_csv(io.BytesIO(gzip.decompress(f.read())), sep="\t",
                                 header=None, names=["id", "name", "type"])
            sets[m] = df[df["type"] == "Gene Expression"]
    if not sets:
        raise SystemExit("no features.tsv.gz found in the CITE zip")
    ref = next(iter(sets.values()))
    for m, df in sets.items():
        if set(df["id"]) != set(ref["id"]):
            raise SystemExit(f"feature universe differs across runs: {m}")
    print(f"cite_rna: {len(sets)} runs, identical universe of {len(ref):,} genes")
    return ref


def main() -> None:
    ap = argparse.ArgumentParser()
    for a in ("surfaceome", "hgnc", "adt_map", "xenium", "cite_zip", "out_prefix"):
        ap.add_argument(a)
    ap.add_argument("--sheet", default=0)
    ap.add_argument("--header-row", type=int, default=0)
    ap.add_argument("--expect-rows", type=int, default=None,
                    help="fail unless the sheet has exactly this many data rows")
    ap.add_argument("--accession-col", default="UniProt accession")
    ap.add_argument("--gene-col", default="UniProt gene")
    args = ap.parse_args()

    surf = pd.read_excel(args.surfaceome, sheet_name=args.sheet, header=args.header_row,
                         dtype=str)
    surf = surf.dropna(how="all")
    if args.expect_rows is not None and len(surf) != args.expect_rows:
        raise SystemExit(f"expected {args.expect_rows} surfaceome rows, read {len(surf)}")
    for col in (args.accession_col, args.gene_col):
        if col not in surf.columns:
            raise SystemExit(f"column {col!r} not in surfaceome sheet. Columns: "
                             f"{list(surf.columns)}. Pass --accession-col / --gene-col.")
    surf = surf[[args.accession_col, args.gene_col]].rename(
        columns={args.accession_col: "uniprot", args.gene_col: "table_gene"})
    surf["uniprot"] = surf["uniprot"].str.strip()
    print(f"surfaceome rows: {len(surf):,} ({surf['uniprot'].nunique():,} distinct accessions)")

    hgnc = pd.read_csv(args.hgnc, sep="\t", dtype=str, keep_default_na=False,
                       usecols=["symbol", "status", "uniprot_ids", "ensembl_gene_id"])
    hgnc = hgnc[hgnc["status"] == "Approved"]
    up = (hgnc.assign(uniprot=hgnc["uniprot_ids"].str.split("|")).explode("uniprot"))
    up = up[up["uniprot"] != ""]
    acc2 = up.groupby("uniprot")["symbol"].agg(lambda s: sorted(set(s)))

    def resolve(r):
        genes = acc2.get(r["uniprot"], [])
        if len(genes) == 1:
            return genes[0], "exact"
        if len(genes) > 1:
            return "|".join(genes), "multi_hgnc"
        tg = r["table_gene"] if isinstance(r["table_gene"], str) else ""
        if tg:
            return tg, "no_hgnc_uniprot_fallback_table_gene"
        return "", "unresolved_no_hgnc_no_table_gene"
    surf[["hgnc_symbol", "id_status"]] = surf.apply(resolve, axis=1, result_type="expand")
    sym2ens = dict(zip(hgnc["symbol"], hgnc["ensembl_gene_id"]))

    adt = pd.read_csv(args.adt_map, sep="\t", dtype=str, keep_default_na=False)
    adt = adt.assign(g=adt["hgnc_symbols"].str.split("|")).explode("g")
    adt_exact = set(adt.loc[adt["mapping_status"] == "exact", "g"])
    adt_amb = set(adt.loc[adt["mapping_status"].isin(["multi_gene", "isoform_specific"]), "g"])
    xen = set(pd.read_csv(args.xenium, sep="\t")["feature"])
    cite = cite_features(args.cite_zip)
    cite_ens, cite_sym = set(cite["id"]), set(cite["name"])

    def flags(sym_field: str):
        syms = [s for s in sym_field.split("|") if s]
        ens = [sym2ens.get(s, "") for s in syms]
        return pd.Series({
            "adt_exact": any(s in adt_exact for s in syms),
            "adt_ambiguous": (not any(s in adt_exact for s in syms))
                             and any(s in adt_amb for s in syms),
            "xenium": any(s in xen for s in syms),
            # Ensembl join first (robust to symbol drift); symbol only as fallback, flagged
            "cite_rna": any(e in cite_ens for e in ens if e) or any(s in cite_sym for s in syms),
            "cite_rna_by_symbol_only": (not any(e in cite_ens for e in ens if e))
                                       and any(s in cite_sym for s in syms),
        })
    surf = pd.concat([surf, surf["hgnc_symbol"].apply(flags)], axis=1)
    surf.to_csv(f"{args.out_prefix}_by_protein.tsv", sep="\t", index=False)

    n = len(surf)
    rows = [{"assay": a, "n_measurable": int(surf[a].sum()), "of_surfaceome": n,
             "fraction": round(surf[a].mean(), 4)}
            for a in ("adt_exact", "adt_ambiguous", "xenium", "cite_rna")]
    # Rows are UniProt entries, not genes: HLA alleles are separate entries (87 rows -> a few
    # HLA genes), so per-entry counts overstate gene coverage. Report distinct genes too.
    g = surf[surf["hgnc_symbol"] != ""]
    ng = g["hgnc_symbol"].nunique()
    rows += [{"assay": f"{a}__distinct_genes",
              "n_measurable": int(g.loc[g[a], "hgnc_symbol"].nunique()),
              "of_surfaceome": ng,
              "fraction": round(g.loc[g[a], "hgnc_symbol"].nunique() / ng, 4)}
             for a in ("adt_exact", "adt_ambiguous", "xenium", "cite_rna")]
    rows += [{"assay": f"id_status={k}", "n_measurable": int(v), "of_surfaceome": n,
              "fraction": round(v / n, 4)}
             for k, v in surf["id_status"].value_counts().items()]
    summ = pd.DataFrame(rows)
    summ.to_csv(f"{args.out_prefix}_summary.tsv", sep="\t", index=False)
    print(summ.to_string(index=False))
    print(f"\nwrote {args.out_prefix}_by_protein.tsv / _summary.tsv")


if __name__ == "__main__":
    main()
