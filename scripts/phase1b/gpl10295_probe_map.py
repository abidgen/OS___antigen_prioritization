#!/usr/bin/env python3
"""Step 2: build and verify the GPL10295 probe-to-gene map, and PRESPECIFY probe aggregation.

    python3 -I gpl10295_probe_map.py <repo> <out_dir>

GPL10295 is "Illumina human-6 v2.0 expression beadchip (using nuIDs as identifier)". Its IDs
are nuIDs, and the GSE21257 submitters noted that Illumina identifiers are unstable across chip
versions -- which is exactly why the map is built from the platform's own table and audited
here, rather than assumed.

THE AGGREGATION POLICY IS PRESPECIFIED IN THIS FILE, BEFORE ANY EXPRESSION IS READ:

  * probe -> gene uses the platform's `Symbol` column, mapped to an APPROVED HGNC symbol via
    the Phase 0b HGNC table. A probe whose symbol does not resolve is `unmapped` and its
    expression is MISSING EVIDENCE, never zero.
  * a probe listing several symbols (separated by `/`, `;` or `|`) is `ambiguous` and is
    DROPPED, because it cannot be attributed to one gene. Dropped probes are counted.
  * where several probes map to one gene, the gene's per-sample value is the MAXIMUM across its
    probes. Rationale: Illumina probes for one gene differ mainly in hybridization efficiency,
    and a probe that fails to hybridize produces a background value that would drag a mean
    down and manufacture a false negative. The maximum is the standard "most sensitive probe"
    convention and it errs toward DETECTION, i.e. against the project's interest, since a
    normal-tissue or tumor detection call is harder to dismiss when taken from the most
    responsive probe. The alternative (mean) is run as a recorded sensitivity.
  * no probe is chosen by looking at LRRC15 or any other benchmark: the policy is uniform over
    all 48,701 probes and is fixed here, in code, before any expression value is loaded.
"""
import gzip
import io
import re
import sys
from pathlib import Path

import pandas as pd

AGGREGATION_PRIMARY = "max_across_probes"
AGGREGATION_SENSITIVITY = "mean_across_probes"
MULTI_SYMBOL_SPLIT = re.compile(r"[/;|]")


def read_platform_table(path: Path) -> pd.DataFrame:
    with gzip.open(path, "rt", errors="replace") as f:
        lines = f.readlines()
    start = next(i for i, l in enumerate(lines) if l.startswith("!platform_table_begin"))
    end = next(i for i, l in enumerate(lines) if l.startswith("!platform_table_end"))
    return pd.read_csv(io.StringIO("".join(lines[start + 1:end])), sep="\t", dtype=str)


def main() -> None:
    repo = Path(sys.argv[1]).resolve()
    out = Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)

    plat = read_platform_table(repo / "data/raw/GPL10295/GPL10295.soft.gz")
    print(f"platform table rows: {len(plat):,} | columns: {list(plat.columns)}")

    probes = pd.read_csv(out / "gse21257_probes.tsv", sep="\t")
    expr_ids = set(probes.probe_id)
    print(f"expression probes in GSE21257: {len(expr_ids):,}")

    plat = plat.rename(columns={"ID": "probe_id"})
    cov = plat[plat.probe_id.isin(expr_ids)]
    missing = expr_ids - set(plat.probe_id)
    print(f"annotation coverage: {len(cov):,} of {len(expr_ids):,} expression probes "
          f"({len(cov) / len(expr_ids) * 100:.2f}%)")
    print(f"expression probes with NO annotation row: {len(missing):,}")

    # ---- approved symbols ---------------------------------------------------------------
    # pick the HGNC table explicitly: rglob order would otherwise hand back ACCESS_LOG.txt
    hgnc_file = sorted((repo / "data/raw/hgnc").rglob("hgnc_complete_set.txt"))[-1]
    h = pd.read_csv(hgnc_file, sep="\t", dtype=str, low_memory=False)
    if "symbol" not in h.columns:
        raise RuntimeError(f"{hgnc_file} has no `symbol` column: {list(h.columns)[:8]}")
    approved = set(h["symbol"].dropna())
    if not approved:
        raise RuntimeError("HGNC approved-symbol set is empty; refusing to map probes")
    alias_to_approved: dict[str, str] = {}
    for col in ("alias_symbol", "prev_symbol"):
        if col in h.columns:
            for sym, aliases in zip(h["symbol"], h[col].fillna("")):
                for a in aliases.split("|"):
                    if a and a not in approved:
                        alias_to_approved.setdefault(a, sym)
    ens = (h.dropna(subset=["symbol"]).drop_duplicates("symbol")
           .set_index("symbol")["ensembl_gene_id"].to_dict()
           if "ensembl_gene_id" in h.columns else {})
    print(f"HGNC: {len(approved):,} approved symbols, {len(alias_to_approved):,} alias/prev "
          f"symbols resolvable")

    rows = []
    for r in cov.itertuples():
        raw_sym = ("" if pd.isna(r.Symbol) else str(r.Symbol)).strip()
        parts = [p.strip() for p in MULTI_SYMBOL_SPLIT.split(raw_sym) if p.strip()]
        if not parts:
            status, gene = "unmapped_no_symbol", None
        elif len(parts) > 1:
            status, gene = "ambiguous_multi_symbol", None
        elif parts[0] in approved:
            status, gene = "exact", parts[0]
        elif parts[0] in alias_to_approved:
            status, gene = "alias_resolved", alias_to_approved[parts[0]]
        else:
            status, gene = "unmapped_symbol_not_in_hgnc", None
        rows.append(dict(probe_id=r.probe_id, illumina_probe_id=r.Illumina_ProbeID,
                         platform_symbol=raw_sym, gb_acc=r.GB_ACC, mapping_status=status,
                         gene=gene, ensembl_gene_id=ens.get(gene, "") if gene else ""))
    m = pd.DataFrame(rows)
    for p in sorted(missing):
        m = pd.concat([m, pd.DataFrame([dict(probe_id=p, illumina_probe_id=None,
                                             platform_symbol="", gb_acc=None,
                                             mapping_status="no_annotation_row", gene=None,
                                             ensembl_gene_id="")])], ignore_index=True)
    m["aggregation_primary"] = AGGREGATION_PRIMARY
    m["aggregation_sensitivity"] = AGGREGATION_SENSITIVITY
    m.to_csv(out / "gpl10295_probe_map.tsv", sep="\t", index=False)

    print("\nmapping status:")
    print(m.mapping_status.value_counts().to_string())
    mapped = m[m.gene.notna()]
    print(f"\nprobes mapped to an approved symbol : {len(mapped):,}")
    print(f"distinct genes represented          : {mapped.gene.nunique():,}")
    per_gene = mapped.groupby("gene").size()
    print(f"genes with >1 probe                 : {int((per_gene > 1).sum()):,} "
          f"(max {int(per_gene.max())} probes)")
    print(f"genes with an Ensembl ID            : "
          f"{int((mapped.drop_duplicates('gene').ensembl_gene_id != '').sum()):,}")

    cand = pd.read_csv(out / "candidate_universe.tsv", sep="\t", comment="#")
    cand = set(cand.loc[cand.candidate.astype(str).isin(["True", "true"]), "gene"])
    covered = cand & set(mapped.gene)
    print(f"\nsurfaceome candidates with >=1 usable probe: {len(covered):,} of {len(cand):,}")
    print(f"candidates with NO usable probe (missing evidence, not zero): "
          f"{len(cand - covered):,}")
    bench = ["LRRC15", "ALPL", "FOLR1", "CD276", "ERBB2"]
    print("\nbenchmark probe coverage (counted, not used to choose the policy):")
    for b in bench:
        n = int((mapped.gene == b).sum())
        print(f"  {b:<8} {n} probe(s)")
    pd.DataFrame({"policy": [AGGREGATION_PRIMARY], "sensitivity": [AGGREGATION_SENSITIVITY],
                  "ambiguous_probes_dropped": [int((m.mapping_status ==
                                                    "ambiguous_multi_symbol").sum())],
                  "prespecified_before_expression_read": [True]}).to_csv(
        out / "gpl10295_aggregation_policy.tsv", sep="\t", index=False)
    print(f"\nwrote {out / 'gpl10295_probe_map.tsv'} and the prespecified aggregation policy")


if __name__ == "__main__":
    main()
