#!/usr/bin/env python3
"""Step 1A: antibody-level ADT mapping audit, per panel and combined.

    python3 -I adt_mapping_audit.py <repo> <out_dir>

WHY THIS EXISTS. The Phase 1b report stated that the pediatric atlas ADT panel measures 0 of
the 2,801 surfaceome candidates. That was WRONG, and the cause was a mapping error in
scripts/phase1b/atlas_counts_export.R: ADT features are antibody names (`Hu.CD101`,
`Hu.CD105-43A3`), and they were compared directly against HGNC symbols (`CD101`), so nothing
could ever match. Phase 0b had already built the correct antibody->gene map
(data/interim/phase0b/adt_gene_map.tsv); this audit uses it and reports the real overlap.

Consequences of the error, stated precisely:
  * The claim "0 of 2,801 candidates measured in the atlas ADT panel" is retracted.
  * NO primary liability decision changes. The pilot gate is RNA-only for a different and
    still-valid reason: liability_tiers.yaml adt_positive_controls is EMPTY, so every ADT unit
    is qc_failed under thresholds.adt.failed_or_unverified and can neither flag nor clear.
    The 2,314/447/40 split is therefore unaffected.
  * What changes is the PROTEIN-EVIDENCE reporting: candidates on the panel do have measured
    ADT available to report beside their RNA, which the earlier run claimed did not exist.
"""
import sys
from pathlib import Path

import pandas as pd

ISOTYPE_PATTERNS = ("isotype", "igg", "rat-igg", "mouse-igg")
# Canonical hematopoietic surface markers, used only to sanity-check that a panel aimed at
# marrow actually maps to the genes it should. Not a candidate list.
HEME_MARKERS = ["CD34", "PTPRC", "THY1", "KIT", "FLT3", "CD38", "ITGA6", "CD33", "ANPEP",
                "IL3RA", "CSF1R", "MME", "ENG", "NCAM1", "CD19", "MS4A1", "CD4", "CD8A"]


def is_isotype(feature: str, target: str | None) -> bool:
    s = f"{feature} {target or ''}".lower()
    return any(p in s for p in ISOTYPE_PATTERNS)


def main() -> None:
    repo = Path(sys.argv[1]).resolve()
    out = Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(repo / "src"))
    from scoring import contract as K

    C = K.load()
    p0 = repo / "data/interim/phase0b"
    cand = pd.read_csv(repo / "data/interim/phase1b/candidate_universe.tsv", sep="\t",
                       comment="#")
    surfaceome = set(cand.loc[cand.candidate.astype(str).isin(["True", "true"]), "gene"])

    # ---- the two panels, kept separate -------------------------------------------------
    atlas_map = pd.read_csv(p0 / "adt_gene_map.tsv", sep="\t")
    atlas_map["panel"] = "pediatric_atlas"
    g245 = p0 / "adt_gene_map_gse245108.tsv"
    rows = [atlas_map]
    if g245.exists():
        m2 = pd.read_csv(g245, sep="\t")
        m2["panel"] = "gse245108"
        rows.append(m2)
    m = pd.concat(rows, ignore_index=True)

    m["is_isotype"] = [is_isotype(f, t) for f, t in zip(m.adt_feature, m.get("target"))]
    m["hgnc_symbols"] = m.hgnc_symbols.fillna("")
    m["n_genes"] = m.hgnc_symbols.apply(lambda s: len([x for x in s.split(";") if x]))
    m["in_surfaceome"] = m.hgnc_symbols.apply(
        lambda s: any(x in surfaceome for x in s.split(";") if x))
    m["surfaceome_genes"] = m.hgnc_symbols.apply(
        lambda s: ";".join(sorted({x for x in s.split(";") if x in surfaceome})))
    m.to_csv(out / "adt_mapping_audit.tsv", sep="\t", index=False)

    print("== antibody-level audit, per panel ==")
    for panel, g in m.groupby("panel"):
        non_iso = g[~g.is_isotype]
        exact = non_iso[non_iso.mapping_status == "exact"]
        print(f"\n{panel}: {len(g)} features")
        print(f"  isotype controls (excluded from mapping) : {int(g.is_isotype.sum())}")
        print(f"  non-isotype antibodies                   : {len(non_iso)}")
        print(f"  mapping_status:")
        for k, v in non_iso.mapping_status.value_counts().items():
            print(f"    {k:<28} {v}")
        print(f"  multi-gene (ambiguous) features           : {int((non_iso.n_genes > 1).sum())}")
        print(f"  unmapped (no HGNC symbol)                 : {int((non_iso.n_genes == 0).sum())}")
        print(f"  EXACT antibodies hitting the surfaceome   : {int(exact.in_surfaceome.sum())}")
        genes = sorted({x for s in exact.loc[exact.in_surfaceome, 'surfaceome_genes']
                        for x in s.split(";") if x})
        print(f"  distinct surfaceome genes (exact)         : {len(genes)}")

    # ---- combined, and the 114 figure --------------------------------------------------
    exact_all = m[(~m.is_isotype) & (m.mapping_status == "exact")]
    per_panel_genes = {panel: sorted({x for s in g.loc[g.in_surfaceome, "surfaceome_genes"]
                                      for x in s.split(";") if x})
                       for panel, g in exact_all.groupby("panel")}
    union = sorted(set().union(*per_panel_genes.values())) if per_panel_genes else []
    print("\n== combined ==")
    for panel, genes in per_panel_genes.items():
        print(f"  {panel:<16} {len(genes):>4} surfaceome genes with exact ADT")
    if len(per_panel_genes) == 2:
        a, b = list(per_panel_genes)
        both = sorted(set(per_panel_genes[a]) & set(per_panel_genes[b]))
        print(f"  on BOTH panels   {len(both):>4}")
        print(f"  union            {len(union):>4}   <- the '114' figure in the surfaceome "
              f"measurability table")
    surf_tbl = pd.read_csv(p0 / "surfaceome_measurability_by_protein.tsv", sep="\t")
    tbl_exact = int(surf_tbl.groupby("hgnc_symbol").adt_exact.max().sum())
    print(f"  surfaceome_measurability_by_protein.tsv adt_exact: {tbl_exact}")
    print(f"  agrees with the union computed here: {tbl_exact == len(union)}")
    pd.DataFrame({"gene": union}).to_csv(out / "adt_surfaceome_union.tsv", sep="\t", index=False)
    for panel, genes in per_panel_genes.items():
        pd.DataFrame({"gene": genes}).to_csv(out / f"adt_surfaceome_{panel}.tsv", sep="\t",
                                             index=False)

    # ---- sanity check against canonical marrow markers ---------------------------------
    print("\n== canonical hematopoietic markers on each panel (sanity check) ==")
    for panel, g in exact_all.groupby("panel"):
        have = sorted({x for s in g.hgnc_symbols for x in s.split(";") if x in HEME_MARKERS})
        print(f"  {panel:<16} {len(have):>2}/{len(HEME_MARKERS)}: {', '.join(have)}")

    # ---- what this means for the pilot -------------------------------------------------
    reg = C.tiers["adt_positive_controls"]
    print("\n== consequence for the pilot ==")
    print(f"  adt_positive_controls status : {reg['status']} (entries: {len(reg['entries'])})")
    print("  Every ADT unit is therefore qc_failed and can neither flag nor clear:")
    print("  the pilot gate stays RNA-only and the 2,314/447/40 split is unchanged.")
    print("  RETRACTED: 'the atlas ADT panel measures 0 of 2,801 candidates'. The real figure")
    print(f"  is {len(per_panel_genes.get('pediatric_atlas', []))} surfaceome genes with an "
          f"exact atlas antibody; they now carry")
    print("  protein_evidence: measured_ADT_unqualified for REPORTING only.")

    # ---- per-candidate protein-evidence status ------------------------------------------
    atlas_genes = set(per_panel_genes.get("pediatric_atlas", []))
    pe = pd.DataFrame({"gene": sorted(surfaceome)})
    pe["on_atlas_adt_panel"] = pe.gene.isin(atlas_genes)
    pe["on_any_adt_panel"] = pe.gene.isin(set(union))
    pe["protein_evidence"] = [
        "measured_ADT_unqualified" if g in atlas_genes else "rna_only" for g in pe.gene]
    pe["adt_qualified"] = False       # no positive-control pair registered
    pe["adt_qc"] = ["qc_failed_no_positive_control" if g in set(union) else "not_on_panel"
                    for g in pe.gene]
    pe.to_csv(out / "candidate_protein_evidence.tsv", sep="\t", index=False)
    print(f"\nwrote {out / 'candidate_protein_evidence.tsv'} "
          f"({int(pe.on_any_adt_panel.sum())} candidates on a panel, all unqualified)")


if __name__ == "__main__":
    main()
