#!/usr/bin/env python3
"""Map CITE-seq ADT antibody names to HGNC genes, keeping ambiguity explicit.

Usage:
    python3 -I adt_gene_map.py <adt_panel.tsv> <hgnc_complete_set.txt> <out_tsv>

An antibody is not a gene. Each ADT gets a mapping_status:
    exact            one HGNC gene
    isoform_specific one gene, but the epitope is isoform-restricted (CD45RA/RO); gene-level
                     RNA cannot be compared 1:1 with it
    multi_gene       the antibody binds products of >1 gene (CD8, CD16, CD32, HLA-ABC, KIR...);
                     all candidate genes are listed, none is chosen
    complex          receptor complex / rearranged locus (TCR, BCR isotype); not a
                     single-gene surface antigen
    glycan_epitope   the epitope is a carbohydrate; the listed gene is its synthesis enzyme,
                     not the antigen (same caveat as the GD2 proxy: enzyme != surface epitope)
    control          isotype control
    unmapped         no HGNC match; listed so it is fixed, never silently dropped
Only `exact` counts as gene-level protein measurability in the surfaceome overlap.
"""
import re
import sys

import pandas as pd

# Antibody target -> genes, for names the HGNC `cd` column cannot resolve on its own.
# Each entry is a curation decision; the `note` travels into the output.
OVERRIDES = {
    "CD45RA": (["PTPRC"], "isoform_specific", "CD45RA isoform of PTPRC"),
    "CD45RO": (["PTPRC"], "isoform_specific", "CD45RO isoform of PTPRC"),
    "CD45": (["PTPRC"], "exact", "pan-CD45 clone HI30"),
    "CD3": (["CD3E"], "exact", "clone UCHT1 binds CD3 epsilon"),
    "CD4": (["CD4"], "exact", ""),
    "CD8": (["CD8A", "CD8B"], "multi_gene", "CD8 antibody; alpha/beta chain not stated"),
    "CD16": (["FCGR3A", "FCGR3B"], "multi_gene", "CD16a/b not distinguished"),
    "CD32": (["FCGR2A", "FCGR2B", "FCGR2C"], "multi_gene", "CD32 a/b/c not distinguished"),
    "CD158": (["KIR2DL1", "KIR2DS1", "KIR2DS3", "KIR2DS5"], "multi_gene",
              "KIR2DL1/S1/S3/S5 family antibody"),
    "CD158b": (["KIR2DL2", "KIR2DL3", "KIR2DS2"], "multi_gene", "KIR2DL2/L3/S2"),
    "CD158e1": (["KIR3DL1"], "exact", ""),
    "CD85j": (["LILRB1"], "exact", ""),
    "CD1c": (["CD1C"], "exact", ""),
    "CD1d": (["CD1D"], "exact", ""),
    "CD11a": (["ITGAL"], "exact", ""),
    "CD11b": (["ITGAM"], "exact", ""),
    "CD11c": (["ITGAX"], "exact", ""),
    "CD49a": (["ITGA1"], "exact", ""),
    "CD49b": (["ITGA2"], "exact", ""),
    "CD49d": (["ITGA4"], "exact", ""),
    "CD49f": (["ITGA6"], "exact", ""),
    "CD62L": (["SELL"], "exact", ""),
    "CD62P": (["SELP"], "exact", ""),
    "CD79b": (["CD79B"], "exact", ""),
    "CD107a": (["LAMP1"], "exact", ""),
    "CD158e": (["KIR3DL1"], "exact", ""),
    "CD172a": (["SIRPA"], "exact", ""),
    "HLA.ABC": (["HLA-A", "HLA-B", "HLA-C"], "multi_gene", "pan class I"),
    "HLA.DR": (["HLA-DRA", "HLA-DRB1", "HLA-DRB3", "HLA-DRB4", "HLA-DRB5"], "multi_gene",
               "HLA-DR alpha/beta"),
    "HLA.E": (["HLA-E"], "exact", ""),
    "FceRIa": (["FCER1A"], "exact", ""),
    "LOX.1": (["OLR1"], "exact", "LOX-1"),
    "Podoplanin": (["PDPN"], "exact", ""),
    "integrin.b7": (["ITGB7"], "exact", ""),
    "TCR.AB": ([], "complex", "TCR alpha/beta, rearranged"),
    "TCR.Va7.2": (["TRAV1-2"], "complex", "TCR V segment, rearranged"),
    "TCR.Vd2": (["TRDV2"], "complex", "TCR V segment, rearranged"),
    "IgD": (["IGHD"], "complex", "BCR isotype"),
    "IgM": (["IGHM"], "complex", "BCR isotype"),
    "CD57": (["B3GAT1"], "glycan_epitope", "HNK-1 carbohydrate; B3GAT1 is the synthase"),
    "CD64": (["FCGR1A"], "exact", "FCGR1A; FCGR1B transcript exists but CD64 = FcgRIa"),
    "CD328": (["SIGLEC7"], "exact", ""),
    "CD352": (["SLAMF6"], "exact", ""),
    # GSE245108 (Zhang 2024) panel names, added 2026-11-25
    "C5L2": (["C5AR2"], "exact", "C5a receptor 2 (C5L2)"),
    "CD325": (["CDH2"], "exact", "N-cadherin"),
    "CD354": (["TREM1"], "exact", ""),
    "CD366": (["HAVCR2"], "exact", "TIM-3"),
    "CD45RB": (["PTPRC"], "isoform_specific", "CD45RB isoform of PTPRC"),
    "Cadherin.11": (["CDH11"], "exact", "OB-cadherin"),
    "FR.b": (["FOLR2"], "exact", "folate receptor BETA (FOLR2); NOT FOLR1, the FOLR1 benchmark"),
    "GARP": (["LRRC32"], "exact", ""),
    "GPR56": (["ADGRG1"], "exact", ""),
    "HLA.DR.DP.DQ": (["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1"],
                     "multi_gene", "pan class II"),
    "TIM.4": (["TIMD4"], "exact", ""),
    "IgG.Fc": ([], "complex", "anti-IgG Fc; binds bound immunoglobulin, not a cell gene product"),
}


def target(name: str) -> str:
    """'Hu.CD105_43A3' -> 'CD105'; 'HuMs.CD49f' -> 'CD49f'. Clone suffix after '_' dropped."""
    t = re.sub(r"^(HuMsRt|HuMs|Hu)\.", "", name)
    return t.split("_")[0] if t.startswith(("CD", "Hu")) or "_" in t else t


def main() -> None:
    panel_path, hgnc_path, out = sys.argv[1:4]
    panel = pd.read_csv(panel_path, sep="\t")
    hgnc = pd.read_csv(hgnc_path, sep="\t", dtype=str, keep_default_na=False,
                       usecols=["symbol", "status", "cd", "alias_symbol", "prev_symbol"])
    hgnc = hgnc[hgnc["status"] == "Approved"]
    approved = set(hgnc["symbol"])
    by_cd: dict[str, list[str]] = {}
    for sym, cds in zip(hgnc["symbol"], hgnc["cd"]):
        for cd in filter(None, cds.split("|")):
            by_cd.setdefault(cd.upper(), []).append(sym)

    rows = []
    for name in panel["adt_feature"]:
        if name.startswith("Isotype_"):
            rows.append((name, "", "", "control", "isotype control"))
            continue
        t = target(name)
        if t in OVERRIDES:
            genes, status, note = OVERRIDES[t]
            src = "override"
        elif t.upper() in by_cd:
            genes = by_cd[t.upper()]
            status = "exact" if len(genes) == 1 else "multi_gene"
            note, src = "", "hgnc_cd"
        elif t.upper() in approved or t in approved:
            genes, status, note, src = [t.upper()], "exact", "", "hgnc_symbol"
        else:
            genes, status, note, src = [], "unmapped", "", ""
        bad = [g for g in genes if g not in approved]
        if bad:
            raise SystemExit(f"{name}: mapped to non-approved HGNC symbols {bad}")
        rows.append((name, t, "|".join(genes), status, f"{src}; {note}".strip("; ")))

    t = pd.DataFrame(rows, columns=["adt_feature", "target", "hgnc_symbols",
                                    "mapping_status", "mapping_source_note"])
    t.to_csv(out, sep="\t", index=False)
    print(t["mapping_status"].value_counts().to_string())
    um = t[t["mapping_status"] == "unmapped"]
    if len(um):
        print("UNMAPPED:", list(um["adt_feature"]))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
