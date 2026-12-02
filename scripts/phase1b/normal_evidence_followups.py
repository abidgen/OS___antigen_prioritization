#!/usr/bin/env python3
"""Steps 1B-1D: targeted follow-ups on the normal-tissue liability evidence.

    python3 -I normal_evidence_followups.py <repo> <out_dir>

1B  mutually exclusive contribution of the two evidence layers (GTEx bulk vs cell type), with
    a cross-tabulation that separates below-threshold from inadequate and unmeasured.
1C  single-unit-positive sensitivity: how many flags rest on one qualified donor unit, and what
    EXPLORATORY 2- and 3-unit requirements would do to all three gate states.
1D  a compact evidence table for the 40 liability-eligible candidates.

None of these modifies the approved primary rule (one qualified positive unit flags) or any
primary decision. The 2- and 3-unit variants are reported as sensitivity only.
"""
import sys
from pathlib import Path

import pandas as pd


def main() -> None:
    repo = Path(sys.argv[1]).resolve()
    out = Path(sys.argv[2])
    sys.path.insert(0, str(repo / "src"))
    from scoring import contract as K
    from scoring.contract import ELIGIBLE, FLAGGED, INSUFFICIENT_EVIDENCE

    C = K.load()
    dec = pd.read_csv(out / "liability_candidate_decisions.tsv", sep="\t")
    ev = pd.read_parquet(out / "integrated_evidence_table.parquet")
    cand = pd.read_csv(out / "candidate_universe.tsv", sep="\t", comment="#")
    cand = cand[cand.candidate.astype(str).isin(["True", "true"])]
    genes = sorted(cand.gene)

    cell = ev[ev.level == "compartment"]
    bulk = ev[(ev.level == "organ_bulk") & (~ev.key.isin(C.no_bulk_organs))]

    # ================================================================ 1B layer contribution
    cell_pos = set(cell.loc[cell.state == "positive", "gene"])
    bulk_pos = set(bulk.loc[bulk.state == "above_threshold", "gene"])
    g = set(genes)
    layers = pd.DataFrame([
        dict(layer="bulk_only_positive", n=len(bulk_pos - cell_pos)),
        dict(layer="cell_type_only_positive", n=len(cell_pos - bulk_pos)),
        dict(layer="both_layers_positive", n=len(cell_pos & bulk_pos)),
        dict(layer="neither_layer_positive", n=len(g - cell_pos - bulk_pos)),
    ])
    layers["pct_of_denominator"] = (layers.n / len(g) * 100).round(2)
    layers["denominator"] = len(g)
    assert layers.n.sum() == len(g), "layer categories must be mutually exclusive and exhaustive"
    layers.to_csv(out / "layer_contribution.tsv", sep="\t", index=False)

    def worst_cell(sub):
        s = set(sub.state)
        if "positive" in s:
            return "positive"
        if "negative_adequate" in s:
            return "below_threshold_adequate"
        if "negative_inadequate" in s:
            return "below_threshold_inadequate"
        return "unmeasured_or_no_units"

    def worst_bulk(sub):
        s = set(sub.state)
        if "above_threshold" in s:
            return "positive"
        if "below_threshold_adequate" in s:
            return "below_threshold_adequate"
        if "below_threshold_inadequate" in s:
            return "below_threshold_inadequate"
        return "unmeasured"

    # per gene, the strongest statement each layer makes about it
    cell_state = cell.groupby("gene").apply(worst_cell, include_groups=False)
    bulk_state = bulk.groupby("gene").apply(worst_bulk, include_groups=False)
    ct = pd.crosstab(cell_state.reindex(genes).fillna("unmeasured_or_no_units"),
                     bulk_state.reindex(genes).fillna("unmeasured"),
                     rownames=["cell_type_layer"], colnames=["gtex_bulk_layer"])
    ct.to_csv(out / "layer_crosstab.tsv", sep="\t")

    gtex_only_screen = bulk_pos
    added_by_cell = cell_pos - bulk_pos
    print("== 1B: contribution of the two normal-evidence layers ==")
    print(layers.to_string(index=False))
    print("\ncross-tabulation (strongest statement per layer per gene):")
    print(ct.to_string())
    print(f"\nA GTEx-only screen would flag {len(gtex_only_screen):,} candidates.")
    print(f"Cell-type analysis adds {len(added_by_cell):,} further flagged candidates "
          f"({len(added_by_cell) / len(g) * 100:.1f}% of the denominator) that bulk alone misses.")
    print("Absence of a flag is NOT evidence of clinical safety: it means no assayed "
          "compartment\nreached threshold, under RNA evidence, project-specific thresholds and "
          "the coverage recorded\nalongside each decision.")

    # ================================================================ 1C single-unit positives
    assay = pd.read_csv(out / "census_assay_evidence.tsv", sep="\t")
    marrow = pd.read_csv(out / "marrow_compartment_evidence.tsv", sep="\t")
    mar_pos = marrow[marrow.state == "positive"][
        ["gene", "compartment", "n_positive_units", "role", "tier"]]
    cen_pos = assay[assay.state == "above_threshold"][
        ["gene", "compartment", "n_positive_units"]]
    cen_pos = cen_pos.merge(
        pd.DataFrame([{"compartment": c["id"], "role": c["role"], "tier": c["tier"]}
                      for c in C.compartments]), on="compartment", how="left")
    pos = pd.concat([cen_pos, mar_pos], ignore_index=True)
    pos_a = pos[pos.tier == "A"]
    # A gene x compartment can carry TWO positive assay rows (scRNA and snRNA, where both are
    # accepted), so three different counts are possible and they are NOT interchangeable:
    #   assay-level      one row per (gene, compartment, assay)            double-counts
    #   any-assay        >= 1 positive assay rests on a single unit        the looser reading,
    #                    which is what integrated_evidence_table records   = 3,263
    #   strict (PRIMARY) NO positive assay has more than one unit          = the real
    #                    i.e. the flag genuinely rests on one donor        "one-donor flag"
    # The strict definition is used below; the others are printed so the figures reconcile.
    collapsed = pos_a.groupby(["gene", "compartment"], as_index=False).agg(
        max_units=("n_positive_units", "max"), min_units=("n_positive_units", "min"),
        n_assay_rows=("n_positive_units", "size"))
    collapsed = collapsed.merge(
        pd.DataFrame([{"compartment": c["id"], "role": c["role"]} for c in C.compartments]),
        on="compartment", how="left")
    single = collapsed[collapsed.max_units == 1]
    any_assay_single = collapsed[collapsed.min_units == 1]
    collapsed.to_csv(out / "single_unit_positives.tsv", sep="\t", index=False)
    print("\n== 1C: single-unit-positive sensitivity ==")
    print(f"Tier A assay-level positive rows                 : {len(pos_a):,}")
    print(f"Tier A (gene x compartment) positives            : {len(collapsed):,}")
    print(f"  STRICT single-unit (no assay above one unit)   : {len(single):,}   <- primary")
    print(f"  any-assay single-unit (looser; the 3,263 figure): {len(any_assay_single):,}")
    print(f"  unique genes affected (strict)                 : {single.gene.nunique():,}")
    print("\nper compartment:")
    print(single.groupby("compartment").gene.nunique().sort_values(ascending=False).to_string())

    multi = collapsed[collapsed.max_units >= 2]
    only_single = set(single.gene) - set(multi.gene)
    print(f"\ngenes whose ONLY Tier A positive evidence is single-unit : {len(only_single):,}")
    print(f"genes with additional multi-donor positive evidence       : "
          f"{len(set(single.gene) & set(multi.gene)):,}")
    print(f"  of the single-only genes, also GTEx-positive            : "
          f"{len(only_single & bulk_pos):,}")
    print(f"  of the single-only genes, NOT GTEx-positive             : "
          f"{len(only_single - bulk_pos):,}   <- flags that rest on one donor alone")

    # exploratory: require 2 or 3 positive units for a compartment positive
    sens_rows = []
    dec_idx = dec.set_index("gene")
    for min_units in (1, 2, 3):
        strong = collapsed[collapsed.max_units >= min_units]
        flagged = set(strong.gene)
        # a gene that loses every positive falls back to its other evidence: it becomes
        # eligible only if nothing blocks it, else insufficient_evidence
        new_dec = {}
        for gene in genes:
            if gene in flagged:
                new_dec[gene] = FLAGGED
                continue
            row = dec_idx.loc[gene]
            blocked = bool(str(row.blocking_compartments) != "nan" and
                           str(row.blocking_compartments)) or \
                bool(str(row.blocking_organs) != "nan" and str(row.blocking_organs))
            bulk_flag = gene in bulk_pos
            new_dec[gene] = FLAGGED if bulk_flag else (
                INSUFFICIENT_EVIDENCE if blocked else ELIGIBLE)
        s = pd.Series(new_dec).value_counts()
        sens_rows.append(dict(min_positive_units=min_units,
                              flagged=int(s.get(FLAGGED, 0)),
                              insufficient_evidence=int(s.get(INSUFFICIENT_EVIDENCE, 0)),
                              eligible=int(s.get(ELIGIBLE, 0)),
                              approved_rule=(min_units == 1)))
    sens = pd.DataFrame(sens_rows)
    sens.to_csv(out / "single_unit_sensitivity.tsv", sep="\t", index=False)
    print("\nEXPLORATORY minimum-positive-unit requirement (all three gate states):")
    print(sens.to_string(index=False))
    print("The approved rule remains ONE qualified positive unit; the 2- and 3-unit rows are "
          "sensitivity\nonly and do not modify any primary decision.")

    # ================================================================ 1D eligible-gene table
    eligible = dec[dec.decision == ELIGIBLE].gene.tolist()
    surf = pd.read_csv(repo / "data/interim/phase0b/surfaceome_measurability_by_protein.tsv",
                       sep="\t")
    tis = pd.read_csv(out / "gtex_tissue_evidence.tsv", sep="\t")
    pe = pd.read_csv(out / "candidate_protein_evidence.tsv", sep="\t").set_index("gene")
    hsc = pd.read_csv(out / "marrow_hsc_decisions.tsv", sep="\t").set_index("gene")
    maxf = (assay.groupby("gene").max_detection_fraction.max()
            .combine_first(marrow.groupby("gene").max_detection_fraction.max()))
    gtex_max = tis[tis.gene.isin(eligible)].groupby("gene").median_tpm.max()
    cu = cand.set_index("gene")
    rows = []
    for gene in eligible:
        sp = surf[surf.hgnc_symbol == gene]
        cells = cell[cell.gene == gene]
        req = cells[cells.role == "required"]
        sup = cells[cells.role == "supporting"]
        tb = marrow[(marrow.gene == gene) & (marrow.tier == "B")]
        rows.append(dict(
            gene=gene, ensembl_gene_id=cu.loc[gene, "ensembl_gene_id"],
            uniprot=";".join(sorted(set(sp.uniprot))) if len(sp) else "",
            n_surfaceome_proteins=len(sp),
            protein_functional_category="unavailable_not_annotated_in_this_pilot",
            topology="unavailable_uniprot_topology_not_yet_ingested",
            extracellular_domain="unavailable_uniprot_topology_not_yet_ingested",
            max_gtex_tissue_median_tpm=round(float(gtex_max.get(gene, float("nan"))), 4),
            max_qualified_normal_detection_fraction=round(float(maxf.get(gene, float("nan"))), 4)
            if pd.notna(maxf.get(gene)) else None,
            hsc_decision=hsc.loc[gene, "hsc_decision"] if gene in hsc.index else None,
            hsc_status="provisional_pilot_hsc_bound",
            hsc_qualified_donors=int(hsc.loc[gene, "n_qualified_persons"])
            if gene in hsc.index else None,
            required_compartments_negative_adequate=int(
                (req.state == "negative_adequate").sum()),
            required_compartments_total=int(len(req)),
            supporting_compartments_reported=int(len(sup)),
            supporting_shortfalls=int((sup.state != "negative_adequate").sum()),
            tier_b_bone_MSC=(tb.tier_b_label.iloc[0] if len(tb) else "not_assessed"),
            tier_b_osteoblast="not_assessed_no_accepted_assay",
            growth_plate_coverage="none",
            protein_evidence=pe.loc[gene, "protein_evidence"] if gene in pe.index else "rna_only",
            on_any_adt_panel=bool(pe.loc[gene, "on_any_adt_panel"]) if gene in pe.index else False,
            adt_qualified=False,
            adt_qc=pe.loc[gene, "adt_qc"] if gene in pe.index else "not_on_panel",
            in_census_extract=bool(cu.loc[gene, "in_census_extract"]),
            benchmark=bool(cu.loc[gene, "benchmark"]),
        ))
    el = pd.DataFrame(rows).sort_values("gene")
    el.to_csv(out / "eligible40_evidence.tsv", sep="\t", index=False)
    print(f"\n== 1D: compact evidence table for the {len(el)} liability-eligible candidates ==")
    print(el[["gene", "max_gtex_tissue_median_tpm", "max_qualified_normal_detection_fraction",
              "hsc_qualified_donors", "required_compartments_negative_adequate",
              "required_compartments_total", "protein_evidence"]].to_string(index=False))
    print("\nTopology and functional category are reported as UNAVAILABLE: UniProt topology is "
          "not\ningested in this pilot. They are not invented. No therapeutic ranking is "
          "implied by this table.")


if __name__ == "__main__":
    main()
