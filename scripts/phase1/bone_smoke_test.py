#!/usr/bin/env python3
"""Real-data smoke test of the Tier B bone logic, from GSE253355 Table S2 only.

    python3 -I bone_smoke_test.py <repo> <out_tsv>

WHAT THIS IS. A limited check that the Tier B evidence states behave correctly on REAL
detection fractions, using the already-staged supplementary marker table. It is NOT ingestion
of GSE253355, NOT a bone-liability call, and NOT an input to the pilot scoring dataset.

WHAT TABLE S2 IS. A cluster-marker differential-expression table: one row per (gene, cluster)
that passed the authors' marker test, with `pct.1` = the fraction of cells of that cluster in
which the gene was detected. Three consequences, all enforced below:

  1. ABSENT ROWS ARE MISSING EVIDENCE. A gene with no row for a cluster was not reported as a
     marker of it. That is not a measurement of absence: the table is thresholded by the
     authors' DE test, so non-markers are simply not listed. Such a gene is `unmeasured` here,
     never `undetected`. This is the single most important rule in this script.
  2. NO DONOR RESOLUTION. pct.1 is pooled over the cluster's cells across all donors, so no
     per-donor unit can be formed and the donor floor cannot be satisfied. Every state
     produced here is therefore coverage-limited by construction: a positive is informative,
     a negative can never clear anything.
  3. WRONG BIOLOGICAL STATE. The 12 scRNA donors are elderly (52-74) osteoarthritic femoral
     heads; osteosarcoma arises at the growing metaphysis. The direction of bias cuts AGAINST
     safety, and the growth plate is not covered at all.

Nothing here is used to tune a threshold or a benchmark outcome.
"""
import sys
from pathlib import Path

import pandas as pd

TABLE = "data/raw/GSE253355_paper/2026-11-25/mmc2.xlsx"
PCT1_DENOMINATOR = 1000   # pct.1 has <= 3 decimals, so this represents every value exactly
BONE_CLUSTERS = ["Osteoblast", "Adipo-MSC", "THY1+ MSC"]   # the bone/MSC lineages of interest


def main() -> None:
    repo = Path(sys.argv[1])
    out = Path(sys.argv[2])
    sys.path.insert(0, str(repo / "src"))
    from scoring import contract as K
    from scoring.evidence import Unit, assay_evidence, compartment_evidence
    from scoring.gate import tier_b_component

    C = K.load()
    tau = C.detection_threshold("cell")
    s2 = pd.read_excel(repo / TABLE, sheet_name="Table S2")
    clusters = [c for c in BONE_CLUSTERS if c in set(s2["cluster"])]
    missing_clusters = sorted(set(BONE_CLUSTERS) - set(clusters))
    if missing_clusters:
        print(f"NOTE: clusters absent from Table S2: {missing_clusters}")

    # the candidate universe for the smoke test: the surfaceome genes, as in the pilot
    surf = pd.read_csv(repo / "data/interim/phase0b/surfaceome_measurability_by_protein.tsv",
                       sep="\t")
    # approved HGNC symbols are the candidate identity; `table_gene` is the publication's
    # own symbol and may be deprecated (Phase 0b built this mapping).
    sym_col = "hgnc_symbol" if "hgnc_symbol" in surf.columns else surf.columns[1]
    candidates = sorted(set(surf[sym_col].dropna()))
    print(f"candidate universe: {len(candidates):,} approved symbols from {sym_col} "
          f"({len(surf):,} surfaceome proteins)")

    reported = s2[s2["cluster"].isin(clusters)]
    rows = []
    for cluster in clusters:
        sub = reported[reported["cluster"] == cluster].set_index("gene")
        for gene in candidates:
            if gene in sub.index:
                pct1 = float(sub.loc[gene, "pct.1"]) if not isinstance(
                    sub.loc[gene, "pct.1"], pd.Series) else float(sub.loc[gene, "pct.1"].iloc[0])
                # Table S2 gives a POOLED fraction, so the "unit" is the cluster, not a donor,
                # and the true cell count is not in the table. The engine needs integer counts,
                # so the published fraction is represented EXACTLY on a fixed denominator:
                # pct.1 carries at most 3 decimals (verified against the file), so
                # PCT1_DENOMINATOR = 1000 reproduces every value without rounding. An earlier
                # version used the 20-cell floor as the denominator, which quantized the
                # fraction to steps of 0.05 and silently promoted 21 observations in
                # [0.076, 0.099] to 2/20 = 0.10, i.e. above threshold. The denominator is a
                # REPRESENTATION of the published fraction, never a claim about cell counts:
                # n_cells_is_representation is recorded on every row, and because the unit is
                # pooled it can still never satisfy the donor floor.
                n_cells = PCT1_DENOMINATOR
                n_detected = round(pct1 * n_cells)
                assert abs(n_detected / n_cells - pct1) < 1e-9, (gene, cluster, pct1)
                unit = Unit(gene=gene, compartment="bone_osteoblast_lineage", source="GSE253355",
                            assay="cell", person=f"POOLED:{cluster}", n_cells=n_cells,
                            n_detected=n_detected, gene_measured=True)
                units, measured = [unit], True
            else:
                # ABSENT ROW: not reported as a marker. Missing evidence, never a zero.
                units, measured, pct1 = [], False, None
            a = assay_evidence(units, C, gene=gene, compartment="bone_osteoblast_lineage",
                               source="GSE253355", assay="cell", floor=C.pilot_min_persons)
            ce = compartment_evidence([a], C, gene=gene, compartment="bone_osteoblast_lineage",
                                      source="GSE253355", role="penalty")
            tb = tier_b_component(ce)
            rows.append(dict(gene=gene, cluster=cluster, reported_in_table=measured,
                             pct_1=pct1, above_threshold=(pct1 is not None and pct1 >= tau),
                             expression_state=a.state, compartment_state=ce.state,
                             tier_b_label=tb.label, tier_b_value=tb.value,
                             n_qualified_persons=a.n_qualified, floor=a.floor,
                             donor_resolved=False, n_cells_is_representation=True,
                             pct1_denominator=PCT1_DENOMINATOR, growth_plate_coverage="none",
                             reference_state="elderly_osteoarthritic_femoral_head",
                             tau=tau))
    df = pd.DataFrame(rows)
    out.parent.mkdir(parents=True, exist_ok=True)
    header = [
        "# Tier B bone smoke test from GSE253355 Table S2 (cluster-marker DE table) ONLY.",
        "# NOT ingestion of GSE253355, NOT a bone-liability call, NOT a pilot scoring input.",
        "# reported_in_table=False means the gene was NOT reported as a marker of that cluster:",
        "#   MISSING EVIDENCE (expression_state=unmeasured), never zero expression.",
        "# pct.1 is pooled across the cluster's cells, so no per-donor unit exists and the",
        "#   donor floor can never be met: every state here is coverage-limited by construction.",
        "#   A positive is informative; a negative can never clear any gate.",
        "# Reference state: elderly (52-74) osteoarthritic femoral head. Osteosarcoma arises at",
        "#   the growing metaphysis, so the direction of bias cuts AGAINST safety.",
        "# growth_plate_coverage=none for every row. Agreement with the pediatric atlas is NOT",
        "#   independent corroboration: the atlas consumes GSE253355 as a label reference.",
        f"# tau={tau} (decision_contract thresholds.detection_fraction.scRNA.primary)",
    ]
    with open(out, "w") as f:
        f.write("\n".join(header) + "\n")
        df.to_csv(f, sep="\t", index=False)

    print(f"wrote {out}  ({len(df):,} rows = {len(candidates):,} candidates x {len(clusters)} clusters)")
    for cluster in clusters:
        c = df[df.cluster == cluster]
        print(f"  {cluster:<12} reported {int(c.reported_in_table.sum()):>5} | "
              f"above tau {int(c.above_threshold.sum()):>5} | "
              f"unmeasured {int((~c.reported_in_table).sum()):>5}")
    print("\n  tier_b_label counts (all clusters):")
    for k, v in df.tier_b_label.value_counts().items():
        print(f"    {k:<16} {v:>6}")
    assert (df.loc[~df.reported_in_table, "expression_state"] == "unmeasured").all(), \
        "absent rows must be unmeasured, never undetected"
    assert df.tier_b_value.isna().sum() >= (~df.reported_in_table).sum(), \
        "missing evidence must be NA, never 0"
    # the published fraction and the engine's state must agree exactly: no quantization
    n_above = int(df.above_threshold.sum())
    n_penalty = int((df.tier_b_label == "penalty_present").sum())
    assert n_above == n_penalty, (
        f"pct.1 >= tau in {n_above} rows but the engine made {n_penalty} penalties: the "
        f"denominator is quantizing the published fraction")
    assert (df.loc[df.above_threshold, "expression_state"] == "above_threshold").all()
    print(f"\n  checks OK: absent rows unmeasured (not zero); missing evidence NA (not 0); "
          f"pct.1 >= tau ({n_above}) == penalty_present ({n_penalty}), no quantization")


if __name__ == "__main__":
    main()
