#!/usr/bin/env python3
"""Evaluate the approved two-source hsc.production rule, and report how the 40 move.

The pilot ran hsc.pilot: one source (pediatric atlas), floor 9, every decision
`cleared_provisional`. That was the approved staged bound, not a defect. This script exercises
hsc.production for the first time: both sources, floor 5 per source, using the already-written
and already-tested `production_decision()` and the unmodified contract tables.

Prerequisite, and the order matters: the cross-study label mapping was fixed in writing in
docs/hsc_label_mapping.md BEFORE the GSE245108 expression was read.

NOTHING here changes a threshold, a configuration, or a published pilot result. The set of 40
can only shrink or stay the same: the production table never upgrades a non-clearing combination.

Usage:
  PYTHONPATH=src python3 -I scripts/phase1b/hsc_production_decision.py data/interim/phase1b
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from scoring import contract as K                                    # noqa: E402
from scoring.evidence import Unit, assay_evidence, compartment_evidence   # noqa: E402
from scoring.hsc import production_decision                          # noqa: E402

FLOOR_PER_SOURCE = 5          # config/decision_contract.yaml hsc.production.floor_per_source
COMP = "marrow_HSC"


def source_states(C, ev: pd.DataFrame, source: str, genes: list[str], measured: set) -> dict:
    out = {}
    for gene in genes:
        g = ev[ev.gene == gene]
        units = [Unit(gene=gene, compartment=COMP, source=source, assay="cite_seq_rna",
                      person=r.donor, n_cells=int(r.n_cells), n_detected=int(r.n_detected),
                      gene_measured=gene in measured)
                 for r in g.itertuples()]
        if not units:
            # no row AND not in the feature space -> unmeasured, never an implied zero
            units = [Unit(gene=gene, compartment=COMP, source=source, assay="cite_seq_rna",
                          person="NA", n_cells=0, n_detected=0, gene_measured=gene in measured)]
        a = assay_evidence(units, C, gene=gene, compartment=COMP, source=source,
                           assay="cite_seq_rna", floor=FLOOR_PER_SOURCE)
        ce = compartment_evidence([a], C, gene=gene, compartment=COMP, source=source)
        out[gene] = (ce.state, a.n_qualified, a.max_detection_fraction)
    return out


def main() -> None:
    ip = Path(sys.argv[1] if len(sys.argv) > 1 else "data/interim/phase1b")
    C = K.load()
    spec = C.hsc["production"]
    assert spec["floor_per_source"] == FLOOR_PER_SOURCE
    assert spec["sources"] == ["pediatric_atlas", "gse245108"], spec["sources"]

    dec = pd.read_csv(ip / "liability_candidate_decisions.tsv", sep="\t")
    genes = dec.gene.tolist()

    atlas = pd.read_csv(ip / "marrow_donor_evidence.tsv", sep="\t")
    atlas = atlas[(atlas.compartment == COMP) & (atlas.source == "pediatric_atlas")]
    zh = pd.read_csv(ip / "marrow_donor_evidence_gse245108.tsv", sep="\t")
    zh = zh[zh.compartment == COMP]

    m_atlas, m_zh = set(atlas.gene), set(zh.gene)
    print(f"candidates measured -- atlas {len(m_atlas & set(genes))} | "
          f"gse245108 {len(m_zh & set(genes))} | both {len(m_atlas & m_zh & set(genes))}")
    print(f"donors -- atlas {atlas.donor.nunique()} | gse245108 {zh.donor.nunique()} "
          f"(floor {FLOOR_PER_SOURCE} per source)\n")

    sa = source_states(C, atlas, "pediatric_atlas", genes, m_atlas)
    sz = source_states(C, zh, "gse245108", genes, m_zh)

    rows = []
    for gene in genes:
        a_state, a_n, a_max = sa[gene]
        z_state, z_n, z_max = sz[gene]
        d = production_decision(C, gene=gene, atlas_state=a_state, gse245108_state=z_state)
        rows.append(dict(gene=gene, atlas_state=a_state, gse245108_state=z_state,
                         production_hsc_decision=d.decision, floor_applied=d.floor_applied,
                         atlas_qualified_donors=a_n, gse245108_qualified_donors=z_n,
                         atlas_max_detection_fraction=a_max,
                         gse245108_max_detection_fraction=z_max))
    t = pd.DataFrame(rows)

    print("== source-state cross-tabulation over all 2,801 candidates ==")
    print(pd.crosstab(t.atlas_state, t.gse245108_state).to_string(), "\n")
    print("== production HSC decision, all candidates ==")
    print(t.production_hsc_decision.value_counts().to_string(), "\n")

    e40 = set(dec.loc[dec.decision == "eligible_for_exploratory_ranking", "gene"])
    f = t[t.gene.isin(e40)].copy()
    print(f"== the {len(f)} gate survivors: pilot `cleared_provisional` -> production ==")
    print(f.production_hsc_decision.value_counts().to_string())
    moved = f[f.production_hsc_decision != "cleared"]
    print(f"\n  no longer cleared: {len(moved)} of {len(f)}")
    if len(moved):
        print(moved[["gene", "atlas_state", "gse245108_state", "production_hsc_decision",
                     "gse245108_max_detection_fraction"]].to_string(index=False))

    # the set may only shrink: assert the rule was not applied in a way that upgrades anything
    assert not (t.production_hsc_decision == "cleared_provisional").any(), \
        "production must not emit the pilot's provisional state"

    out = ip / "hsc_production_decision.tsv"
    t.to_csv(out, sep="\t", index=False)
    print(f"\nwrote {out}")
    print("\nNOTE: a two-source `cleared` outcome is NOT age-matched clearance. Every GSE245108\n"
          "donor is 21-34; the pediatric coverage still rests on the atlas alone\n"
          "(docs/hsc_label_mapping.md).")


if __name__ == "__main__":
    main()
