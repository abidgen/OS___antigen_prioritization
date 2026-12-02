#!/usr/bin/env python3
"""Extracellular topology for the 2,801 surfaceome candidates, from UniProt.

The pilot reported extracellular accessibility as UNAVAILABLE for every candidate -- recorded as
absent evidence, never scored as a biological failure. This turns it into an evidence state.

It does NOT turn it into a gate. Topology says whether a protein has an annotated extracellular
region, not whether a CAR can bind it: epitope accessibility, glycosylation, conformation and
surface density are all out of scope here. No threshold or configuration is changed.

Three distinctions are kept rather than collapsed, because each can be wrong in a different way:
  * extracellular by TOPO_DOM vs by GPI anchor. A GPI-anchored protein (ALPL is the project's
    own example) carries no transmembrane TOPO_DOM at all, so a TOPO_DOM-only rule would call
    the pipeline's own benchmark target non-extracellular.
  * EXPERIMENTAL vs INFERRED annotation. ECO:0000269/0000314 etc. are experimental; ECO:0000255
    is a sequence-model match. Most membrane topology is inferred, and saying so matters.
  * ectodomain LENGTH. A 466-residue ectodomain and a 5-residue loop are both "extracellular".

Usage:
  PYTHONPATH=src python3 -I scripts/phase1b/uniprot_topology.py \
      data/raw/uniprot/uniprot_human_reviewed_topology.tsv data/interim/phase1b
"""
import re
import sys
from pathlib import Path

import pandas as pd

# experimental evidence codes (ECO); everything else annotated is treated as inferred
EXPERIMENTAL_ECO = {"ECO:0000269", "ECO:0000314", "ECO:0000353", "ECO:0000315",
                    "ECO:0000250", "ECO:0007744"}
TOPO = re.compile(r"TOPO_DOM\s+(\d+)\.\.(\d+);\s*/note=\"([^\"]+)\"(?:;\s*/evidence=\"([^\"]*)\")?")


def parse_topo(cell: str) -> list[tuple[int, int, str, str]]:
    if not isinstance(cell, str):
        return []
    return [(int(a), int(b), note, ev or "") for a, b, note, ev in TOPO.findall(cell)]


def classify(row) -> dict:
    topo = parse_topo(row.topo)
    extra = [t for t in topo if t[2].strip().lower() == "extracellular"]
    lip = row.lipid if isinstance(row.lipid, str) else ""
    tm = isinstance(row.transmem, str) and "TRANSMEM" in row.transmem
    gpi = "GPI-anchor" in lip
    loc = row.subcell if isinstance(row.subcell, str) else ""

    ecto_len = max((b - a + 1) for a, b, _, _ in extra) if extra else None
    eco = {c for _, _, _, ev in extra for c in re.findall(r"ECO:\d{7}", ev)}
    basis = ("experimental" if eco & EXPERIMENTAL_ECO
             else "inferred_sequence_model" if eco else None)

    if extra:
        return dict(state="extracellular_domain_annotated", evidence_basis=basis,
                    max_ectodomain_residues=ecto_len, n_extracellular_domains=len(extra),
                    is_transmembrane=tm, is_gpi_anchored=gpi,
                    note="UniProt TOPO_DOM Extracellular")
    if gpi:
        return dict(state="extracellular_gpi_anchored", evidence_basis="uniprot_lipidation",
                    max_ectodomain_residues=None, n_extracellular_domains=0,
                    is_transmembrane=tm, is_gpi_anchored=True,
                    note="GPI-anchored: surface-exposed with no transmembrane TOPO_DOM")
    if tm:
        return dict(state="membrane_no_extracellular_domain_annotated", evidence_basis=None,
                    max_ectodomain_residues=None, n_extracellular_domains=0,
                    is_transmembrane=True, is_gpi_anchored=False,
                    note="transmembrane but UniProt annotates no extracellular TOPO_DOM")
    if "Secreted" in loc:
        return dict(state="secreted_not_membrane_anchored", evidence_basis=None,
                    max_ectodomain_residues=None, n_extracellular_domains=0,
                    is_transmembrane=False, is_gpi_anchored=False,
                    note="secreted: accessible but not cell-surface anchored")
    return dict(state="no_extracellular_topology_annotated", evidence_basis=None,
                max_ectodomain_residues=None, n_extracellular_domains=0,
                is_transmembrane=False, is_gpi_anchored=False, note="")


def main() -> None:
    src, out = Path(sys.argv[1]), Path(sys.argv[2])
    u = pd.read_csv(src, sep="\t").rename(columns={
        "Entry": "accession", "Gene Names (primary)": "gene",
        "Gene Names": "synonyms", "Topological domain": "topo",
        "Transmembrane": "transmem", "Intramembrane": "intramem",
        "Subcellular location [CC]": "subcell", "Protein existence": "existence",
        "Lipidation": "lipid", "Signal peptide": "signal"})
    print(f"UniProt reviewed human entries: {len(u):,}")

    dec = pd.read_csv(out / "liability_candidate_decisions.tsv", sep="\t")
    genes = dec.gene.tolist()

    by_primary = {g: r for r, g in zip(u.itertuples(), u.gene) if isinstance(g, str)}
    by_syn = {}
    for r in u.itertuples():
        if isinstance(r.synonyms, str):
            for s in r.synonyms.split():
                by_syn.setdefault(s, r)

    rows, how = [], {"primary": 0, "synonym": 0, "unmapped": 0}
    for g in genes:
        r = by_primary.get(g)
        route = "uniprot_primary_gene_name"
        if r is None:
            r = by_syn.get(g)
            route = "uniprot_gene_synonym"
        if r is None:
            how["unmapped"] += 1
            rows.append(dict(gene=g, uniprot_accession=None,
                             topology_state="unavailable_no_reviewed_uniprot_entry",
                             evidence_basis=None, max_ectodomain_residues=None,
                             n_extracellular_domains=None, is_transmembrane=None,
                             is_gpi_anchored=None, mapping_route="unmapped",
                             note="no reviewed human entry: UNAVAILABLE, not a failure"))
            continue
        how["primary" if route.endswith("primary_gene_name") else "synonym"] += 1
        c = classify(r)
        rows.append(dict(gene=g, uniprot_accession=r.accession,
                         topology_state=c.pop("state"), mapping_route=route, **c))
    t = pd.DataFrame(rows)

    print(f"mapping: primary {how['primary']} | synonym {how['synonym']} | "
          f"unmapped {how['unmapped']} (of {len(genes)})\n")
    print("== topology state over the 2,801 candidates ==")
    print(t.topology_state.value_counts().to_string())
    acc = t.topology_state.isin(["extracellular_domain_annotated",
                                 "extracellular_gpi_anchored"])
    print(f"\n  extracellular evidence present: {int(acc.sum())} of {len(t)} "
          f"({100*acc.mean():.1f}%)")
    print("\n== evidence basis, where an extracellular TOPO_DOM exists ==")
    print(t.loc[t.topology_state == "extracellular_domain_annotated",
                "evidence_basis"].value_counts(dropna=False).to_string())

    e40 = set(dec.loc[dec.decision == "eligible_for_exploratory_ranking", "gene"])
    f = t[t.gene.isin(e40)]
    print(f"\n== the {len(f)} gate survivors ==")
    print(f.topology_state.value_counts().to_string())
    small = f[(f.max_ectodomain_residues.notna()) & (f.max_ectodomain_residues < 50)]
    if len(small):
        print(f"\n  ectodomain < 50 residues ({len(small)}): "
              f"{', '.join(small.gene)} -- small ectodomains are harder CAR targets, "
              f"reported descriptively, not gated")

    bm = ["LRRC15", "CD276", "ERBB2", "FOLR1", "ALPL"]
    print("\n== the five benchmarks (ALPL is the GPI case this rule had to get right) ==")
    print(t[t.gene.isin(bm)][["gene", "uniprot_accession", "topology_state",
                              "evidence_basis", "max_ectodomain_residues",
                              "is_gpi_anchored"]].to_string(index=False))
    assert t.loc[t.gene == "ALPL", "is_gpi_anchored"].iloc[0] == True, \
        "ALPL must be recognised as GPI-anchored, not non-extracellular"

    f_out = out / "candidate_topology_evidence.tsv"
    t.to_csv(f_out, sep="\t", index=False)
    print(f"\nwrote {f_out}")
    print("\nNOTE: topology is NOT part of the gate. An annotated extracellular region is not a\n"
          "demonstration that a CAR can bind: epitope accessibility, glycosylation and surface\n"
          "density are out of scope. 'unavailable' remains absent evidence, never a failure.")


if __name__ == "__main__":
    main()
