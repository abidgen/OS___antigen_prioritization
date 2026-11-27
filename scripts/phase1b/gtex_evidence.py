#!/usr/bin/env python3
"""Phase 1b Step 9: GTEx v10 organ-level (bulk) liability evidence for every candidate.

    python3 -I gtex_evidence.py <repo> <out_dir>

Outputs:
  gtex_tissue_evidence.tsv   per (gene, tissue): published median TPM, donors, clears-capable
  gtex_organ_evidence.tsv    per (gene, organ): the contract's organ_state + triggers
  gtex_sensitivity.tsv       organ states at every prespecified threshold (1.0, 0.5, 5.0)

Reminders carried into the outputs: TPM is relative, GTEx has no donor under 20, GTEx tissue
is postmortem with gene-dependent effects, and bone/marrow have no GTEx tissue at all.
"""
import sys
from pathlib import Path

import pandas as pd


def main() -> None:
    repo = Path(sys.argv[1]).resolve()
    out = Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(repo / "src"))
    from scoring import contract as K
    from scoring.ingest_gtex import donor_counts, organ_states, read_median_tpm

    C = K.load()
    cand = pd.read_csv(repo / "data/interim/phase1b/candidate_universe.tsv", sep="\t",
                       comment="#")
    genes = sorted(cand.loc[cand.candidate.astype(str).isin(["True", "true"]), "gene"])
    print(f"candidates: {len(genes):,}")

    med, meta = read_median_tpm(repo, C, genes=genes)
    dc = donor_counts(repo, C).set_index("SMTSD")
    print(f"median TPM matrix: {med.shape[0]:,} genes x {med.shape[1]} liability tissues")
    print(f"candidates ABSENT from the GTEx gene model: {len(genes) - med.shape[0]:,}"
          f"  (unmeasured, never zero)")
    if len(meta["symbol_collisions"]):
        print(f"symbols with >1 Ensembl row (highest-median row kept): "
              f"{meta['symbol_collisions'].Description.nunique()}")

    # ---- tissue level ------------------------------------------------------------------
    tissue_cfg = {t["smtsd"]: (organ, t) for organ, spec in C.organ_bulk.items()
                  for t in spec["tissues"]}
    rows = []
    for gene in genes:
        present = gene in med.index
        for smtsd, (organ, t) in tissue_cfg.items():
            v = float(med.loc[gene, smtsd]) if present else None
            rows.append(dict(gene=gene, organ=organ, tissue=smtsd, median_tpm=v,
                             donors=int(dc.loc[smtsd, "donors"]),
                             samples=int(dc.loc[smtsd, "samples"]),
                             clears_capable=bool(t["clears"]),
                             above_threshold=(v is not None and v >= C.bulk_expressed_tpm),
                             in_gtex_gene_model=present,
                             ensembl_gene_id=meta["gene_id"].get(gene, "")))
    tis = pd.DataFrame(rows)
    tis.to_csv(out / "gtex_tissue_evidence.tsv", sep="\t", index=False)
    print(f"tissue-level rows: {len(tis):,} -> gtex_tissue_evidence.tsv")

    # ---- organ level, through the engine ------------------------------------------------
    ev = organ_states(repo, C, genes)
    orows = []
    for gene, per_organ in ev.organ_states.items():
        for organ, ob in per_organ.items():
            orows.append(dict(gene=gene, organ=organ, organ_state=ob.state,
                              threshold_tpm=ob.threshold,
                              triggering_tissues=";".join(ob.triggering_tissues),
                              n_tissues=len(ob.tissues),
                              max_median_tpm=max((t[1] for t in ob.tissues
                                                  if t[1] is not None), default=None),
                              bulk_age_mismatch=True,       # no GTEx donor is under 20
                              bulk_postmortem=True,         # gene-dependent direction of bias
                              tpm_is_relative=True))
    org = pd.DataFrame(orows)
    org.to_csv(out / "gtex_organ_evidence.tsv", sep="\t", index=False)
    print(f"organ-level rows: {len(org):,} -> gtex_organ_evidence.tsv")
    print("\norgan_state counts:")
    print(org.pivot_table(index="organ", columns="organ_state", values="gene",
                          aggfunc="count", fill_value=0).to_string())

    # ---- prespecified threshold sensitivity --------------------------------------------
    srows = []
    for tau in [C.bulk_expressed_tpm] + C.bulk_sensitivity_grid:
        e = organ_states(repo, C, genes, threshold=tau)
        for gene, per_organ in e.organ_states.items():
            for organ, ob in per_organ.items():
                srows.append(dict(gene=gene, organ=organ, threshold_tpm=tau,
                                  organ_state=ob.state))
    sens = pd.DataFrame(srows)
    sens.to_csv(out / "gtex_sensitivity.tsv", sep="\t", index=False)
    print(f"\nsensitivity rows: {len(sens):,} -> gtex_sensitivity.tsv")
    print(sens.pivot_table(index="threshold_tpm", columns="organ_state", values="gene",
                           aggfunc="count", fill_value=0).to_string())


if __name__ == "__main__":
    main()
