#!/usr/bin/env python3
"""Run an independently published osteosarcoma surface-target signature through this pilot's
Tier A liability gate.

DESCRIPTIVE EXTERNAL COMPARISON. This script changes no threshold, no configuration and no
pilot result. It exists because it is the strongest available external check on the pilot's
central claim: that tumour-region enrichment is not normal-tissue safety.

Source (open access, verified via PubMed/PMC, not reanalysed here -- gene symbols only):
  Moquin-Beaudry G, Marques Da Costa ME, Khneisser P, et al. "Spatial transcriptomic atlas of
  aggressive osteosarcomas reveals shared immune landscape and targetable surface markers."
  Nat Commun 2026;17(1). PMID 42399228. PMC13470005. doi:10.1038/s41467-026-74603-x
  Data: GEO GSE293065 (26 osteosarcoma specimens, spatial transcriptomics, GPL24676).

What that study did: Lee's bivariate spatial association between "Cancer" and "Stroma" signal
densities for every cell-membrane-associated gene (UniProt KW-1003). 306 of 3,545 tested genes
were enriched in Cancer regions across all samples (one-sided Welch, BH FDR < 0.05); manual
curation gave 18 top genes; scoring against the Treehouse compendium pruned these to a nine-gene
signature. IHC was obtained for six of the nine.

Why the two results are not in conflict: "cancer-enriched versus stroma" is measured WITHIN the
tumour and is a different estimand from normal-tissue liability. That study's own normal-tissue
check is a GTEx multi-gene lookup, and it states the limitation directly: GTEx "does not include
a normal bone tissue reference." This pilot supplies the half that analysis lacked.

Run:  PYTHONPATH=src python3 -I scripts/phase1b/external_signature_comparison.py
"""
from pathlib import Path
import pandas as pd

IP = Path("data/interim/phase1b")

# Nine-gene theranostic signature, verbatim from the paper's Results.
NINE = ["FRMD6", "ANKH", "LRRC15", "PTH1R", "MXRA8", "CLMP", "MMP14", "RHBDL2", "IFITM5"]
# The 18 curated top genes it was pruned from, verbatim from the paper's Fig. 3C text.
EIGHTEEN = ["ENO1", "GPC1", "SNTA1", "FRMD6", "ANKH", "MELTF", "LRRC15", "PTH1R", "FGFR1",
            "MAGED1", "CDK16", "MXRA8", "NCAM1", "SDK2", "CLMP", "MMP14", "RHBDL2", "IFITM5"]
# The six for which that study obtained IHC-compatible antibodies.
IHC_VALIDATED = {"MMP14", "PTH1R", "MXRA8", "ANKH", "RHBDL2", "LRRC15"}


def main() -> None:
    dec = pd.read_csv(IP / "liability_candidate_decisions.tsv", sep="\t")
    g = pd.read_csv(IP / "tumor_full_feature_gene_summary.tsv", sep="\t")
    d = dec.merge(g[["gene", "median_detection_fraction", "tumor_signal", "localization"]],
                  on="gene", how="left").set_index("gene")

    rows = []
    for x in NINE:
        if x not in d.index:
            rows.append({"gene": x, "gate_decision": "not_in_surfaceome_universe",
                         "n_tierA_triggered": None, "triggering_organs": "-",
                         "malignant_detection_fraction": None, "tumor_signal": "-",
                         "paper_had_IHC": x in IHC_VALIDATED})
            continue
        r = d.loc[x]
        rows.append({"gene": x, "gate_decision": r.decision,
                     "n_tierA_triggered": int(r.n_triggering) if pd.notna(r.n_triggering) else None,
                     "triggering_organs": r.triggering_organs,
                     "malignant_detection_fraction": r.median_detection_fraction,
                     "tumor_signal": r.tumor_signal, "paper_had_IHC": x in IHC_VALIDATED})
    t = pd.DataFrame(rows)

    print("== the published nine-gene signature, through this pilot's Tier A gate ==")
    print(t.to_string(index=False), "\n")
    print("  gate outcome:", t.gate_decision.value_counts().to_dict())

    assessable = t[t.gate_decision != "not_in_surfaceome_universe"]
    n_flag = int((assessable.gate_decision == "flagged").sum())
    n_elig = int((assessable.gate_decision == "eligible_for_exploratory_ranking").sum())
    print(f"  of {len(assessable)} assessable: {n_flag} flagged, {n_elig} eligible")

    # These are the load-bearing facts. If any changes, the comparison must be re-read.
    assert n_flag == 6 and n_elig == 1, (n_flag, n_elig)
    assert assessable.loc[assessable.gene == "LRRC15", "gate_decision"].iloc[0] \
        == "eligible_for_exploratory_ranking"
    assert int(d.loc["ANKH", "n_triggering"]) == 24, "ANKH no longer triggers every compartment"

    inu = [x for x in EIGHTEEN if x in d.index]
    print(f"\n== the broader 18 curated genes: {len(inu)} of 18 are in this pilot's universe ==")
    print(" ", d.loc[inu, "decision"].value_counts().to_dict())

    hi = assessable[assessable.malignant_detection_fraction >= 0.10]
    print(f"""
== what this shows ==
  {len(hi)} of their signature genes CLEAR this pilot's tumour detection floor (>= 0.10) and are
  flagged anyway. They are not missed by the tumour axis; they are removed by the liability gate.
  So the pilot's empty exploratory set is not a failure to find candidates: it is the rejection
  of candidates that a liability-blind analysis nominates. The one gene of theirs that survives
  the gate, LRRC15 (0 of 24 compartments), is independently this pilot's single near-miss and
  the one with existing preclinical CAR-T work -- convergence across two cohorts, two modalities
  and two methods.

== what this does NOT show ==
  Nothing here establishes that those six genes are unsafe in patients, or that LRRC15 is safe.
  A Tier A flag is a measured normal-tissue expression signal above threshold, not a clinical
  claim. Their estimand (cancer-region vs stromal-region enrichment within the tumour) and this
  pilot's (normal-tissue compartment liability) answer different questions on different material,
  and the comparison is descriptive. Gene symbols only were taken from the publication; none of
  its data was ingested or reanalysed.""")

    out = IP / "external_signature_comparison.tsv"
    t.to_csv(out, sep="\t", index=False)
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
