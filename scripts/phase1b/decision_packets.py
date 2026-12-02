#!/usr/bin/env python
"""Per-candidate decision packets for the six externally published targets this gate excludes.

The deliverables list calls for "per-candidate decision packets for the top candidates."
The pilot's exploratory set is empty, so there are no top candidates to write up, and a
packet per candidate would be a packet about nothing.

The externally published signature supplies the subjects instead. Moquin-Beaudry et al.
(Nat Commun 2026, doi:10.1038/s41467-026-74603-x, GSE293065) nominated nine osteosarcoma
surface targets from spatial transcriptomics. Six of the seven assessable genes are flagged
by this project's Tier A gate, and all six clear this project's own tumour floor -- so they
are removed by the liability gate, not missed by the tumour axis. Those six are the packets
that carry content: each is a target someone proposed, with the normal-tissue evidence that
argues against it, laid out so a reader can disagree with any single line.

This is a methodological demonstration, NOT a claim that the published targets are unsafe.
A flag is a statement about RNA in a normal compartment at a chosen threshold. It is not a
toxicity prediction, and this project has no wet-lab validation of any kind.

Reads committed pilot outputs only. Changes no threshold, config or published result.
Writes results/decision_packets/<GENE>.md plus an index.
"""
import sys
from pathlib import Path

import pandas as pd

P = Path("data/interim/phase1b")
OUT = Path("results/decision_packets")

# the six flagged genes from the published nine, ordered by tumour detection descending
GENES = ["MXRA8", "MMP14", "PTH1R", "ANKH", "CLMP", "RHBDL2"]
PAPER = ("Moquin-Beaudry et al., *Nat Commun* 2026, "
         "[doi:10.1038/s41467-026-74603-x](https://doi.org/10.1038/s41467-026-74603-x), "
         "GSE293065, 26 specimens")
MODERATE_FLOOR = 0.10
HIGH_MALIGNANT = 0.50


def load():
    r = {}
    r["gene"] = pd.read_csv(P / "tumor_full_feature_gene_summary.tsv", sep="\t").set_index("gene")
    r["dec"] = pd.read_csv(P / "liability_candidate_decisions.tsv", sep="\t").set_index("gene")
    r["bulk"] = pd.read_csv(P / "gse21257_bulk_expression.tsv", sep="\t").set_index("gene")
    r["topo"] = pd.read_csv(P / "candidate_topology_evidence.tsv", sep="\t").set_index("gene")
    r["ext"] = pd.read_csv(P / "external_signature_comparison.tsv", sep="\t").set_index("gene")
    r["hsc"] = pd.read_csv(P / "hsc_production_decision.tsv", sep="\t").set_index("gene")
    r["prot"] = pd.read_csv(P / "candidate_protein_evidence.tsv", sep="\t").set_index("gene")
    cce = pd.read_csv(P / "census_compartment_evidence.tsv", sep="\t")
    r["cce"] = cce[cce.gene.isin(GENES)]
    gtex = pd.read_csv(P / "gtex_organ_evidence.tsv", sep="\t")
    r["gtex"] = gtex[gtex.gene.isin(GENES)]
    mce = pd.read_csv(P / "marrow_compartment_evidence.tsv", sep="\t")
    r["mce"] = mce[mce.gene.isin(GENES)]
    return r


def enrichment(gs) -> str:
    nm = gs.nonmalignant_detection_fraction
    if pd.isna(nm) or nm <= 0:
        return "undefined (no detection in non-malignant cells)"
    return f"{gs.median_detection_fraction / nm:.2f}×"


def packet(gene: str, r: dict) -> str:
    gs, de, ex = r["gene"].loc[gene], r["dec"].loc[gene], r["ext"].loc[gene]
    tp, bu = r["topo"].loc[gene], r["bulk"].loc[gene]
    L = []
    A = L.append

    A(f"# {gene} — decision packet")
    A("")
    A(f"**Gate decision: `{de.decision}`** — excluded from exploratory ranking.")
    A("")
    A(f"Published as an osteosarcoma surface-target candidate by an independent group "
      f"({PAPER}). "
      f"{'That study validated it by IHC.' if bool(ex.paper_had_IHC) else 'Not among that study’s IHC-validated subset.'} "
      f"This packet sets out why this pipeline's liability gate excludes it, and what that "
      f"exclusion does and does not mean.")
    A("")
    A("## 1. Tumour signal — this candidate is not a borderline call on the tumour axis")
    A("")
    A("| | |")
    A("|---|---|")
    A(f"| Malignant-cell detection fraction (median across patients) | **{gs.median_detection_fraction:.3f}** |")
    A(f"| Tumour signal class | `{gs.tumor_signal}` |")
    A(f"| Patients meeting the detection threshold | {int(gs.n_patients_meeting_threshold)} of {int(gs.n_evaluable_patients)} |")
    A(f"| Range across patients | {gs.min_patient_detection_fraction:.3f} – {gs.max_patient_detection_fraction:.3f} |")
    A(f"| Non-malignant detection fraction | {gs.nonmalignant_detection_fraction:.3f} |")
    A(f"| Enrichment ratio (malignant ÷ non-malignant) | {enrichment(gs)} |")
    A(f"| Malignant-cell localization call | `{gs.localization}` |")
    A("")
    hi = (f" and its `high_malignant` threshold ({HIGH_MALIGNANT:.2f})"
          if gs.median_detection_fraction >= HIGH_MALIGNANT else "")
    A(f"It clears this pipeline's moderate floor ({MODERATE_FLOOR}){hi}. "
      f"**The tumour axis is not why it was excluded.**")
    A("")
    # The enrichment ratio is the continuous form of the localization call, and it is the axis
    # on which a stroma-expressed gene gives itself away. Reported explicitly, because a
    # categorical `shared`/`enriched` label hides how wide the margin actually is.
    ratio = (gs.median_detection_fraction / gs.nonmalignant_detection_fraction
             if gs.nonmalignant_detection_fraction > 0 else float("inf"))
    if ratio < 1.0:
        A(f"> **This candidate is not malignant-enriched at all.** Its detection fraction in "
          f"non-malignant cells ({gs.nonmalignant_detection_fraction:.3f}) is *higher* than in "
          f"malignant cells ({gs.median_detection_fraction:.3f}), an enrichment ratio of "
          f"{ratio:.2f}×. That is an independent reason for exclusion: malignant-cell restriction "
          f"is a required gate in this pipeline, and a gene equally present in the "
          f"non-malignant compartment fails it whatever the liability evidence says.")
    elif ratio < 2.0:
        A(f"> Enrichment over the non-malignant compartment is modest ({ratio:.2f}×). For scale, "
          f"`LRRC15` — the one gene of the nine that this gate does not exclude — sits at 1.71×, "
          f"so a ratio near this value is not by itself a mark against the candidate.")
    A("")
    A("### Bulk replication, GSE21257 (53 pre-chemotherapy biopsies)")
    A("")
    A(f"- State: `{bu.bulk_state}`; detected in **{bu.prevalence_primary:.1%}** of {int(bu.n_samples)} samples")
    A(f"- Median log2 expression (max probe): {bu.median_log2_max_probe:.2f}")
    if bu.prevalence_primary < 0.5 and gs.median_detection_fraction >= MODERATE_FLOOR:
        A("")
        A(f"> **Discordance worth noting.** Single-cell detection is `{gs.tumor_signal}` but bulk "
          f"prevalence is only {bu.prevalence_primary:.1%}. These are different estimands measured "
          f"on different cohorts and platforms and are reported separately, never blended. The "
          f"disagreement is recorded, not resolved.")
    A("")
    A("## 2. Why the gate excluded it")
    A("")
    A(f"**{int(de.n_triggering)} of 24 Tier A cell-type compartments** carry expression above "
      f"threshold, across these organs: **{de.triggering_organs}**.")
    A("")

    cc = r["cce"]
    cc = cc[(cc.gene == gene) & (cc.state == "above_threshold")]
    if len(cc):
        A("| Compartment | Organ | Role | Source |")
        A("|---|---|---|---|")
        for _, x in cc.sort_values(["organ", "compartment"]).iterrows():
            A(f"| `{x.compartment}` | {x.organ} | {x.role} | {x.source} |")
        A("")

    gt = r["gtex"]
    gt = gt[(gt.gene == gene) & (gt.organ_state == "above_threshold")]
    A("### Organ-level GTEx bulk — the second required half of the gate")
    A("")
    if len(gt):
        A("| Organ | Max median TPM | Triggering tissues |")
        A("|---|---|---|")
        for _, x in gt.sort_values("max_median_tpm", ascending=False).iterrows():
            A(f"| {x.organ} | {x.max_median_tpm:.1f} | {str(x.triggering_tissues)[:80]} |")
        A("")
        A("Both halves are required and neither substitutes for the other: a bulk negative never "
          "clears a cell-type compartment, because bulk averages rare populations away; a "
          "cell-type negative never overrides a bulk positive. Every GTEx negative also carries "
          "`bulk_age_mismatch` — no GTEx donor is under 20 — and a postmortem caveat whose bias "
          "runs toward lower expression, that is, toward clearance.")
    else:
        A("No GTEx organ above threshold. The cell-type half carries this decision alone.")
    A("")

    A("### Marrow / HSC, at production standard (two sources, floor 5 qualified donors each)")
    A("")
    if gene in r["hsc"].index:
        h = r["hsc"].loc[gene]
        A(f"- Pediatric atlas: `{h.atlas_state}` "
          f"({int(h.atlas_qualified_donors)} qualified donors, max detection "
          f"{h.atlas_max_detection_fraction:.3f})")
        A(f"- GSE245108: `{h.gse245108_state}` "
          f"({int(h.gse245108_qualified_donors)} qualified donors, max detection "
          f"{h.gse245108_max_detection_fraction:.3f})")
        A(f"- **Production decision: `{h.production_hsc_decision}`**")
        A("")
        A("A `cleared` outcome here is **not age-matched clearance**: every GSE245108 donor is "
          "21–34, so pediatric marrow coverage rests on the atlas's nine donors alone.")
    A("")

    A("## 3. Target accessibility")
    A("")
    A(f"- Topology: `{tp.topology_state}`"
      + (f", maximum ectodomain **{int(tp.max_ectodomain_residues)} residues**"
         if pd.notna(tp.max_ectodomain_residues) else ""))
    A(f"- Annotation basis: `{tp.evidence_basis}`"
      + (" — a sequence-model prediction, not an experimental observation"
         if tp.evidence_basis == "inferred_sequence_model" else ""))
    A(f"- Protein evidence tier: `{de.protein_evidence}`")
    A("")
    if de.protein_evidence == "rna_only":
        A("> **No protein measurement for this candidate anywhere in the pilot.** It is outside "
          "the CITE-seq antibody panels, so every statement above — tumour and normal alike — is "
          "about RNA. A CAR binds protein. This is the single largest limitation on this packet.")
    A("")
    A("## 4. What this packet does and does not establish")
    A("")
    A("**Does:**")
    A("")
    A(f"- {gene} is expressed in malignant osteosarcoma cells at a level this pipeline treats as "
      f"a real tumour signal, and in {bu.prevalence_primary:.0%} of an independent bulk cohort.")
    A(f"- Its RNA is also detectable above threshold in {int(de.n_triggering)} normal cell-type "
      f"compartments spanning {de.triggering_organs.count(';') + 1} Tier A organ(s).")
    A("- Under a gate where Tier A liability is a hard constraint evaluated before ranking, that "
      "second fact is disqualifying regardless of the first. No tumour score offsets it.")
    A("")
    A("**Does not:**")
    A("")
    A("- **Any claim that this target is clinically unsafe, or that a CAR against it would cause "
      "toxicity.** Normal-tissue RNA above a chosen threshold is not a toxicity prediction. "
      "Expression level, surface protein density, epitope accessibility and the therapeutic "
      "window all remain unaddressed here.")
    A("- Any contradiction of the published work. That study measured cancer-versus-stroma "
      "enrichment *within* the tumour, which is a different question, and it states its own gap: "
      "its GTEx normal-tissue check \"does not include a normal bone tissue reference.\" The two "
      "analyses are complementary, and the disagreement is about which normal tissues enter the "
      "comparison.")
    A("- Anything about protein, for this candidate specifically (see section 3).")
    A("- Any statement about the growing metaphysis or growth plate — the osteosarcoma site of "
      "origin — which no reference in this pilot samples.")
    A("")
    A("## 5. How to disagree with this decision")
    A("")
    A("Every input above is a recorded row, and the tier assignments are a documented design "
      "argument rather than a lookup. A reader who rejects this exclusion has specific places to "
      "push, and each is auditable without rerunning anything:")
    A("")
    A("1. **The tier assignment.** Organ-baseline liability and indication-specific weighting are "
      "recorded as separate fields; you may accept one and reject the other.")
    A("2. **The detection threshold.** Sensitivity analyses at alternative thresholds are published.")
    A("3. **The gate's precedence.** Rule 1 makes any measured Tier A positive final. Treating a "
      "low-level positive as tolerable instead is a defensible position — it is a different "
      "contract, and it would need to be declared before scoring, not after seeing this result.")
    A("4. **Whether RNA should gate at all**, given section 3.")
    A("")
    A("---")
    A("")
    A(f"Generated by `scripts/phase1b/decision_packets.py` from committed pilot outputs. "
      f"Candidate prioritization only; no causal or clinical claims.")
    return "\n".join(L) + "\n"


def main() -> int:
    r = load()
    OUT.mkdir(parents=True, exist_ok=True)

    missing = [g for g in GENES if g not in r["dec"].index]
    assert not missing, f"gene absent from decisions: {missing}"
    for g in GENES:
        assert r["dec"].loc[g, "decision"] == "flagged", f"{g} is no longer flagged"
        assert r["gene"].loc[g, "median_detection_fraction"] >= MODERATE_FLOOR, \
            f"{g} no longer clears the tumour floor: the premise of these packets is gone"
        (OUT / f"{g}.md").write_text(packet(g, r))
        print(f"  wrote {OUT / f'{g}.md'}")

    idx = ["# Decision packets — six published targets this gate excludes", "",
           f"Source of the candidate list: {PAPER}.", "",
           "Of the nine genes that study nominated as osteosarcoma surface targets, seven are "
           "assessable here. **Six are flagged by this project's Tier A liability gate, and all "
           "six clear this project's own tumour floor** — so they are removed by the gate, not "
           "missed by the tumour axis. The seventh, `LRRC15`, triggers no Tier A compartment and "
           "is independently this pilot's single near-miss.", "",
           "These packets are a methodological demonstration. **None is a claim that a published "
           "target is unsafe**; see section 4 of each.", "",
           "| Gene | Malignant detection | Tier A compartments | Organs | GSE21257 bulk prevalence | Protein |",
           "|---|---|---|---|---|---|"]
    for g in GENES:
        gs, de, bu = r["gene"].loc[g], r["dec"].loc[g], r["bulk"].loc[g]
        idx.append(f"| [{g}]({g}.md) | {gs.median_detection_fraction:.3f} "
                   f"(`{gs.tumor_signal}`) | **{int(de.n_triggering)}** of 24 | "
                   f"{de.triggering_organs} | {bu.prevalence_primary:.1%} | "
                   f"`{de.protein_evidence}` |")
    idx += ["", "`ANKH` triggers every one of the 24 compartments and is the only one of the six "
            "that also flags on marrow HSC at production standard.", "",
            "## Malignant-cell localization, for context", "",
            "The liability gate is the sole reason these six are excluded, and it is worth being "
            "explicit that most of them are *good* candidates on the localization axis:", "",
            "| Gene | Malignant | Non-malignant | Enrichment | Localization call |",
            "|---|---|---|---|---|"]
    for g in GENES + ["LRRC15"]:
        gs = r["gene"].loc[g]
        nm = gs.nonmalignant_detection_fraction
        rr = f"{gs.median_detection_fraction / nm:.2f}×" if nm > 0 else "—"
        mark = " *(the survivor)*" if g == "LRRC15" else ""
        idx.append(f"| {g}{mark} | {gs.median_detection_fraction:.3f} | {nm:.3f} | **{rr}** | "
                   f"`{gs.localization}` |")
    idx += ["",
            "Four of the six reach 3× or better, and `ANKH` is the single one that is not "
            "enriched at all (0.96×). Two points follow, and the second is uncomfortable for "
            "this pipeline:", "",
            "1. The published signature is largely sound on malignant-cell restriction. These "
            "exclusions rest on normal-tissue liability, not on a localization failure.",
            "2. **`LRRC15`, the one gene this gate does not exclude, has a lower enrichment "
            "ratio (1.71×) than four of the six it does.** The survivor is not the best candidate "
            "on the tumour axis; it is the one that is clean on liability. That is what a gate "
            "does, and it is reported rather than smoothed over.", "",
            "Generated by `scripts/phase1b/decision_packets.py`."]
    (OUT / "README.md").write_text("\n".join(idx) + "\n")
    print(f"  wrote {OUT / 'README.md'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
