# MXRA8 — decision packet

**Gate decision: `flagged`** — excluded from exploratory ranking.

Published as an osteosarcoma surface-target candidate by an independent group (Moquin-Beaudry et al., *Nat Commun* 2026, [doi:10.1038/s41467-026-74603-x](https://doi.org/10.1038/s41467-026-74603-x), GSE293065, 26 specimens). That study validated it by IHC. This packet sets out why this pipeline's liability gate excludes it, and what that exclusion does and does not mean.

## 1. Tumour signal — this candidate is not a borderline call on the tumour axis

| | |
|---|---|
| Malignant-cell detection fraction (median across patients) | **0.690** |
| Tumour signal class | `high_malignant` |
| Patients meeting the detection threshold | 11 of 11 |
| Range across patients | 0.149 – 0.873 |
| Non-malignant detection fraction | 0.137 |
| Enrichment ratio (malignant ÷ non-malignant) | 5.05× |
| Malignant-cell localization call | `malignant_enriched` |

It clears this pipeline's moderate floor (0.1) and its `high_malignant` threshold (0.50). **The tumour axis is not why it was excluded.**


### Bulk replication, GSE21257 (53 pre-chemotherapy biopsies)

- State: `measured`; detected in **100.0%** of 53 samples
- Median log2 expression (max probe): 10.47

## 2. Why the gate excluded it

**14 of 24 Tier A cell-type compartments** carry expression above threshold, across these organs: **brain;heart;kidney;liver;lung**.

### Organ-level GTEx bulk — the second required half of the gate

| Organ | Max median TPM | Triggering tissues |
|---|---|---|
| lung | 123.1 | Lung |
| heart | 46.1 | Heart - Left Ventricle;Heart - Atrial Appendage |
| kidney | 38.1 | Kidney - Cortex;Kidney - Medulla |
| brain | 16.3 | Brain - Amygdala;Brain - Anterior cingulate cortex (BA24);Brain - Caudate (basal |
| liver | 7.2 | Liver |

Both halves are required and neither substitutes for the other: a bulk negative never clears a cell-type compartment, because bulk averages rare populations away; a cell-type negative never overrides a bulk positive. Every GTEx negative also carries `bulk_age_mismatch` — no GTEx donor is under 20 — and a postmortem caveat whose bias runs toward lower expression, that is, toward clearance.

### Marrow / HSC, at production standard (two sources, floor 5 qualified donors each)

- Pediatric atlas: `negative_adequate` (9 qualified donors, max detection 0.016)
- GSE245108: `negative_adequate` (8 qualified donors, max detection 0.002)
- **Production decision: `cleared`**

A `cleared` outcome here is **not age-matched clearance**: every GSE245108 donor is 21–34, so pediatric marrow coverage rests on the atlas's nine donors alone.

## 3. Target accessibility

- Topology: `extracellular_domain_annotated`, maximum ectodomain **322 residues**
- Annotation basis: `inferred_sequence_model` — a sequence-model prediction, not an experimental observation
- Protein evidence tier: `rna_only`

> **No protein measurement for this candidate anywhere in the pilot.** It is outside the CITE-seq antibody panels, so every statement above — tumour and normal alike — is about RNA. A CAR binds protein. This is the single largest limitation on this packet.

## 4. What this packet does and does not establish

**Does:**

- MXRA8 is expressed in malignant osteosarcoma cells at a level this pipeline treats as a real tumour signal, and in 100% of an independent bulk cohort.
- Its RNA is also detectable above threshold in 14 normal cell-type compartments spanning 5 Tier A organ(s).
- Under a gate where Tier A liability is a hard constraint evaluated before ranking, that second fact is disqualifying regardless of the first. No tumour score offsets it.

**Does not:**

- **Any claim that this target is clinically unsafe, or that a CAR against it would cause toxicity.** Normal-tissue RNA above a chosen threshold is not a toxicity prediction. Expression level, surface protein density, epitope accessibility and the therapeutic window all remain unaddressed here.
- Any contradiction of the published work. That study measured cancer-versus-stroma enrichment *within* the tumour, which is a different question, and it states its own gap: its GTEx normal-tissue check "does not include a normal bone tissue reference." The two analyses are complementary, and the disagreement is about which normal tissues enter the comparison.
- Anything about protein, for this candidate specifically (see section 3).
- Any statement about the growing metaphysis or growth plate — the osteosarcoma site of origin — which no reference in this pilot samples.

## 5. How to disagree with this decision

Every input above is a recorded row, and the tier assignments are a documented design argument rather than a lookup. A reader who rejects this exclusion has specific places to push, and each is auditable without rerunning anything:

1. **The tier assignment.** Organ-baseline liability and indication-specific weighting are recorded as separate fields; you may accept one and reject the other.
2. **The detection threshold.** Sensitivity analyses at alternative thresholds are published.
3. **The gate's precedence.** Rule 1 makes any measured Tier A positive final. Treating a low-level positive as tolerable instead is a defensible position — it is a different contract, and it would need to be declared before scoring, not after seeing this result.
4. **Whether RNA should gate at all**, given section 3.

---

Generated by `scripts/phase1b/decision_packets.py` from committed pilot outputs. Candidate prioritization only; no causal or clinical claims.
