# Phase 1b checkpoint: biological ingestion and normal-tissue liability

Generated 2026-11-27. Every number here comes from a script in `scripts/phase1b/`, run against
the staged pilot inputs under the configurations frozen on 2026-11-27 (`benchmarks.yaml`
`9bf420e8…`, `decision_contract.yaml` `79be435a…`, `liability_tiers.yaml` `7e601d23…`). The
engine refuses to run if any of those three files no longer matches its pin.

This checkpoint covers normal-tissue liability only. The tumor axes (GSE152048 processing,
malignant-cell identification, GSE21257 bulk) are **not** done, so no ranking exists and the
tumor and localization axes are reported as `pending`, never as passes.

---

## 1. The headline

**The Tier A gate, applied to the complete 2,801-gene surfaceome:**

| Decision | Candidates | % of denominator |
|---|---|---|
| `flagged` | 2,314 | 82.61 % |
| `insufficient_evidence` | 447 | 15.96 % |
| `eligible_for_exploratory_ranking` | **40** | **1.43 %** |

The denominator is the full candidate universe, not the assessable subset. 1.43 % eligible is
the pilot's central result, and it answers the question the pilot was designed to ask: *can the
available normal assays support interpretable Tier A decisions across enough candidates for a
ranking to mean anything?* The answer is yes for 84 % of candidates (a decision was reached,
flagged or eligible), and the surviving set is small and biologically interpretable.

**LRRC15 — the strongest prespecified benchmark — is the only one of the five benchmarks that
clears the gate.** It is `negative_adequate` in 16 of 19 Tier A compartments, below threshold in
all five GTEx organs, and `cleared_provisional` at HSC. Its only shortfalls are supporting
compartments, which are reported and do not block. Nothing was tuned to produce this: the
expectations were frozen before any evidence was computed.

---

## 2. Benchmarks and controls, liability axis

| Gene | Target | Liability state | Label |
|---|---|---|---|
| LRRC15 | LRRC15 | `eligible_for_exploratory_ranking` | **consistent** |
| FOLR1 | FOLR1 | `flagged` | **consistent** (prespecified RNA-level limitation) |
| CD276 | B7-H3 | `flagged` | **consistent** |
| ERBB2 | HER2 | `flagged` | **consistent** (the expected outcome) |
| ALPL | ALPL-1 isoform | `flagged` | `assay_scope_check` — recovery neither way |

FOLR1 flags on kidney proximal tubule and lung, exactly the compartments `benchmarks.yaml`
named in advance; ERBB2 flags on all five organs including lung epithelium, which is the
liability the 2010 HER2 CAR-T fatality is attributed to.

**Normal-tissue liability controls: 6 of 6 recovered**, each flagged by the compartment it was
chosen to test — CD34 → `marrow_HSC`, NPHS1 → `kidney_podocyte`, AGER → `lung_AT1`,
ASGR1 → `liver_hepatocyte`, CACNA1C → `heart_cardiomyocyte`, PDGFRB → `brain_pericyte`. The
brain vascular split earns its keep here: PDGFRB is recovered through `brain_pericyte`
specifically, which a pooled mural/endothelial compartment would have diluted.

The five stromal-signal controls are evaluated on the **localization** axis and are therefore
**not scored** at this checkpoint. All five are `flagged` on liability, which is not a control
result either way.

---

## 3. Why candidates were flagged

- 2,236 of 2,314 flagged candidates are flagged by at least one **cell-type** compartment;
  only **78 are flagged by bulk alone**, and 262 by cell type with no organ-bulk trigger. Both
  halves of the requirement do independent work — neither could be dropped without changing
  outcomes.
- The median flagged candidate trips **11** compartments/organs. Liability here is broad, not
  marginal.
- Positives per compartment are dominated by the vascular and broadly-expressed compartments
  (brain_endothelium 2,000 of 2,769 genes; brain_pericyte 1,813; brain_neuron 1,457).
- GTEx organ positives: brain 1,721 · lung 1,499 · kidney 1,339 · heart 1,156 · liver 939.

**Caveat on positives.** 3,263 (gene × compartment) positives rest on a **single qualified donor
unit**. They are labelled `single_unit_positive` and kept, never discarded — but a flag resting
on one donor is weaker evidence than the decision state alone conveys, and the label is in the
evidence table for exactly that reason.

---

## 4. Why candidates were unassessable (447)

| Cause | Candidates |
|---|---|
| `gene_unmeasured` (not in a contributing dataset's feature space) | 530* |
| `unmeasured` in the GTEx gene model | 60 |
| `not_in_census_extract` | 32 |
| `too_few_cells` | 11 |

\*causes overlap across compartments, so these do not sum to 447.

Top blocking compartments: **brain_oligodendrocyte 433** and **kidney_podocyte 330**. The
oligodendrocyte figure is the feature-presence rule doing its job: 463 genes are absent from the
dataset that supplies most of that compartment's persons, and under the approved rule their
stored zeros are missing evidence, not negatives. Before that rule, those 463 genes would have
been silently cleared.

The 32 candidates absent from the Census extract are a coherent class, not a bug: endogenous
retroviral envelope genes (`ERVK-*`, `HERVK_113`, `ERVFC1`), KIR haplotype genes
(`KIR2DL5A/B`, `KIR2DS1/2/3/5`, `KIR3DS1`), haplotype-specific HLA (`HLA-DRB3`, `HLA-DRB4`),
ambiguous multi-gene olfactory symbols (`OR2A1|OR2A42`, `OR4F16|OR4F29|OR4F3`), `MUC3B`,
`FCGR1C`, `VNN3`. These are genes a reference-alignment pipeline cannot resolve. They remain
candidates and land in `insufficient_evidence` — they are not quietly dropped from the
denominator.

---

## 5. The 40 eligible candidates

ADRB3, AMIGO3, ATP4B, CCKAR, CCR8, CEACAM7, CHRNA9, CHRND, CLRN1, CLRN2, DSG4, ERVV-2, FCRL4,
FCRL5, GABRR3, GALR2, GALR3, GFRA4, GHSR, GPR33, IL9R, IZUMO3, KCNG4, KCNK18, KIR3DL1, KLRF2,
**LRRC15**, MC2R, MTNR1B, OR52N2, OTOP2, PRSS41, RHO, RXFP2, SPAM1, TAS1R2, TAS2R8, TAS2R9,
TMPRSS11B, ZACN.

Read this set honestly: it is dominated by genes that are essentially unexpressed in any
assayed normal tissue — olfactory and taste receptors, hormone and neurotransmitter receptors,
sperm-specific proteins, rhodopsin. That is what passing a 19-compartment normal gate selects
for, and most of these will fail the tumor axes outright. LRRC15 standing in that company,
having been nominated independently as an osteosarcoma CAR-T target, is the result worth
noting.

All 40 carry `hsc_decision: cleared_provisional` with `provisional_pilot_hsc_bound`, and all 40
carry Tier B bone as **`not_assessed`** — never as bone safety. The bone evidence does not
exist: `bone_MSC` has 7 of 9 donors above the cell floor against a floor of 10, and
`bone_osteoblast_lineage` has no accepted assay at all. `growth_plate_coverage: none` on every
row.

---

## 6. Ingestion verification

**Pediatric atlas (Zenodo 18632238).** `identical(colnames(counts), rownames(meta.data))` is
**TRUE** for both measured assays (RNA 36,588 × 90,710; ADT 144 × 90,710), with zero barcodes
on either side only. Phase 0b had compared metadata to metadata, which cannot detect a
counts/metadata misalignment; this is the explicit count-level check. Cell counts reproduce the
recorded facts exactly: **HSC 4,826**, **MSC 588**, 9 donors, 7 of 9 MSC donors ≥ 20 cells.

Four assays are **excluded by rule** and recorded: `SCT` (a normalized derivative of RNA),
`prediction.score.celltype.disco` and `prediction.score.celltype.Stuart` (label-transfer
predictions — precisely the non-independence the plan warns about), and `predicted_ADT_Stuart`
(**imputed** protein, which must never merge with measured ADT).

**The ADT question is resolved.** The 114 exactly-mapped surfaceome genes are a union across
*both* normal panels. In the pediatric pilot source the ADT panel measures **0 of 2,801
candidates**. There is no protein evidence to report from this source, let alone to gate on, and
every candidate carries `protein_evidence: rna_only`. The atlas RNA assay measures 2,694 of
2,801 candidates; the other 107 are `unmeasured` at HSC, not negative.

**CELLxGENE Census (release 2025-11-08).** All 17 verified H5AD extracts reused, no re-query.
2,064,173 cells → 13,083,525 donor-level rows → 47,073 compartment-level states. Feature
presence is applied before aggregation; persons use the conservative identity; scRNA and snRNA
are separate evidence lines with their own thresholds (snRNA only for the three compartments
that accept it). `kidney_glomerular_endothelium` is `negative_inadequate` for all 2,213 assessed
genes — 7 qualified persons against a floor of 10, exactly as the config predicted, which is why
it is `supporting` rather than `required`.

**GTEx v10.** Donor counts recomputed from the annotations and the per-sample GCT header: **all
19 liability tissues agree with config**, and the `clears` flags match the 20-donor rule
exactly. 2,741 of 2,801 candidates are in the GTEx gene model; 60 are `unmeasured`, never zero.
`Kidney - Medulla` (11 donors) can flag but never clear. Bone and bone marrow are `absent` and
do not block. A tissue-naming check is enforced: if any configured SMTSD fails to resolve to
exactly one GCT column the loader raises rather than silently dropping a liability tissue.

One correction found along the way: counting GTEx donors from `SampleAttributes` alone overstates
RNA-seq coverage (Lung 738 vs 604) because that file lists non-RNA-seq samples too. The
intersection with the expression matrix header is now applied, which is what Phase 0b did.

**GSE152048.** 11 patients, one archive each, inner directory matching the patient; all
orientations genes × cells (32,864 features, identical across patients); **130,761 raw
barcodes**, matching the documented figure. **37 macOS archive members** (`._*`, `.DS_Store`)
skipped rather than read as data. Clinical table matches the archive set.

**GSE21257.** 53 samples on GPL10295, 48,701 probes, no missing values, log2-like scale
(6.61–16.22), agreeing with the Phase 0b manifest.

**GSE16091 remains untouched** — not staged, referenced only in `benchmarks.yaml`, and asserted
absent by a test.

---

## 7. Known blocker for the next step

The GPL10295 **probe→gene annotation is not in the series matrix**, and gene-level bulk
prevalence cannot be computed without it. It is recorded as a pending input rather than guessed;
the probe IDs are written to `gse21257_probes.tsv`. Fetching the platform table from GEO is the
first action of the bulk step. This blocks Step 14 only, not this checkpoint.

---

## 8. What this does not establish

- No tumor evidence yet, so **no ranking and no candidate prioritization**. `eligible` means
  "passed the normal-tissue gate", not "is a good target".
- Every HSC decision is **provisional** (nine donors, one source).
- Bone liability is **not assessed**, and the growing metaphysis is covered by no dataset.
- All evidence is RNA. The CAR binds protein.
- A `flagged` call can rest on one donor (3,263 such positives), and a `negative_adequate` call
  rests on a donor floor that is a design parameter, not a standard.
- Thresholds are project-specific heuristics, not validated CAR-T safety thresholds. The
  prespecified sensitivity sweeps are run for GTEx (0.5 / 1.0 / 5.0 TPM) and reported in
  `gtex_sensitivity.tsv`; the single-cell and donor-floor sweeps are part of the next step.
