# Is a methodological revision justified by the Phase 1b evidence?

Written 2026-11-28, at the close of the biological pilot. This assesses whether the **one
permitted documented revision** (`config/benchmarks.yaml`, benchmark policy)
should be spent now. It changes nothing by itself.

**Conclusion: no. Do not consume the permitted revision.** Two candidate problems were
examined. One is not independently supported as a defect. The other is real, is independently
supported, and is *not fixable with the evidence this pilot has* — so spending the single
permitted revision on it would exhaust the budget without solving it. Both are recorded as
stated limitations instead, and the second becomes a required production input.

The frozen policy is explicit that benchmark failure is not itself grounds for revision, and
nothing below rests on improving any benchmark's recovery.

---

## What the pilot actually found

| Result | Value |
|---|---|
| Surfaceome candidates | 2,801 |
| `flagged` / `insufficient_evidence` / `eligible_for_exploratory_ranking` | 2,314 / 447 / **40** |
| Of the 40: measured by the GSE152048 assay | **40** |
| Of the 40: meet the approved detection threshold in ≥ 1 patient | **2** (LRRC15, CCKAR) |
| Of the 40: `moderate` or `high_malignant` | **0** |
| Of the 40: `malignant_restricted` or `malignant_enriched` | **0** |
| Benchmarks reaching their frozen tumour expectation | **0 of 4 scoreable** |
| Stromal controls behaving as prespecified | **5 of 5** |
| Liability controls recovered | **6 of 6** |

The final exploratory set is **empty**. That is an acceptable outcome under the project's standing rule that an empty eligible set is a
finding and not grounds for relaxing a Tier A threshold, and
is reported as the finding.

---

## Candidate problem 1 — is the `high_malignant` definition attainable in 10x data?

`high_malignant` requires a median malignant detection fraction ≥ 0.50 **and** detection in a
majority of evaluable patients. Only **19 of 2,237** genes in the filtered matrix reach it.

**Evidence that the metric is depth-limited is now causal and within-patient, not just
associational.** The downsampling experiment (`downsampling_detection_sensitivity.tsv`) thins
each cell toward the cohort's own observed depth levels, with fixed seeds:

| Gene | mean fall in detection fraction at the shallowest level | max |
|---|---|---|
| FOLR1 | −73.6% | −93.8% |
| LRRC15 | −72.0% | −93.1% |
| ERBB2 | −70.0% | −93.0% |
| CD276 | −69.5% | −91.8% |
| ALPL | −57.5% | −85.6% |

So the detection fraction is genuinely depth-sensitive, and the earlier Spearman associations
(ρ 0.58–0.82) are consistent with that mechanism rather than with cohort composition alone.

**Why this is nonetheless not a supported defect.** Three reasons.

1. The experiment runs in one direction only. Thinning a deep library lowers detection; it says
   nothing about what a shallow patient would show at greater depth, and extrapolating would be
   exactly the inference the analysis refuses to make.
2. Depth is **not sufficient**. BC17 has the deepest libraries (16,281 median UMIs) and LRRC15
   detection of 0.114; BC20 (14,384) reaches 0.052. The frozen threshold is not simply out of
   reach for want of reads.
3. There is **no external anchor** for what detection fraction corresponds to adequate surface
   antigen density for a CAR. Lowering a threshold without one replaces a stated heuristic with
   an unstated one. The frozen file already records these thresholds as project-specific
   heuristics, not validated CAR-T safety thresholds — which is the honest position and does
   not require a revision to hold.

A revision here would also be the one the policy explicitly warns against: the genes it would
rescue are the benchmarks.

**Recorded as:** a limitation of the single-cell magnitude estimand at 10x depth, with the
downsampling table as its evidence. A production cohort with deeper libraries, or a
protein-level assay, is the way to settle it — not a threshold change.

---

## Candidate problem 2 — the localization estimand excludes the comparison group that matters

This one **is** independently supported, and it is a structural property of the rule rather
than a fact about any gene.

The classification contains **no non-malignant fibroblasts or pericytes at all**: those lineages
are malignancy candidates, so a low-CNV fibroblast becomes `indeterminate`, never
`non_malignant`. The non-malignant comparison group therefore excludes, by construction,
precisely the stromal cells that several candidates are expressed in. Independent of any
benchmark:

- Of 5,164 fibroblast-labelled cells, **2,008 are classified malignant, 3,156 indeterminate,
  zero non-malignant.**
- Indeterminate mesenchymal detection **equals or exceeds** malignant detection for LRRC15
  (0.205 vs 0.110), CD276 (0.287 vs 0.244) and ERBB2 (0.068 vs 0.092 — comparable).
- The malignant/non-malignant **enrichment ratio** collapses when those cells are counted as
  non-malignant: LRRC15 **3.64 → 1.24**, CD276 **1.61 → 1.24**, both below the frozen 2.0×
  requirement. ALPL 3.81 → 2.68 and FOLR1 22.0 → 6.78 survive it.
- **22 of 23** measurable liability-eligible candidates sit below τ = 0.10 in the malignant,
  established non-malignant *and* indeterminate mesenchymal groups alike, so their categorical
  localization call cannot move under any scenario. Category stability for those genes reflects
  the threshold, not malignant specificity.

**Why the revision still should not be spent on it.** Fixing the estimand means being able to
identify non-malignant mesenchymal cells. That requires either a CNV-negative mesenchymal
population validated independently of the CNV rule, or a matched normal bone/growth-plate
reference to transfer labels from — and see the qualification under item 2 below, which holds
that label transfer alone would not in fact suffice. The pilot has neither: the pediatric atlas covers marrow and
MSC but not the growing metaphysis, and GSE253355 is elderly osteoarthritic femoral head whose
bias cuts against safety. A revision adopted now would change the definition without being able
to evaluate the new one — and would consume the single permitted pass.

**Recorded as:** the localization estimand's stated scope, with the scenario analysis
(`localization_bounds.tsv`) and the **continuous enrichment ratios** promoted to required
outputs beside every categorical call. A reader can see exactly how far any claim of malignant
restriction depends on where the ambiguous mesenchymal cells are placed.

---

## Robustness of the primary analysis — what did *not* move

A revision is also less attractive because the primary call survives every sensitivity run.

| Sensitivity | Result |
|---|---|
| CNV reference percentile p90 / p95 / p99, correlation 0.2 / 0.3 / 0.4, **consensus propagated** | 0 benchmarks `high_malignant`, 0 stromal-control failures, 0 of the 40 `moderate`/`high` under every variant |
| Strict named-lineage + CNV | same |
| Marker-only (**no CNV evidence**, labelled as such) | LRRC15 → `moderate`/`mixed`; the only variant that moves anything, and it has no copy-number evidence |
| scDblFinder exclusion (7,881 additional doublets) | all benchmark and control calls unchanged; largest median-detection change 0.013 |
| scDblFinder **fully propagated** (inferCNV rerun for BC16 and BC5) | 1.2% and 2.6% of cells reclassified; all calls unchanged; 11 evaluable patients |
| Leave-marker-out (PECAM1, CDH5, CALCR dropped) | **0 of 28 clusters** change lineage; 100% of cells and classifications unchanged |
| Depth downsampling | detection falls at every level; **no benchmark or candidate ever passes** at lower depth |
| Harmony-integrated embedding | 64.5% lineage agreement — the one sensitivity that moves a lot; see below |

**The Harmony result is the real open question, and it is not a reason for a revision either.**
Batch-correcting the embedding changes 35.5% of lineage labels and cuts the cluster count from
28 to 15, with per-cluster patient entropy rising from 0.21 to 0.72. But 25.6% of the
disagreement is *within* mesenchymal labels, where the primary annotation already says
`uncertain`, and **8.8% of cells cross the immune/endothelial ↔ mesenchymal boundary** — 3,791
T_NK cells become `chondroblastic`, which is not a biologically available transition. That is
the signature of over-correction: Harmony is instructed to mix patients, and in a
copy-number-chaotic tumour the patients genuinely differ. It shows the annotation is
embedding-dependent, which is a limitation to state; it does not identify either embedding as
correct, so it cannot license a change of method.

---

## What would justify a revision later

Stated now, so a future decision is not made retrospectively:

1. **An external anchor for the magnitude threshold** — protein-level quantification (qualified
   ADT with positive controls, or IHC) on the same material, showing that a detection fraction
   below 0.50 does or does not correspond to adequate surface density. That would make the
   `high_malignant` definition evaluable rather than merely stipulated.
2. **A reference that can supply non-malignant mesenchymal cells** — a pediatric growing-bone or
   growth-plate single-cell reference. **Qualified 2026-12-02, after external review:** such a
   reference does *not* on its own make the estimand's comparison group complete, and an earlier
   version of this item overstated it. Transferring labels from a healthy reference establishes
   that a biopsy cell *resembles* healthy mesenchymal tissue; it does not establish that the cell
   is non-malignant, because osteosarcoma cells are themselves mesenchymal and can resemble
   healthy mesenchymal cells transcriptionally. That is the same objection this project already
   raised against marker-based annotation in a copy-number-driven tumour -- the malignant-cell
   restriction stage requires inferCNV or equivalent and does not rely on marker-based
   annotation alone -- so accepting label transfer here would
   contradict a standing methodological commitment. The reference supplies a **bounded external
   comparator** — a distribution to ask whether indeterminate-cell expression sits closer to
   healthy mesenchymal tissue or to called malignant cells — which is suggestive and confounded
   by protocol, chemistry, depth and dissociation. Making the estimand sound needs evidence
   *within* the biopsy: an orthogonal, CNV-independent malignancy call on the same cells. The
   reference remains high-value for **bone liability coverage at the site of origin**, which is a
   different and well-founded use.
3. **Evidence that the gate itself is miscalibrated**, from a cohort outside the development
   graph. GSE16091 remains the untouched holdout and can substantiate bulk expression
   replication only — not localization and not the gate.

None of these exists yet. Until one does, the permitted revision stays unspent.

---

## What is explicitly *not* proposed

- No threshold is relaxed. The gate thresholds, τ = 0.10, the 0.50 magnitude cut and the 2.0×
  enrichment requirement all stand.
- No reclassification of any cell, and no change to the primary malignancy rule.
- **No patient-subset targeting as a replacement objective.** LRRC15 reaches 0.650 in BC21 and
  0.000 in BC2; a patient-selected indication is a different product and a different project,
  and it would need owner approval, not a quiet change of primary endpoint.
- No composite score, and no ranking. See `docs/future_scoring_specification.md`: the
  specification is written, and deliberately not applied.
- No claim of therapeutic suitability or of clinical unsafety for any gene.
