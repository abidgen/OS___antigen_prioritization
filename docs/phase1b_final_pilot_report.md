# Phase 1b biological pilot — final consolidated report

Written 2026-11-28. Covers the corrections and sensitivity analyses requested at the primary
tumour-analysis checkpoint. **No frozen configuration was changed, no threshold was relaxed,
and the one permitted methodological revision was not consumed.** The three config hashes are
unchanged:

```
config/benchmarks.yaml        9bf420e8af39acb7605159a3f443b2ca97d94651e756e0747a198d71c1057d92  (frozen)
config/decision_contract.yaml 79be435ac83a3eedd5c615843fc76b4f9bdfa4b96a3394db14358d596d712a80  (approved_provisional)
config/liability_tiers.yaml   7e601d23ef9e287406a3ffdcc3634a7c876eb6dab375cc6f306eef569b808dff  (approved_provisional)
```

**The pilot's question — can the available normal assays support interpretable Tier A decisions
across enough candidates for a ranking to mean anything? — is answered: yes for the gate, no
for the ranking.** The gate produced interpretable decisions for 2,801 of 2,801 candidates and
cleared 40. None of the 40 reaches the tumour requirements. The final exploratory set is empty,
and that is the finding.

---

## 1. Corrected feature-availability semantics (item 1)

The primary tumour analysis read the filtered matrix, whose 26,322 genes are what survived
`sc.pp.filter_genes(min_cells=3)`. That filter is a **computational preprocessing step**, and a
gene it removed was still measured by the assay. Describing all 566 absent candidates as
"unmeasured" conflated two different things. Corrected:

| | n | Meaning |
|---|---|---|
| Absent from the CellRanger reference | **114** | **UNMEASURED.** Never measurable in this cohort |
| Removed by the ≥ 3-cell preprocessing filter | **452** | **MEASURED.** Evidence recovered |
| In the filtered matrix | 2,235 surfaceome + 2 GD2 proxies = **2,237** | unchanged |

Feature availability was verified against **all 11 patient archives**: 32,864 feature rows and
32,832 unique symbols, byte-identical in every one, so availability is a cohort-level property
here and not a per-patient one. The 452 were recovered from the per-patient QC caches, which
hold the complete feature space for exactly the retained cells — cell identifiers asserted
identical to the classified object, primary malignancy labels reused, nothing re-run.

**Over the 2,801 candidates, observed expression now reads:**

| State | n | % |
|---|---|---|
| meets the detection threshold in ≥ 1 patient | 884 | 31.6% |
| measured, detected below threshold | 1,401 | 50.0% |
| **measured and undetected** | **402** | 14.4% |
| unmeasured (absent from the reference) | 114 | 4.1% |

**It changes the semantics and not one call.** Of the 452 recovered genes, 374 are
`measured_undetected` and 78 are detected below threshold; **zero** reach the 10% patient-level
threshold in any patient. The primary filtered-matrix results in `tumor_gene_summary.tsv` are
untouched, and the corrected outputs are separately named `tumor_full_feature_*`.

This is recorded as an **implementation correction**, not a biological threshold revision.

### The 40 liability-eligible candidates, re-stated

The earlier report said 23 of 40 were "measurable". That was wrong, and the corrected figure is
**all 40**: 23 were in the filtered matrix and 17 were removed by preprocessing.

| Criterion | n | Note |
|---|---|---|
| Passed the Tier A normal-liability gate | 40 | |
| **Measured by the GSE152048 assay** | **40** | feature availability, all 11 archives |
| In the primary filtered matrix | 23 | a preprocessing property, not a measurement property |
| ≥ 1 evaluable patient (≥ 20 malignant cells) | 40 | |
| Any transcript observed in malignant cells | 24 | the other 16 are `measured_undetected` — an observation |
| **Meets the approved detection-fraction threshold (≥ 10% of called malignant cells) in ≥ 1 patient** | **2** | LRRC15, CCKAR |
| `tumor_signal` `moderate` or `high_malignant` | **0** | |
| `malignant_restricted` or `malignant_enriched` | **0** | |
| Tier B bone evidence is a **qualified** negative | **0** | `negative_inadequate` in 7 atlas donors: not clearance, not a positive, **not a biological failure** |
| HSC clearance at production standard | **0** | all 40 `cleared_provisional` under the nine-donor pilot bound only |
| Extracellular accessibility confirmed | **0** | UniProt topology **UNAVAILABLE**, not a biological failure |

Only LRRC15 (median 0.052, max 0.650 in BC21) and CCKAR (max 0.102) are detected at the
threshold in any patient.

---

## 2. Refined scientific interpretation (item 2)

Recorded in full in `docs/benchmark_failure_investigation.md`. The substantive corrections:

**LRRC15 is not exclusively a fibroblast gene, and a fibroblast label is not a normality call.**
Of 5,164 fibroblast-labelled cells, **2,008 are classified malignant, 3,156 indeterminate and
zero non-malignant.** The adopted interpretation:

> LRRC15 expression is highest in fibroblast-labelled populations and is also present in
> malignant and indeterminate mesenchymal populations. Its expression is therefore not
> demonstrably malignant-specific.

Class-stratified detection (groups ≥ 100 cells): fibroblast/indeterminate 0.387 >
uncertain/indeterminate 0.229 > **fibroblast/malignant 0.178** > uncertain/malignant 0.121 >
chondroblastic/malignant 0.107 > osteoblastic/malignant 0.035 > myeloid/non-malignant 0.012.

BC21, preserved: malignant **64.95%**, indeterminate mesenchymal **68.23%**, established
non-malignant **2.56%**. Patient heterogeneity spans 0% (BC2) to 65% (BC21). BC21 is also the
cohort's single `Intraosseous osteosarcoma` patient (n = 1), so the histology association is
descriptive only. Adult osteoblast expression evidence stands; pediatric bone and growth-plate
coverage remains unresolved.

**Depth language corrected.** Pseudobulk CPM is described as **library-size normalized**, not
depth-insensitive — normalizing a ratio does not restore unsampled transcripts. The Spearman
values (ρ 0.58–0.82 for the detection fraction vs 0.02–0.40 for pseudobulk) are reported as
**associations** over **n = 11**, with biological confounding not excluded, and **dropout alone
is not concluded to explain the benchmark failures.**

**Clinical annotation audit.** The histology fields were empty because the script resolved the
column by searching for `"hist"`, which matches nothing in the approved manifest. The column is
`pathological_type`; it is now resolved explicitly, alongside `lesion_type` and `location`, and
a patient absent from the manifest would be written `missing_from_clinical_manifest` rather than
blank. **All 11 patients are present, so there is no residual missingness** — the gap was a
lookup defect in the analysis script, not missing metadata.

**No claim of therapeutic suitability or of clinical unsafety is made for any gene.**

---

## 3. Controlled depth downsampling (item 3)

Within-patient binomial thinning of each cell's counts toward prespecified targets — the
minimum, 25th percentile and median of the eleven patients' own median UMI counts (1,100 /
2,200 / 5,300), rounded to the nearest 100, chosen from the depth distribution with no gene
consulted. Seeds 0, 1, 2. **Thinning only removes reads: nothing is imputed and no shallow
sample is extrapolated upward.**

Mean fall in the malignant detection fraction at the shallowest level:

| Gene | mean | max | BC17 (deepest, 16,281 UMIs) |
|---|---|---|---|
| FOLR1 | −73.6% | −93.8% | 0.1065 → 0.0066 |
| LRRC15 | −72.0% | −93.1% | 0.1143 → 0.0096 |
| ERBB2 | −70.0% | −93.0% | 0.2821 → 0.0198 |
| CD276 | −69.5% | −91.8% | 0.6052 → 0.0662 |
| ALPL | −57.5% | −85.6% | 0.4436 → 0.0637 |

So the metric is genuinely depth-sensitive, now shown within patient rather than inferred from
a cross-patient association. **Going shallower never rescues anything**: ALPL falls
`moderate → low`, CD276 `moderate → low`, ERBB2 `low → not_detected`, and the eligible-candidate
count meeting the threshold falls from 2 to 1. The experiment runs in one direction only and
says nothing about what a shallow patient would show at greater depth.

---

## 4. scDblFinder doublet sensitivity (item 4)

scDblFinder 1.24.10 in the existing `osarc-infercnv` environment, one run per patient on the
QC-passing cells **before** Scrublet removal (102,585 cells), with settings fixed before any
output was read: `clusters = FALSE` (random artificial doublets, so the call is independent of
this project's clustering), `dbr = NULL` (scDblFinder's own cell-count expectation, so the
0.05 Scrublet assumption is not imported), `set.seed(0)`, all else at package defaults.

| | Scrublet | scDblFinder | both | either |
|---|---|---|---|---|
| Cohort | 3,578 (3.49%) | **10,734 (10.46%)** | 2,853 | 11,459 |

Per-patient agreement 0.890–0.963; Cohen's κ 0.000–0.554; score Spearman 0.27–0.62. The four
patients where Scrublet called ~0 are where the methods diverge most. **Which method is closer
to the truth is not established by this comparison: both have false positives and false
negatives, and neither count bounds true doublet abundance.**

The 7,881 additional doublets among classified cells sit at 12.2% of proliferating cells, 10.0%
of `uncertain`, 8.2% of myeloid, 7.3% of fibroblast — and by class, 11.1% of indeterminate,
7.4% of non-malignant, 6.3% of malignant.

**Exclusion sensitivity (fixed classification):** all benchmark and stromal-control calls
unchanged, 11 evaluable patients before and after, largest median-detection change 0.013
(PDGFRB), eligible-40 counts unchanged (2 meeting threshold, 0 moderate/high, 0
restricted/enriched).

**Targeted propagation.** Two prespecified criteria were applied per patient: a CNV reference
losing > 10% of its cells or falling below the 50-cell floor, or a high-burden consensus losing
> 10% of its members. **BC16** (reference −13.6%) and **BC5** (consensus −10.6%) tripped them;
the other nine did not, so inferCNV was rerun for those two only — not for every patient.
Consuming the reruns with a fresh reference composition and a re-estimated consensus:
BC16 **1.21%** of cells reclassified, BC5 **2.61%**; all benchmark, control and eligible-40
calls unchanged; 11 evaluable patients; largest median-detection change 0.015.

Fixed-classification exclusion and fully propagated sensitivity are reported as separate
variants. **Scrublet remains the primary method and no threshold was tuned.**

---

## 5. Downstream classification sensitivity (item 5)

**Consensus membership is now propagated.** The earlier grid reused the primary consensus
correlation, computed against the high-burden set at p95 — so its p90 and p99 rows were a
fixed-consensus sensitivity. Here the high-burden set is recomputed per patient at each
percentile and the leave-one-out consensus is re-estimated against it. The propagated primary
reproduces the stored primary for **100.0000%** of cells. Fixed vs propagated differ by 58 cells
at p90 and 21 at p99; both tables are kept.

| Variant | consensus | malignant | evaluable | benchmarks `high_malignant` | benchmarks restricted/enriched | stromal-control failures | eligible-40 moderate/high |
|---|---|---|---|---|---|---|---|
| **p95 / 0.30 (primary)** | propagated | 31,135 | 11 | 0 | 0 | 0 | 0 |
| p90 / 0.30 | propagated | 35,494 | 11 | 0 | 0 | 0 | 0 |
| p99 / 0.30 | propagated | 21,126 | 10 | 0 | 0 | 0 | 0 |
| p95 / 0.20 | propagated | 31,458 | 11 | 0 | 0 | 0 | 0 |
| p95 / 0.40 | propagated | 30,385 | 11 | 0 | 0 | 0 | 0 |
| strict named lineage + CNV | inherited | 17,607 | 9 | 0 | 0 | 0 | 0 |
| **marker-only — NO CNV EVIDENCE** | inherited | 22,782 | 10 | 0 | 0 | 0 | **1** |

Benchmark median detection fractions move little (LRRC15 0.051–0.085 across CNV variants). The
**only** variant that moves a call is marker-only, which puts LRRC15 at `moderate`/`mixed` and
one eligible candidate at moderate — and it is explicitly labelled as having no copy-number
evidence at all. The primary classification was not selected by any of these numbers.

---

## 6. Leave-marker-out circularity sensitivity (item 6)

PECAM1 and CDH5 dropped from the endothelial panel (5 of 7 markers remain), CALCR from the
osteoclast panel (6 of 7 remain), clusters re-annotated:

- **0 of 28 clusters** change lineage
- **100.0000%** of 99,007 cells keep their lineage
- **0** reference cells gained or lost in any of the 11 patients
- **100.0000%** of malignancy classifications unchanged; 11 evaluable patients
- all five stromal controls and all five benchmarks unchanged on both axes

Reference membership did not change, so the existing CNV output was reused and the analysis is
labelled a **partial** sensitivity; no propagation was needed. The circularity is real but
demonstrably not load-bearing: the remaining markers carry the signal.

**CALCR's actual osteoclast expression, reported separately from its frozen control outcome:**
detected in **195 of 7,279 osteoclast-labelled cells (2.68%)**, 221 UMIs cohort-wide, against
0.14% in every other cell. The control outcome is satisfied, but it does **not** demonstrate
that CALCR-positive osteoclasts were detected — CALCR is barely detected anywhere, so the
control passes for a reason unrelated to the mechanism it was chosen for.

---

## 7. Indeterminate mesenchymal localization (item 7)

Renamed from "bounds" to **scenarios**: these are the most and least favourable ways to treat
one ambiguous population, not mathematical bounds. No bound has been established — the
detection fractions are estimates with sampling error, a mixed population is represented by
neither extreme, and the classification could be wrong in other ways. Named mesenchymal
lineages are kept **separate** from `uncertain`/`proliferating`, because an `uncertain` cell is
one no marker panel claims, which is a statement about the annotation and not about the cell.

The indeterminate population: **8,574** named mesenchymal, **13,311** uncertain/proliferating,
**2,171** established non-malignant lineages.

**Category stability is not specificity**, and the numbers make that concrete: **22 of 23**
measurable eligible candidates sit below τ = 0.10 in the malignant, established non-malignant
**and** indeterminate mesenchymal groups alike. Their categorical call *cannot* move, so its
stability reflects the threshold, not the biology. The continuous evidence is what moves:

| Gene | f malignant | f established non-mal. | f indet. named mes. | f indet. uncertain/prolif. | ER primary | **ER least favourable** |
|---|---|---|---|---|---|---|
| ALPL | 0.609 | 0.160 | 0.290 | 0.408 | 3.81 | **2.68** |
| CD276 | 0.244 | 0.152 | 0.298 | 0.279 | 1.61 | **1.24** |
| FOLR1 | 0.192 | 0.009 | 0.070 | 0.066 | 22.0 | **6.78** |
| LRRC15 | 0.110 | 0.030 | 0.166 | 0.230 | 3.64 | **1.24** |
| ERBB2 | 0.092 | 0.009 | 0.090 | 0.054 | 10.0 | **3.17** |

Against the frozen 2.0× enrichment requirement: **LRRC15 falls from 3.64× to 1.24× and CD276
from 1.61× to 1.24×** when the indeterminate mesenchymal cells are counted as non-malignant.
Neither is robust malignant enrichment, even though their categorical calls do not move. ALPL,
FOLR1 and ERBB2 stay above 2.0× under every scenario. All five stromal controls remain
`nonmalignant_dominant`/`not_detected` throughout.

---

## 8. GSE21257 bulk tumour expression (item 8)

All **53** pre-chemotherapy diagnostic biopsies, GPL10295, values as deposited (log2-like,
6.61–16.22). Threshold frozen before any value was read: above the **sample's own 50th
percentile** over all mapped genes, with 25th and 75th as sensitivity. Probe→gene aggregation
per the prespecified policy (max across probes primary, mean as sensitivity, 3 ambiguous
multi-symbol probes dropped).

**Probe and gene coverage:** 48,701 probes on the array; **23,241 (47.7%)** carry an HGNC gene;
**18,191** distinct genes, 1 probe per gene at the median and 10 at most. **25,460 (52.3%)**
probes are unmapped or ambiguous (18,152 no symbol, 7,305 symbol not in HGNC, 3 multi-symbol)
and carry **no gene-level evidence, never a zero**. Of the reported sets: 2,615 of 2,801
candidates mapped (186 unmapped), 35 of 40 eligible (5 unmapped), 5/5 benchmarks, 5/5 stromal
controls, 6/6 liability controls, 2/2 GD2 proxies.

**Cohort prevalence** over the 2,615 measured candidates: 751 detected in a majority of the 53
samples; median prevalence 0.038. Threshold sensitivity: 1,551 at the 25th percentile, 751 at
the 50th, 296 at the 75th; 687 under the mean-probe policy. **The relative threshold is
unstable near the array's background floor** — many candidates sit at median log2 ≈ 7.1–7.3
against a sample median of ≈ 7.90 and a 25th percentile of ≈ 7.32, so a small shift moves them
wholesale. Being above a sample's median is not proof of absolute transcript detection.

**Benchmarks:** ALPL 53/53 (100%), LRRC15 52/53 (98.1%), FOLR1 32/53 (60.4%), CD276 28/53
(52.8%), **ERBB2 0/53** (median log2 7.56, below the sample median). **The 40 eligible:** only
CLRN1 (53/53, but 0/53 at the 75th percentile) and LRRC15 (52/53) reach a majority; 33 of the
35 mapped are at 0–8%.

**Cross-cohort comparison is descriptive only.** GSE21257 is pre-chemotherapy bulk tissue;
GSE152048 is post-chemotherapy single-cell. They differ in platform, preservation, tissue
composition, patient population and measurement unit as well as treatment, so **no causal
treatment effect is inferred**, and bulk prevalence is **not** evidence of malignant-cell
localization. LRRC15 at 98.1% bulk prevalence against a 0.052 median malignant detection
fraction is exactly the discordance a bulk-only design would misread.

GSE16091 was not accessed.

---

## 9. Harmony annotation sensitivity (item 9) — the one result that moves

Harmony integrated the existing PCA over `patient`; the same 15-NN sklearn graph and seed were
rebuilt on the corrected embedding, Leiden re-run at the same resolution, clusters re-annotated
with the same panels. **Only the embedding was corrected** — no corrected expression value was
produced, and none reached inferCNV or any detection fraction.

- Clusters **28 → 15**; per-cluster normalized patient entropy **0.21 → 0.72**
- Cell-level lineage agreement **64.49%**

| Transition | cells | % |
|---|---|---|
| unchanged | 63,848 | 64.49 |
| within mesenchymal / tumour-candidate labels | 25,373 | 25.63 |
| within immune / endothelial / osteoclast labels | 1,082 | 1.09 |
| **crosses the immune-endothelial ↔ mesenchymal boundary** | **8,704** | **8.79** |

Most of the disagreement is *within* mesenchymal labels, where the primary annotation already
says `uncertain`. The 8.8% that cross the boundary include **3,791 T_NK cells becoming
`chondroblastic`** — not a biologically available transition. That is the signature of
**over-correction**: Harmony is instructed to mix patients, and in a copy-number-chaotic tumour
the patients genuinely differ. BC10's reference set falls from 10,750 to 3,565 cells.

**The honest conclusion: the lineage annotation is substantially embedding-dependent, and this
analysis does not identify either embedding as correct.** It is reported as a limitation, not
propagated, and not grounds for changing method.

---

## 10. Normal-tissue follow-up results (item 10), with counts

**1A — ADT mapping audit.** 285 ADT features across the two panels (144 pediatric atlas, 141
GSE245108). Mapping: 245 exact, 15 isotype/other controls, 12 multi-gene, 6 complex, 5
isoform-specific, 2 glycan epitope — so **40 features (14%) do not resolve to a single HGNC
gene** and cannot be used as single-gene protein evidence. Surfaceome overlap: **atlas 114,
GSE245108 118, overlap 72, union 160** — all 160 are surfaceome candidates. The earlier
"0 of 2,801" was an artefact of comparing antibody names to HGNC symbols; the atlas panel alone
is 114, and 114 is **not** the union.

> **Two distinct counts of 114.** 114 candidates are absent from the CellRanger reference and
> 114 are on the atlas ADT panel. The **sets are disjoint** (asserted by a test). The numbers
> coincide; they must not be conflated.

**1B — evidence-layer contributions** over the 2,801 denominator:

| Layer | n | % |
|---|---|---|
| both GTEx bulk and cell-type positive | 1,974 | 70.47 |
| cell-type positive only | 262 | 9.35 |
| **GTEx bulk positive only** | **78** | **2.78** |
| neither layer positive | 487 | 17.39 |

The 78 bulk-only positives are the candidates the two-halves Tier A requirement exists for: a
cell-type negative never overrides a bulk positive, because the expression may sit in a cell
type the single-cell reference does not sample. 31 candidates are unmeasured or have no
qualified units on the cell-type layer.

**1C — single-unit-positive sensitivity.** The approved rule (a single positive unit flags):

| min positive units | flagged | insufficient | eligible |
|---|---|---|---|
| **1 (approved)** | **2,314** | **447** | **40** |
| 2 | 2,242 | 476 | 83 |
| 3 | 2,219 | 490 | 92 |

Requiring two positive units would more than double the eligible set to 83. **The approved
one-unit rule is retained**: with nine donors, requiring corroboration turns a single genuine
positive donor into clearance, which inverts the gate's purpose. The sensitivity is reported so
the cost of that choice is visible.

**1D — the 40 preserved.** All 40 clear **16 of 16** required Tier A compartments as
`negative_adequate`, each with **2 reported supporting shortfalls** (never blocking). Max GTEx
organ median TPM across the 40: **0.000–0.993**, all below the 1.0 threshold. Max qualified
normal single-cell detection fraction: **0.023–0.098**, all below 0.10. HSC: 9 qualified donors,
`cleared_provisional` for all 40 — **the pilot's nine-donor bound, never production clearance.**

**Benchmark and control outcomes against the frozen expectations:**

| Gene | tumour signal | localization | liability | frozen outcome |
|---|---|---|---|---|
| LRRC15 | `low` — **failure** | `not_detected` — **failure** | eligible | consistent |
| FOLR1 | `low` — **failure** | `not_detected` — **failure** | flagged | consistent |
| CD276 | `moderate` — **failure** | `shared` — **failure** | flagged | consistent |
| ERBB2 | `low` — **failure** | `not_detected` — **failure** | flagged | consistent |
| ALPL | `moderate` | `mixed` | flagged | **assay-scope check only** — gene-level RNA cannot resolve the isoform, scored as recovery neither way |

**0 of 4 scoreable benchmarks** meet their frozen tumour expectations. All four meet their
liability expectation. **5 of 5 stromal controls** behave as prespecified
(`nonmalignant_dominant` or `not_detected`); **6 of 6 liability controls** recovered (CD34,
NPHS1, AGER, ASGR1, CACNA1C, PDGFRB all flagged in their intended compartment). The frozen file
prespecified LRRC15's localization failure verbatim.

---

## 11. Integrated evidence outputs (item 10)

`integrated_pilot_candidate_evidence.tsv.gz` — **exactly 2,801 rows**, 58 fields, asserted
against the candidate universe. GD2 proxies are **not** in it; they and the benchmark/control
genes have their own records in `integrated_pilot_proxy_and_control_evidence.tsv` (18 genes,
with `in_surfaceome_candidate_table` saying which situation each is in, and the proxies flagged
`never_ranked_against_protein_candidates`). Coverage census in
`integrated_pilot_coverage_census.tsv`.

Every distinction is an explicit value, not an absence:

| Field | Values | n |
|---|---|---|
| liability decision | flagged / insufficient / eligible | 2,314 / 447 / 40 |
| feature availability | measured_by_assay / unmeasured_absent_from_reference | 2,687 / 114 |
| observed state | meets threshold / below threshold / **undetected** / unmeasured | 884 / 1,401 / **402** / 114 |
| tumour signal | not_detected / low / moderate / high_malignant / unmeasured | 1,803 / 646 / 219 / **19** / 114 |
| localization | not_detected / mixed / nonmal_dominant / shared / not_assessable / **restricted** / **enriched** | 2,095 / 215 / 212 / 143 / 114 / **20** / **2** |
| protein evidence | rna_only / measured_ADT_unqualified | 2,687 / 114 |
| Tier B bone_MSC | negative_inadequate / positive / unmeasured | 2,131 / 563 / 107 |
| **Tier B is a qualified negative** | — | **0 of 2,801** |
| HSC | cleared_provisional / flagged / insufficient | 2,203 / 491 / 107 |
| **extracellular topology** | unavailable_uniprot_topology_not_ingested | **2,801**, `is_biological_failure = False` |
| GSE21257 bulk | measured / unmapped_on_gpl10295 | 2,615 / 186 |
| evaluable patients | 11 of 11; non-evaluable: **none** | |

GD2 proxies: B4GALNT1 and ST8SIA1 both `low` tumour signal, bulk prevalence 0.604 and 0.774.
These are **synthesis enzymes, not the antigen**; enzyme transcript level does not establish
surface ganglioside density.

---

## 12. Scoring and the methodological revision (item 11)

**No composite ranking was computed.** Two preconditions are unmet: no eligibility definition is
approved, and the set that would be ranked is empty. A future specification is written in
`docs/future_scoring_specification.md` — eligibility as a gate, five components each reported
beside the total, percentile normalization (no percentiles below 20 eligible candidates),
proposed weights marked as requiring approval, mandatory weight sensitivity, no imputation of a
missing component, and **two rankings published side by side** (bone-blind and bone-adjusted).
**No weight in it was applied to anything.**

**Assessment: a methodological revision is not justified now, and the permitted revision stays
unspent.** Full argument in `docs/methodological_revision_assessment.md`. In short:

- **Candidate problem 1 — is `high_malignant` attainable at 10x depth?** The downsampling
  experiment shows the metric is causally depth-sensitive within patient. But it runs in one
  direction only; depth is not sufficient (BC17 is deepest and LRRC15 is 0.114 there); and
  there is **no external anchor** for what detection fraction corresponds to adequate surface
  density. Lowering the threshold would replace a stated heuristic with an unstated one, and
  the genes it would rescue are the benchmarks. **Not a supported defect.**
- **Candidate problem 2 — the localization estimand excludes mesenchymal cells from the
  non-malignant group by construction.** This **is** independently supported, and is structural
  rather than a fact about any gene. But fixing it needs a population this pilot cannot
  identify: a CNV-negative mesenchymal reference validated independently of the CNV rule, or a
  pediatric growing-bone reference. **Real, but not fixable with the available evidence** — so
  spending the single permitted revision on it would exhaust the budget without solving it.
  Recorded as the estimand's stated scope, with the continuous enrichment ratios promoted to a
  required output beside every categorical call.

Explicitly not proposed: any threshold relaxation, any reclassification, patient-subset
targeting as a replacement objective, and any claim of therapeutic suitability or clinical
unsafety.

---

## 13. Limitations that remain

- **Bone.** No reference covers the growing metaphysis or growth plate — the actual site of
  origin. Tier B bone_MSC is `negative_inadequate` for 2,131 candidates and a **qualified
  negative for none**; the pediatric atlas measured these genes in 7 qualified donors but the
  MSC cell counts are too small for an adequate negative. GSE253355 is elderly osteoarthritic
  femoral head and its bias cuts against safety.
- **HSC.** Nine atlas donors, `cleared_provisional` only. Production requires 5 qualified
  donors **per source**; GSE245108 has 8/8 healthy donors and is not ingested here.
- **Extracellular topology.** UNAVAILABLE for all 2,801 candidates. Not a biological failure
  and not scored as one.
- **Protein.** 2,687 candidates are `rna_only`; the 114 on the atlas ADT panel are
  `measured_ADT_unqualified` because no antibody has a passing positive control in this pilot.
  **The CAR binds protein, and this pipeline scores RNA.**
- **Annotation.** Substantially embedding-dependent (Harmony: 64.5% agreement). The primary
  clustering runs on an uncorrected PCA.
- **Classification.** The malignant/non-malignant separation is **partly enforced by the
  classifier**: the rule defines immune, endothelial and osteoclast lineages as non-malignant at
  low CNV burden, so the clean separation is substantially a property of the rule. Reference
  flatness (max deviation 0.0038) is consistent with a clean reference but does not rule out
  malignant contamination, because inferCNV centres observations on the reference.
- **Cohort.** 11 patients, **all post-chemotherapy** (2–6 preoperative cycles) — no
  treatment-naive sample, so treatment-stratified claims are impossible. Subgroups are 7
  conventional / 3 chondroblastic / 1 intraosseous and 7 primary / 2 lung metastasis / 2
  recurrent; no test is performed at these sizes.
- **Glycolipid blind spot.** GD2 and other carbohydrate or glycoform-restricted epitopes are
  structurally invisible to an RNA surfaceome method.
- **Bulk.** GSE21257's relative threshold is unstable near the array background floor; 52.3% of
  probes carry no gene-level evidence.

---

## 14. Proposed production-phase priorities

1. **A pediatric growing-bone / growth-plate single-cell reference.** **SCOPED 2026-12-02**
   (`docs/pediatric_bone_reference_scoping.md`): pubertal open-physis human growth-plate data
   **does exist** — GSE288028 (single-cell, cartilage-focused, ~4 donors) and GSE246390 (bulk
   biopsies from children, which could fill the organ-level bone bulk half GTEx lacks). Not
   acquired. The binding constraint is that no dataset carries both growth-plate chondrocytes
   and metaphyseal osteoblasts at donor counts near the production floor. Highest-value
   *scientific* search, but it serves **two separate uses that must be judged separately**, and
   an earlier draft of this section wrongly merged them:

   **(a) Bone liability coverage at the site of origin.** A healthy, anatomically and
   age-appropriate reference does deliver this directly. It replaces the elderly-OA femoral-head
   comparator whose direction of bias cuts against safety, and it is the only
   way to assess a bone-lineage antigen against the tissue osteosarcoma actually arises from.
   This use is well founded — **but it is conditional on sampling, not on donor age.** Pediatric
   age alone does not establish coverage of the growing metaphysis or growth plate; the pediatric
   marrow atlas already demonstrates the two coming apart, since it is age-matched and still does
   not cover the site of origin. A candidate dataset is therefore screened on **anatomy first**,
   in this order, before anything else about it is considered:

   1. **Anatomical site sampled** — does the dissection include the metaphysis or physis, or only
      diaphysis, epiphysis, marrow aspirate or articular surface?
   2. **Cell populations recovered** — are growth-plate chondrocytes (resting/proliferative/
      hypertrophic zones) and metaphyseal osteoblasts actually present and annotated, at counts
      that can carry a detection-fraction denominator, or are they lost to dissociation?
   3. **Skeletal maturity** — open physis at collection, which is what "growing" means here, and
      is not implied by chronological age.
   4. Only then: donor count, protocol compatibility, licence and access terms.

   A dataset failing (1) or (2) does not improve site-of-origin coverage whatever its donor ages,
   and should not be acquired on that justification.

   **(b) An external non-malignant mesenchymal comparator for the localization estimand.** This
   use is **weaker than previously stated here.** The defect in the estimand is that the
   non-malignant group excludes mesenchymal cells by construction, leaving 24,056 indeterminate
   cells in the tumour biopsies unresolved. An external healthy reference **cannot label those
   cells.** It supplies a comparator distribution — one can ask whether a candidate's expression
   in indeterminate cells sits closer to healthy mesenchymal tissue or to called malignant cells
   — which is suggestive, not a classification, and it inherits every cross-dataset confound
   (protocol, chemistry, depth, dissociation) on top of the question it is being asked to settle.
   Resolving which biopsy cells are non-malignant needs evidence *within* the biopsy: deeper or
   orthogonal malignancy calling, not an external atlas.

   So this reference should be acquired on the strength of (a), with (b) treated as a secondary,
   explicitly bounded use. **It does not, on its own, fix the one methodological problem this
   pilot could identify but not fix** — an earlier version of this sentence claimed it did.
2. ~~**Ingest UniProt topology**~~ — **DONE 2026-12-02** (`scripts/phase1b/uniprot_topology.py`).
   88.0% of candidates carry extracellular evidence, but only 245 of 2,340 TOPO_DOM annotations
   are experimental. **New finding: 14 of the 40 gate survivors have an ectodomain under 50
   residues, including CCKAR** — one of only two candidates meeting the tumour detection
   threshold. Original wording: so extracellular accessibility becomes an evidence state rather
   than a blank for all 2,801 candidates.
3. **Qualified protein evidence** — GSE245108's 132-antibody CITE-seq panel with documented
   positive controls, keeping Infinity Flow imputed protein in its own tier and never merged
   with measured ADT.
4. ~~**Production HSC clearance**~~ — **DONE 2026-12-02**
   (`docs/hsc_label_mapping.md`, `scripts/phase1b/hsc_production_decision.py`). All 40 clear at
   production standard; the provisional caveat is removed. 126 genes that the atlas alone
   cleared are flagged once the second source is consulted. A two-source `cleared` outcome is
   **not** age-matched clearance: every GSE245108 donor is 21–34. Original wording: at 5
   qualified donors per source across the atlas and
   GSE245108, replacing the provisional nine-donor pilot bound.
5. **Expand the normal single-cell reference** so the 447 `insufficient_evidence` candidates and
   the 78 bulk-only positives can be resolved rather than left unassessable.
6. **Freeze the production scoring contract** after items 1–5, then apply
   `docs/future_scoring_specification.md` with owner-approved weights.
7. **GSE16091** opens only after the final configuration is recorded, and substantiates **bulk
   expression replication only** — not localization, not the gate.

Deferred with reason: TARGET-OS and GSE39058 (the latter FFPE and the weakest of the three bulk
cohorts), DepMap/CCLE (small osteosarcoma panel, weak evidence), HPA, the dashboard.

---

## 15. Reproducibility

```bash
# the corrections and sensitivity analyses, in dependency order
scripts/phase1b/run_phase1b_corrections.sh

# or individually
python3 -I scripts/phase1b/full_feature_evidence.py            . data/interim/phase1b
python3 -I scripts/phase1b/denominator_reconciliation.py       . data/interim/phase1b
python3 -I scripts/phase1b/benchmark_investigation.py          . data/interim/phase1b
python3 -I scripts/phase1b/depth_downsampling.py               . data/interim/phase1b
python3 -I scripts/phase1b/scdblfinder_export.py               . data/interim/phase1b
Rscript     scripts/phase1b/run_scdblfinder.R                    data/interim/phase1b
python3 -I scripts/phase1b/scdblfinder_sensitivity.py          . data/interim/phase1b
python3 -I scripts/phase1b/scdbl_targeted_rerun_export.py      . data/interim/phase1b
bash        scripts/phase1b/run_scdbl_infercnv.sh
python3 -I scripts/phase1b/scdbl_propagated_sensitivity.py     . data/interim/phase1b
python3 -I scripts/phase1b/classification_downstream_sensitivity.py . data/interim/phase1b
python3 -I scripts/phase1b/leave_marker_out_sensitivity.py     . data/interim/phase1b
python3 -I scripts/phase1b/localization_bounds.py              . data/interim/phase1b
python3 -I scripts/phase1b/gse21257_bulk.py                    . data/interim/phase1b
python3 -I scripts/phase1b/harmony_annotation_sensitivity.py   . data/interim/phase1b
python3 -I scripts/phase1b/integrated_pilot_evidence.py        . data/interim/phase1b
python3 -I scripts/phase1b/eligible40_attrition.py             . data/interim/phase1b

# manifests: verify published snapshots, write only new ones
python3 -I scripts/phase1b/make_manifest.py data/interim/phase1b
python3 -I scripts/phase1b/make_manifest.py data/interim/phase1b --verify-only   # exit 1 on drift

PYTHONPATH=src python3 -m pytest tests/ -q     # 162 passed
```

Environments: `~/miniforge3/envs/osarc-cart` (Python 3.12, scanpy 1.10.4, anndata 0.10.9,
numpy 1.26.4, sklearn 1.9.1, harmonypy 2.1.0) and `~/miniforge3/envs/osarc-infercnv`
(inferCNV 1.26.0, scDblFinder 1.24.10, BiocParallel 1.44.0).

### Artifacts and checksums

| Manifest | files | role |
|---|---|---|
| `TUMOR_PHASE_MANIFEST.txt` | 34 | the **primary** tumour analysis — **all 34 re-verified, unchanged** |
| `FULL_FEATURE_MANIFEST.txt` | 4 | the corrected full-feature evidence; supersedes one v1 entry |
| `SENSITIVITY_MANIFEST.txt` | 7 | the v1 snapshot, **preserved** for the superseded values |
| `SENSITIVITY_MANIFEST_v2.txt` | 32 | the sensitivity analyses; supersedes 5 v1 entries, with the reason recorded |
| `INTEGRATED_PILOT_MANIFEST.txt` | 13 | the final integrated results; supersedes 2 v1 entries |

`make_manifest.sh` is **removed**: it rewrote every manifest with a fresh timestamp on each run,
so a published snapshot could be replaced without trace. `make_manifest.py` verifies every
existing manifest file by file, **refuses to overwrite** one, and writes only manifests that do
not yet exist; a superseding snapshot is an explicitly versioned file whose header states what
it supersedes and why. Drift is reported loudly with the file named. A test asserts the primary
tumour-phase manifest still verifies exactly, and that any drift from a published manifest is
covered by a superseding one.

Large matrices, inferCNV objects, H5ADs, cell-level intermediates and logs are gitignored
(≈ 1.5 GB of new intermediates stay out of Git); 5.1 MB over 136 files would be added.

### Tests

**162 passed.** New regression coverage: full feature availability (identical across all 11
archives; the 452 carry real evidence), candidate denominator reconciliation under the corrected
taxonomy, the availability↔expression distinction, missing-never-recorded-as-undetected (both
directions), per-patient classification sensitivity with propagated consensus, complete
integrated evidence coverage (exactly 2,801 rows; proxies separate), the two disjoint sets of
114, localization scenarios reporting continuous evidence, GSE21257's 53 samples and threshold
ordering, the GSE16091 holdout still untouched, and manifest integrity including a regression
test for the overwriting defect.

**Late correction to the verifier itself (2026-11-28).** `make_manifest.py` took `sys.argv[1]`
as the output directory, so invoking it as `make_manifest.py --verify-only` — without the
directory — set the output directory to the literal string `--verify-only`, found no manifests
there, reported no drift and **exited 0 on a tree it had not checked**. Silent success is the
one failure mode a verifier may not have, so the argument parse now ignores flags when picking
the positional directory and refuses a directory that does not exist. The documented invocation
in §15 always passed the directory explicitly and was never affected, and no reported hash came
from the broken path. Re-verified after the fix: FULL_FEATURE 4/4 OK, INTEGRATED_PILOT 13/13 OK,
SENSITIVITY_MANIFEST_v2 32/32 OK, **TUMOR_PHASE_MANIFEST 34/34 OK**, and SENSITIVITY_MANIFEST v1
with its six documented, superseded drifted entries — exit 1, as it must be.

---

## 16. Commit boundary — for the project owner

Git is the owner's. Nothing was staged, committed or pushed. Proposed:

```
git add -A && git commit -m "$(cat <<'EOF'
Phase 1b: correct tumour feature-availability semantics, complete the sensitivity programme

Implementation correction (not a threshold revision): gene measurement availability is now
recorded separately from observed expression. Of the 566 candidates absent from the filtered
tumour matrix, 114 are absent from the CellRanger reference and genuinely unmeasured, while
452 were measured and removed by the >=3-cell preprocessing filter. Their evidence is
recovered from the per-patient QC caches (374 measured_undetected, 78 below threshold, 0
reaching the threshold), so the correction changes the semantics and no call. Feature
availability verified identical across all 11 patient archives. All 40 liability-eligible
candidates were measured by the assay; the earlier "23 measurable" figure is superseded.

Completed sensitivity programme, none of which moves a primary call: scDblFinder as an
independent doublet method (10,734 vs 3,578 Scrublet; exclusion sensitivity plus targeted
inferCNV reruns for the two patients meeting prespecified propagation criteria); downstream
classification sensitivity with high-burden consensus membership propagated per variant;
leave-marker-out for PECAM1/CDH5/CALCR (0 of 28 clusters change); within-patient UMI
downsampling (detection falls 58-74% at the shallowest level, rescuing nothing); indeterminate
mesenchymal localization scenarios now reporting continuous enrichment ratios, which show
LRRC15 falling from 3.64x to 1.24x and CD276 from 1.61x to 1.24x against the frozen 2.0x
requirement; Harmony annotation sensitivity (64.5% lineage agreement, with 8.8% of cells
crossing a boundary that indicates over-correction); GSE21257 bulk across all 53
pre-chemotherapy biopsies.

Integrated outputs: a 2,801-row candidate evidence table with separate proxy and control
records, the coverage census, the updated 40-candidate evidence and attrition, and the
normal-tissue follow-up results with counts. The final exploratory candidate set is empty and
reported as the finding. Interpretations corrected per owner review: LRRC15 is not exclusively
a fibroblast gene (2,008 of 5,164 fibroblast-labelled cells are classified malignant),
pseudobulk CPM is library-size normalized rather than depth-insensitive, correlations are
associations over n=11, dropout alone does not explain the benchmark failures, and histology
annotations are restored from the approved clinical manifest.

Manifests are now immutable: make_manifest.py verifies published snapshots, refuses to
overwrite them, and records supersession in writing. No frozen configuration changed, no
threshold relaxed, and the one permitted methodological revision is not consumed. 161 tests
pass.

Co-Authored-By: Claude Opus 5 <noreply@anthropic.com>
EOF
)"
```

Run `git status` first: 5.1 MB over 136 files would be added, and `.gitignore` was extended to
keep the tumour caches, inferCNV objects, H5ADs, scDblFinder inputs and cell-level
intermediates out. Already-tracked evidence tables are deliberately **not** listed in
`.gitignore`, since an entry does not untrack a file.
