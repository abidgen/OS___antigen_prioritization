# Osteosarcoma CAR-T surface-antigen prioritization

A provenance-tracked framework for ranking cell-surface antigens in osteosarcoma as CAR-T
targets, in which on-target/off-tumour liability is a **hard gate evaluated before ranking**
rather than a weighted penalty.

**Status: Phase 1b pilot complete.** The pilot ran end to end on public data. The result is
below, before the methods, because it is the finding.

---

## Result

> **The final exploratory candidate set is empty.**
>
> Of 2,801 surfaceome candidates, 40 passed the normal-tissue liability gate. **Zero** reach
> moderate or high malignant tumour expression. **Zero** reach malignant-restricted or
> malignant-enriched localization. **No composite ranking was computed**, because there is no
> approved eligibility definition and no eligible set — so no weights were applied to anything.

An empty eligible set is a reported outcome of the design, not a failure of it, and it is not
grounds for relaxing a gate threshold. Relaxing the gate to populate a ranking would invert the
project's premise. The deliverables are therefore the **evidence table** and the **coverage
census**, both published here.

### Attrition over the 40 gate survivors

| Criterion | n of 40 |
|---|---|
| Measured by the GSE152048 assay | **40** |
| Any transcript detected in any called malignant cell | 24 |
| Meets the approved detection-fraction threshold (≥ 10% of called malignant cells) in ≥ 1 patient | **2** |
| Reaches `moderate` or `high_malignant` tumour expression | **0** |
| Reaches `malignant_restricted` or `malignant_enriched` localization | **0** |
| Extracellular evidence present (TOPO_DOM or GPI anchor) | **36** — *resolved 2026-12-02; see below* |
| …of which the ectodomain is < 50 residues | **14** — *structurally poor CAR targets* |
| Bone Tier B a qualified negative | 0 — *negative-inadequate in 7 atlas donors: not clearance, not a positive* |
| HSC cleared at production standard | **40** — *resolved 2026-12-02; see below* |

The two that meet the detection threshold in at least one patient are **LRRC15** and **CCKAR**.
Neither clears the localization axis.

### Why is it empty — is the threshold too strict, or is there nothing there?

**Neither. The threshold is attainable, but only by genes the safety gate excludes.** Tumour
abundance and normal-tissue selectivity are anti-correlated across the surfaceome, and in this
cohort their intersection is empty.

| median malignant detection fraction | eligible | flagged | insufficient | % eligible |
|---|---|---|---|---|
| ~0 | **38** | 917 | 374 | 2.9% |
| 0.001–0.01 | 1 | 497 | 3 | 0.2% |
| 0.01–0.05 | 0 | 439 | 0 | 0.0% |
| 0.05–0.10 | **1** (LRRC15) | 179 | 0 | 0.6% |
| 0.10–0.25 | 0 | 158 | 0 | **0.0%** |
| 0.25–0.50 | 0 | 61 | 0 | **0.0%** |
| ≥ 0.50 | 0 | 19 | 0 | **0.0%** |

238 of 2,687 measured candidates clear the `moderate` floor and 19 reach `high_malignant`, so
the bar is reachable. (The table covers the 2,687 measured candidates; 114 are unmeasured, and
the two GD2 synthesis-enzyme proxies are excluded by design, since they are never ranked against
protein candidates.) **Every one of those 238 is `flagged`.** The top of the distribution is
`CD63` 0.96, `HLA-A` 0.84, `ITM2B` 0.83, `HLA-B` 0.80, `LY6E` 0.78, `SDC2` 0.76, `ITGB1` 0.71 —
tetraspanins, MHC class I, integrins, syndecans. They are abundant in osteosarcoma cells because
they are abundant in every cell, which is exactly why the gate excludes them. Conversely 38 of
the 40 gate survivors sit at ~0 detection: galanin receptors, `ZACN`, `ADRB3`, `ATP4B`, `AMIGO3`,
`IL9R` — receptors that are selective in large part because they are barely transcribed anywhere,
tumour included.

**The two criteria are not independent.** Spearman correlation between a candidate's malignant
detection fraction and the number of Tier A normal compartments it triggers is **ρ = 0.830
(p ≈ 0)**, and the gradient is monotone: candidates at ~0 tumour detection trigger 4.2 of the 24
assayed compartments on average, while those at ≥ 0.50 trigger **22.9 of 24**.

| tumour detection | n | mean Tier A compartments triggered (of 24) | % flagged |
|---|---|---|---|
| ~0 | 1,329 | 4.18 | 69.0% |
| 0.001–0.01 | 501 | 11.13 | 99.2% |
| 0.01–0.05 | 439 | 16.62 | 100% |
| 0.05–0.10 | 180 | 19.99 | 99.4% |
| 0.10–0.25 | 158 | 20.81 | 100% |
| 0.25–0.50 | 61 | 21.95 | 100% |
| ≥ 0.50 | 19 | **22.89** | 100% |

So the tumour axis and the liability gate are not two separate criteria that happen to conflict:
both are driven by **expression breadth**, and the cutoffs are reading the same underlying
quantity twice. **Relaxing the tumour threshold would not produce a usable candidate; it would
admit housekeeping surface proteins that the gate then removes anyway.** A candidate can only
pass both by sitting in the sparse off-diagonal — broadly expressed in tumour, narrowly expressed
in normal tissue. In this cohort that region is empty.

**Caveat, unresolved by these data.** Every detection fraction here depends on transcript
abundance and sequencing depth, so part of that correlation may be shared **detectability**
rather than shared biology — an abundant transcript is easier to detect everywhere, tumour and
normal alike. Within-patient downsampling drops detection 58–74% at the shallowest level, so the
measurement floor is real. Separating shared biology from shared detectability needs
protein-level evidence on patient tissue, which no in-scope dataset provides. The empty set is
therefore firmly established as an **outcome**; its **mechanism** is established only up to this
ambiguity.

**The one real exception is LRRC15, and it misses for a different reason — between-patient
heterogeneity, not magnitude:**

```
BC21 65.0%   BC6 25.5%   BC22 23.1%   BC5 15.9%   BC17 11.4%   <- 5 of 11 patients >= 10%
BC20  5.2%   BC11 4.6%   BC16  3.6%   BC10 2.3%   BC3  2.3%   BC2 0.0%
median = 5.15% (BC20), which falls in the valley between the two modes
```

LRRC15 is not weakly expressed. It reaches >= 10% of called malignant cells in 5 of 11 patients
and is near-absent in the other 6, so the median describes neither group. The frozen criterion
summarises patients by their median, which is the right statistic for a uniform target and the
wrong summary for one that splits. That is an **estimand** choice, not a threshold-strictness
problem, and patient-subset targeting is not adopted here as a replacement objective.

**What this does not establish.** With 11 patients a 5/6 split does **not** establish two
biological subgroups, and an RNA detection fraction does not establish surface-protein density.
The diagnostic shows where the intersection became empty; it does not show that either rule is
well calibrated, nor that no viable osteosarcoma surface target exists. LRRC15 is nonetheless the single gene that is both gate-eligible and non-trivially
expressed — **20x above the next gate survivor** (0.0515 vs 0.0026) — which is the framework
isolating a known preclinical target on evidence, without being tuned to do so.

---

## Benchmark recovery, reported honestly

Five published osteosarcoma CAR-T targets were prespecified with expected outcomes and **frozen
before any scoring ran**. Each reports three axes — tumour signal, localization, liability state
— which are never collapsed into a single recovery percentage. Rank is descriptive only and
carries no expectation.

| Target | Gene | Tumour signal | Localization | Liability state | Verdict |
|---|---|---|---|---|---|
| LRRC15 | `LRRC15` | `low` ❌ | `not_detected` ❌ | `eligible_for_exploratory_ranking` ✓ | **tumour axes fail** |
| B7-H3 | `CD276` | `moderate` ❌ | `shared` ❌ | `flagged` ✓ | **tumour axes fail** |
| FOLR1 | `FOLR1` | `low` ❌ | `not_detected` ❌ | `flagged` ✓ | **tumour axes fail** |
| HER2 | `ERBB2` | `low` ❌ | `not_detected` ❌ | **`flagged` ✓ as prespecified** | **tumour axes fail** |
| ALPL-1 | `ALPL` | `moderate` | `mixed` | `flagged` | **assay-scope check only** |

**All four scoreable benchmarks fail their primary tumour axes.** ALPL scores as recovery
neither way: the published target is an isoform and gene-level RNA cannot resolve it, so neither
a hit nor a miss says anything about ranking quality.

**What did work.** The liability half of the framework behaved as prespecified:

- **6 of 6 liability controls recovered** — `CD34` (marrow HSC), `NPHS1` (kidney podocyte),
  `AGER` (lung AT1), `ASGR1` (liver hepatocyte), `CACNA1C` (cardiomyocyte), `PDGFRB` (brain
  pericyte) were all `flagged`.
- **HER2 was `flagged` as predicted**, on normal lung and other Tier A evidence — the one
  benchmark whose expected outcome was exclusion rather than eligibility.
- **5 of 5 stromal controls consistent** — `PTPRC`, `CD163`, `CDH5`, `PECAM1` all
  `nonmalignant_dominant`, `CALCR` `not_detected`. A stroma-restricted gene ranking well would
  have been a failure signal; none did.

So the gate discriminates. The failures are concentrated on the **tumour** axes, and the pilot's
own diagnosis is that the magnitude threshold is stipulated rather than externally anchored —
see *Limitations*.

### The single permitted methodological revision is **unspent**

Benchmark policy allows exactly one documented revision, with the original failures published
alongside any revised result. It was **not** consumed. Failure of known targets is not by itself
grounds for revision, and a revision that would rescue the benchmarks by relaxing the very
threshold they fail cannot be distinguished from tuning. The reasoning is recorded in
`docs/methodological_revision_assessment.md`.

### Decision packets — the six published targets this gate excludes

`results/decision_packets/` carries a one-page packet per gene. The deliverable asks for packets
on the top candidates; the exploratory set is empty, so the externally published signature
supplies the subjects instead, and those packets carry real content: a target someone nominated,
with the normal-tissue evidence that argues against it, laid out so a reader can disagree with
any single line. Each has a *How to disagree with this decision* section.

**None of them claims a published target is unsafe.** A flag is a statement about RNA in a normal
compartment at a chosen threshold, not a toxicity prediction.

One result in there is uncomfortable and is reported rather than smoothed over: **`LRRC15`, the
one gene of the nine this gate does not exclude, has a lower malignant-enrichment ratio (1.71×)
than four of the six it does** (`MXRA8` 5.05×, `PTH1R` 5.54×, `RHBDL2` 3.66×, `CLMP` 3.27×). The
survivor is not the strongest candidate on the tumour axis — it is the one that is clean on
liability. That is what a gate does.

### Extracellular topology, resolved from UniProt (2026-12-02)

The pilot reported accessibility as `unavailable` for all 2,801. It is now an evidence state,
from 20,429 reviewed human UniProt entries (`scripts/phase1b/uniprot_topology.py`).

| Topology state | n |
|---|---|
| `extracellular_domain_annotated` | 2,340 |
| `extracellular_gpi_anchored` | 126 |
| `membrane_no_extracellular_domain_annotated` | 313 |
| `no_extracellular_topology_annotated` | 11 |
| `unavailable_no_reviewed_uniprot_entry` | 7 |
| `secreted_not_membrane_anchored` | 4 |

**88.0% carry extracellular evidence — but only 245 of those 2,340 TOPO_DOM annotations are
experimental.** 2,085 are matches to a sequence model. So "topology confirmed" is, for the most
part, computational prediction rather than measurement, and it is recorded that way rather than
as a single boolean.

GPI anchors are handled separately on purpose: a GPI-anchored protein has no transmembrane
TOPO_DOM, so a TOPO_DOM-only rule would classify **ALPL** — this project's own benchmark target,
and a clinical-stage CAR target — as non-extracellular. Both ALPL and FOLR1 are correctly
`extracellular_gpi_anchored`.

**A new structural finding about the gate survivors.** 36 of the 40 carry extracellular evidence,
but **14 have a maximum ectodomain under 50 residues**: `ADRB3`, `CCKAR`, `CCR8`, `GALR2`,
`GALR3`, `GHSR`, `GPR33`, `KCNG4`, `MC2R`, `MTNR1B`, `OR52N2`, `RHO`, `TAS2R8`, `TAS2R9` — GPCRs
and taste/odorant receptors whose extracellular face is a few short loops. These are poor CAR
targets on structural grounds alone, independently of expression. **`CCKAR` is one of only two
candidates that met the tumour detection threshold**, and it is in this list.

That compounds the empty-set result rather than softening it: relaxing the tumour threshold
would promote candidates that are also structurally implausible. Topology is **not** part of the
gate, and an annotated extracellular region is not a demonstration that a CAR can bind — epitope
accessibility, glycosylation and surface density remain out of scope.

### HSC clearance, resolved at production standard (2026-12-02)

The pilot cleared all 40 on the **pediatric atlas alone** — one source, nine donors, every
decision `cleared_provisional` under the approved staged bound. The approved two-source
production rule (`hsc.production`: atlas **and** GSE245108, five qualified donors per source,
both must clear) had never been exercised. It has now been, using the already-written
`production_decision()` and unmodified contract tables.

The cross-study label mapping was fixed in writing **before** any GSE245108 expression was read
(`docs/hsc_label_mapping.md`), so the definition of "HSC" could not be chosen against the result.

| atlas ↓ / GSE245108 → | `negative_adequate` | `positive` | `unmeasured` |
|---|---|---|---|
| **`negative_adequate`** | 2,077 → `cleared` | **126 → `flagged`** | 0 |
| **`positive`** | 26 → `flagged` | 465 → `flagged` | 0 |
| **`unmeasured`** | 0 | 0 | 107 → `insufficient_evidence` |

**All 40 gate survivors clear; none moves.** The provisional caveat on them is removed.

**The rule is not ceremonial.** 126 genes that the atlas alone cleared are flagged once the
second source is consulted — a single-source HSC call would have passed every one of them. A
further 26 are atlas-positive but GSE245108-negative, and flag conservatively with the
discordance recorded. Both sources measure the same 2,694 of 2,801 candidates; the other 107 are
unmeasured in both and stay `insufficient_evidence`, never an implied zero.

**What this does not establish.** A two-source `cleared` outcome is **not age-matched
clearance**. Every GSE245108 donor is 21–34, so the second source adds donor count and protocol
diversity, not pediatric coverage — the youngest-patient evidence still rests on the atlas's nine
donors alone. Reproduce with `scripts/phase1b/gse245108_marrow_evidence.py` then
`scripts/phase1b/hsc_production_decision.py`.

---

## External check: an independently published target list, through this gate

The strongest available test of whether this framework does anything a conventional analysis
would not. Moquin-Beaudry et al. applied spatial transcriptomics to 26 osteosarcoma specimens,
found 306 of 3,545 surface genes enriched in cancer versus stromal regions, and curated a
**nine-gene theranostic signature** (*Nat Commun* 2026, GSE293065,
[doi:10.1038/s41467-026-74603-x](https://doi.org/10.1038/s41467-026-74603-x), via PubMed/PMC).
Running their nine genes through this pilot's Tier A liability gate:

| Their signature gene | This gate | Tier A compartments triggered | Organs | Malignant detection here |
|---|---|---|---|---|
| MXRA8 | `flagged` | 14 | brain, heart, kidney, liver, lung | 0.690 `high_malignant` |
| MMP14 | `flagged` | 19 | brain, heart, kidney, liver, lung | 0.486 `moderate` |
| PTH1R | `flagged` | 15 | brain, heart, kidney, liver, lung | 0.357 `moderate` |
| ANKH | `flagged` | **24 of 24** | brain, heart, kidney, liver, lung | 0.240 `moderate` |
| CLMP | `flagged` | 12 | brain, heart, kidney, lung | 0.224 `moderate` |
| RHBDL2 | `flagged` | 13 | brain | 0.164 `moderate` |
| **LRRC15** | **`eligible`** | **0** | — | 0.052 `low` |
| FRMD6, IFITM5 | not in the Bausch-Fluck surfaceome | — | — | — |

**Six of the seven assessable genes are flagged**, and across their broader 18-gene curated list
11 of 12 assessable are flagged. All six clear this pilot's tumour detection floor — they are not
missed by the tumour axis, they are removed by the gate.

The two analyses are not in conflict: "cancer-enriched versus stroma" is measured *within* the
tumour and is a different estimand from normal-tissue liability. That study states the gap itself:
its normal-tissue check is a GTEx multi-gene lookup, *"which does not include a normal bone tissue
reference."* This pilot supplies the half that analysis lacked.

**This reframes the empty result.** It is not a failure to find candidates; it is the rejection of
candidates a liability-blind analysis nominates. And the one gene of theirs that survives the gate
— LRRC15, 0 of 24 compartments — is independently this pilot's single near-miss and the one with
existing preclinical CAR-T work: convergence across two cohorts, two modalities and two methods.

**Independence, checked.** GSE293065 is 26 specimens with no donor overlap with this project's
GSE152048 cohort, so the comparison is genuine external evidence rather than one observation
counted twice. For contrast, a separate 2026 preprint (SPARC, a trajectory-inference method)
analyses **GSE152048 itself** alongside GSE293065, so its human results would *not* be
independent of this pilot and must never be reported as replication of them. Its own novel data
— paired mouse osteosarcoma scRNA-seq (GSE343530) and a patient-derived Visium HD dataset
(GSE343536) — is embargoed and not public at the time of writing.

**What it does not show.** Nothing here establishes that those six genes are unsafe in patients,
or that LRRC15 is safe. A Tier A flag is a measured normal-tissue expression signal above
threshold, not a clinical claim. Only gene symbols were taken from the publication; none of its
data was ingested or reanalysed. Reproduce with
`scripts/phase1b/external_signature_comparison.py`.

---

## Interactive view

`results/candidate_landscape.html` — **open it directly in a browser, no server required.**
All 2,687 measured candidates, tumour expression on x, Tier A compartments on y, coloured by
gate decision, with the published nine circled and labelled.

The figure shades the region a viable CAR-T candidate would occupy — abundant in malignant
cells, clean on liability — and **that region contains zero candidates of any decision class.**
The two axes rise together because both read expression breadth, which is why moving the
threshold line does not create a point in the box. `app/dashboard.py --serve` runs the Dash
version with filters; the script asserts the empty-region claim before writing, so the figure
cannot silently contradict its own caption.

## Coverage census

Every one of the 2,801 candidates reached a decision state. `insufficient_evidence` is **not a
pass**: a candidate never reaches the ranking by virtue of never having been tested.

| Decision state | n | Share |
|---|---|---|
| `flagged` — Tier A expression above threshold in an assayed compartment | **2,314** | 82.6% |
| `insufficient_evidence` — a required compartment or organ was unassessable | **447** | 16.0% |
| `eligible_for_exploratory_ranking` | **40** | 1.4% |

**What drove exclusion** (organ level, candidates may trigger several): brain 1,721 · lung 1,499
· kidney 1,339 · heart 1,156 · liver 939.

**What drove `insufficient_evidence`** — one compartment dominates: `brain_oligodendrocyte`
blocks **366 of 447** (82%), then `brain_astrocyte` 67, `kidney_podocyte` 12,
`heart_endothelium` 1. Expanding the normal single-cell reference at those compartments is the
highest-yield way to shrink this bucket.

---

## What this project claims, and what it does not

**The contribution is methodological.** It is a systematic, provenance-tracked surfaceome
prioritization for osteosarcoma that integrates malignant-cell-restricted expression from
single-cell data, normal-tissue liability including bone and marrow lineages that bulk GTEx
cannot resolve, and antigen-negative-fraction structure for escape reasoning.

**It is not a target claim, and there is no wet-lab validation in scope.** Nothing here
establishes therapeutic suitability or clinical unsafety for any antigen, and no causal or
clinical claim is made.

### Why liability is a gate and not a weight

A weighted sum lets a strong tumour score offset an HSC finding — at *any* weight, including
1.0 — which makes a stated hard constraint into a soft penalty by construction. So the gate runs
**before** ranking and is never a term inside the score. Three states, with fixed precedence:
any measured Tier A positive → `flagged`; else any unassessable required compartment or organ →
`insufficient_evidence`; else eligible. Rules are total over every state combination, and the
test suite proves it by enumeration.

Two halves are required and neither substitutes for the other: **organ-level bulk GTEx** and
**cell-type single-cell**. A bulk negative never clears a rare cell type, because bulk averages
it away; a cell-type negative never overrides a bulk positive, because the expression may sit in
a cell type the reference does not sample — and that discordance is reported, not resolved
silently.

**A zero from a dataset that never measured a gene is missing, never evidence of absence.**

---

## Limitations

Read these as part of the result.

- **Tumour abundance and normal-tissue selectivity are anti-correlated, and the empty set is
  that structure rather than a calibration artefact.** Quantified above and reproducible with
  `scripts/phase1b/empty_set_diagnosis.py`. Relaxing the tumour threshold admits housekeeping
  surface proteins the gate then removes anyway, so the empty set does not yield to threshold
  choice. Whether a genuinely selective, genuinely abundant osteosarcoma surface antigen exists
  and this cohort simply misses it is **not settled by these data**.
- **No external anchor for the tumour magnitude threshold.** Deciding that a detection fraction
  below 0.50 is not "high" is a stipulation, not a measurement. Making it evaluable needs
  protein-level quantification on the same material, which no in-scope public dataset provides:
  39 of the 40 gate survivors are `rna_only`, and the one with measured protein evidence is
  unqualified.
- **The median across patients describes neither group when a target splits.** LRRC15 reaches
  >= 10% of malignant cells in 5 of 11 patients (best 65.0%) and is near-absent in the other 6,
  so its median falls between them and the gene is called `low`. Eleven patients cannot
  establish that this is two biological subgroups rather than sampling variation. The frozen
  criteria describe a uniform target. A patient-subset estimand would score it differently, and
  is deliberately **not** adopted here: it would be a change of primary objective, not a fix.
- **The localization estimand is incomplete by construction.** The non-malignant comparison
  group excludes mesenchymal cells, leaving 24,056 indeterminate cells unresolved. Categorical
  localization calls are therefore threshold-pinned for 22 of 23 measurable candidates, and the
  **continuous enrichment ratio** is the honest discriminator: LRRC15 falls 3.64× → 1.24× and
  CD276 1.61× → 1.24× across localization scenarios, against a 2.0× requirement. A healthy
  external reference cannot fix this — resembling healthy mesenchymal tissue is not evidence of
  being non-malignant, since osteosarcoma cells are themselves mesenchymal.
- **The growing-metaphysis / growth-plate gap at the site of origin.** There is no bone tissue
  in GTEx at all. The pediatric marrow atlas removes the *age* mismatch but does not cover the
  growing metaphysis, so the gap moves from "no bone" to "bone, but not the site of origin." It
  is not closed.
- **Elderly-osteoarthritic direction of bias.** The secondary bone reference is all femoral
  head, all osteoarthritis/DJD, ages 52–74 — close to the opposite biological state from a
  growing metaphysis. The bias **cuts against safety**: an antigen expressed in proliferating
  pediatric osteoblasts can look convincingly tumour-specific against that comparator.
- **Nine-donor bound on the primary normal reference.** *(Updated 2026-12-02: the two-source
  production rule has now been exercised and all 40 survivors `cleared`, so the pilot's
  `cleared_provisional` caveat is lifted.)* The bound itself remains: the second source
  (GSE245108) has eight donors all aged 21–34, so a two-source `cleared` outcome is **not**
  age-matched clearance and pediatric marrow coverage still rests on the atlas's nine donors.
- **Non-independence of the normal references.** The pediatric atlas consumes the secondary bone
  dataset as one of its own annotation inputs, so agreement on *cell identity* between them is
  one observation, not independent replication.
- **RNA–protein gap.** A CAR binds protein; this pipeline mostly scores RNA. Carried per
  candidate as `protein_evidence ∈ {measured_ADT, imputed_infinityflow, rna_only}`, never only
  as a global caveat. Imputed protein is never merged with measured.
- **Extracellular topology is mostly predicted, not measured.** *(Resolved 2026-12-02; this
  entry replaces "topology not ingested".)* 88.0% of candidates carry extracellular evidence,
  but only 245 of 2,340 TOPO_DOM annotations are experimental — 2,085 are sequence-model
  matches. An annotated extracellular region is not a demonstration that a CAR can bind:
  epitope accessibility, glycosylation and surface density remain out of scope. 14 of the 40
  gate survivors have an ectodomain under 50 residues.
- **GD2 and the glycolipid blind spot.** GD2 is a ganglioside, not a protein product, and an
  RNA surfaceome method cannot rank it. The synthesis enzymes `B4GALNT1` and `ST8SIA1` are
  scored in a separate, labelled file and **never ranked against protein candidates**; enzyme
  transcript level does not establish surface ganglioside density. The same blindness applies to
  carbohydrate antigens and isoform- or glycoform-restricted epitopes.
- **Eleven-patient single-cell bound.** Adequate for malignant-cell restriction and
  antigen-negative fraction; thin for subtype-stratified escape claims. Treatment-stratified
  claims are **impossible** — every patient in the cohort is post-chemotherapy, so there is no
  treatment-naive comparator.
- **Depth sensitivity is real and directional.** Within-patient UMI downsampling drops detection
  58–74% at the cohort's shallowest level. Going shallower rescues nothing, so dropout alone does
  not explain the benchmark failures.
- **Batch-correction sensitivity is the one analysis that moves a lot.** A Harmony embedding
  agrees with the primary annotation for only 64.5% of cells — but 8.8% of cells cross an
  immune↔mesenchymal boundary that is not biologically available, indicating over-correction.
  Reported as a limitation, not a reason to change method.
- **Bulk is not localization evidence.** A cross-cohort bulk comparison is descriptive only:
  LRRC15 is present in 98.1% of 53 bulk tumours while its malignant-cell detection fraction is
  0.052. That discordance is exactly what a bulk-only design misreads.

---

## Reproducing from scratch, step by step

Everything is public data and every number in this repository comes from a step below. Steps are
**idempotent**: downloads re-verify files already staged and never overwrite them, so an
interrupted run can simply be repeated.

**Before you start, two honest warnings.**

- **Disk and time.** The raw inputs are **~20 GB** (the pediatric bone-marrow atlas alone is
  15 GB) and derived intermediates another **~11 GB**. The single-cell steps are hours, not
  minutes. A full cold run is most of a day.
- **Two steps are stochastic.** inferCNV and scDblFinder are seeded but version-sensitive, so a
  genuine from-scratch run may not reproduce the published tables **byte for byte**. That is why
  checksum manifests are published: they pin what was actually computed. Scientific conclusions
  are robust to this — the sensitivity analyses in step 5 exist precisely to show which results
  depend on those calls — but do not expect identical hashes unless you skip to step 7.

### Step 0 — environment

```bash
mamba env create -f environment.yml
mamba activate osarc-cart
export OSARC_PY="$CONDA_PREFIX/bin/python"
export OSARC_RSCRIPT="$CONDA_PREFIX/bin/Rscript"
```

inferCNV and scDblFinder are **Bioconductor R packages installed into a separate environment**;
they are intentionally not in `environment.yml`, because pinning them alongside the Python stack
makes the solve unreliable. Steps 3 and 4 need them; every other step does not.

### Step 1 — fetch and verify the inputs (network, ~20 GB)

```bash
bash scripts/phase0b/run_all_phase0b.sh
```

Fetches GSE152048, GSE21257, GTEx v10, HGNC, GENCODE v32, the Bausch-Fluck surfaceome, the
Zenodo pediatric atlas and GSE245108, then runs the coverage and donor audits. GEO publishes no
checksums, so each download is integrity-checked by type (`gzip -t`, tar listing, HDF5
signature) before it is kept, and a sha256 plus an access line is recorded per file in
`data/raw/<accession>/`.

The UniProt topology reference is fetched separately (step 7 uses it):

```bash
# 20,429 reviewed human entries -> data/raw/uniprot/
#   see data/raw/uniprot/ACCESS_LOG.txt for the exact query URL and date
```

### Step 2 — the decision contract and its tests (fast, no network)

```bash
bash scripts/phase1/run_phase1.sh
```

Builds the executable Tier A contract and enumerates **every combination of evidence states** to
prove the precedence rules are total. Run this before anything expensive: if the contract does
not hold, nothing downstream means anything.

### Step 3 — malignant-cell calling (R, hours, stochastic)

```bash
bash scripts/phase1b/run_all_infercnv.sh      # inferCNV, per patient
bash scripts/phase1b/run_scdbl_infercnv.sh    # scDblFinder doublet calls
```

Copy-number-based malignant calls, not marker-based — osteosarcoma is copy-number chaotic, and
marker annotation alone would beg the question the pipeline is asking.

### Step 4 — the pilot through the liability gate

```bash
scripts/phase1b/run_phase1b.sh                # add --skip-atlas to reuse atlas_*.tsv
```

Steps 5–10 in dependency order: candidate universe → atlas export (R, needs the 6.1 GB RDS,
~5 min) → tumour ingestion validation → marrow donor evidence → Census compartment evidence
(**resumable**; caches per compartment) → GTEx organ evidence and threshold sensitivity →
the integrated Tier A gate and coverage census.

### Step 5 — corrections and sensitivity analyses

```bash
bash scripts/phase1b/run_phase1b_corrections.sh
```

Twelve items: full-feature tumour evidence, denominator reconciliation, within-patient depth
downsampling, pre-Scrublet cell export, classification-sensitivity propagation,
leave-marker-out circularity, indeterminate-mesenchymal localization scenarios, GSE21257 bulk,
Harmony annotation robustness, the integrated 2,801-candidate attrition, and manifest
verification.

### Step 6 — second-source marrow evidence and production HSC clearance

```bash
$OSARC_PY -I scripts/phase1b/gse245108_marrow_evidence.py \
    data/raw/GSE245108 data/interim/phase1b
$OSARC_PY -I scripts/phase1b/hsc_production_decision.py
```

The label mapping between the two marrow studies was **fixed in writing before any GSE245108
expression was read** (`docs/hsc_label_mapping.md`), so "HSC" could not be defined against the
result it produces.

### Step 7 — evidence layers, diagnosis and outputs (fast, deterministic)

```bash
$OSARC_PY -I scripts/phase1b/uniprot_topology.py \
    data/raw/uniprot/uniprot_human_reviewed_topology.tsv data/interim/phase1b
$OSARC_PY -I scripts/phase1b/empty_set_diagnosis.py
$OSARC_PY -I scripts/phase1b/external_signature_comparison.py
$OSARC_PY -I scripts/phase1b/production_reachability.py
$OSARC_PY -I scripts/phase1b/decision_packets.py
$OSARC_PY    app/dashboard.py                       # --serve for the Dash version
```

These read only committed tables, so they **are** byte-reproducible and are the right place to
start if you want to check the conclusions without a cold run.

### Step 8 — verify

```bash
PYTHONPATH=src python3 -m pytest tests/ -q      # 168 passed
$OSARC_PY -I scripts/phase1b/make_manifest.py data/interim/phase1b --verify-only
```

The verifier **exits 1 on a correct tree**: `SENSITIVITY_MANIFEST.txt` is superseded by its
`_v2` and its 6 drifted entries are the documented correction. Exit 0 would mean a published
snapshot had been silently rewritten. See `data/interim/phase1b/MANIFEST_README.md`.

Published checksum manifests are **immutable**. A correction is published as a new versioned
snapshot stating what it supersedes; the earlier one stays on disk.

### Layout

| Path | Contents |
|---|---|
| `config/` | frozen benchmark expectations, liability tiers, the executable decision contract |
| `src/scoring/` | the gate, HSC rules, malignancy classification — unit-tested |
| `scripts/phase0b/` | input verification, assay and donor coverage audits |
| `scripts/phase1b/` | the pilot: tumour QC, classification, evidence assembly, sensitivity analyses |
| `data/interim/phase1b/` | evidence tables, sensitivity outputs, checksum manifests |
| `docs/` | the final pilot report and the methodological assessments |
| `tests/` | 168 tests, including enumeration of the decision contract |

### Data

All public. Tumour single-cell GSE152048 (11 patients, all post-chemotherapy); tumour bulk
GSE21257 (53 pre-chemotherapy biopsies); normal references are a pediatric bone-marrow atlas
(nine donors, CITE-seq), GSE245108 (CITE-seq, healthy donors only, AML excluded by recorded
rule), GTEx v10 bulk and a scoped single-cell extract for the five Tier A organs. Access dates
and resource versions are in `data_provenance.md`.

**GSE16091 is a held-out cohort and has not been touched** — no shared normalization, probe
selection, threshold setting or batch-correction fit. It is opened only after the final
configuration is recorded, and it can substantiate bulk expression replication only: not
malignant-cell localization, and not the liability gate.

---

## What would change the result

In priority order, with what each actually buys:

1. **A pediatric growing-bone / growth-plate reference** — closes the liability gap at the site
   of origin. Screen on **anatomy first**: site sampled, then populations recovered, then open
   physis, then donor count. Pediatric age alone does not establish growth-plate coverage.
2. **The approved two-source HSC rule**, at five qualified donors per source — removes the
   provisional caveat from all 40. It can only shrink that set, never grow it.
3. **Extracellular topology**, turning a blank into an evidence state across all 2,801.
4. **Expanding the normal single-cell reference** at `brain_oligodendrocyte` and
   `brain_astrocyte` — resolves most of the 447.
5. **An external anchor for the magnitude threshold.** Without it the empty set is structural,
   and no further public-data work populates the ranking.
