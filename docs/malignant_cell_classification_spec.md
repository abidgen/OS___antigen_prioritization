# Operational malignant-cell classification strategy (GSE152048)

Written 2026-11-27, **before** any candidate-specific tumor expression was computed. This is the
most consequential remaining scientific decision in the pilot: every tumor axis — detection
fraction, localization, antigen-negative fraction — is conditioned on which cells are called
malignant, and a classifier that absorbs stroma into the malignant set would manufacture
"malignant-restricted" expression for stromal genes.

Nothing in this specification uses LRRC15, the other four benchmark genes, the eleven control
genes, or any of the 40 liability-eligible candidates. The marker panels below are lineage
markers only, and the CNV path is expression-position based and gene-agnostic.

---

## 1. What is available

**Published annotations.** GSE152048's processed matrices carry no cell-type or malignancy
labels — the GEO supplementary files are raw 10x matrices only (`features/barcodes/matrix`),
verified in Phase 1b. The paper's annotations are not distributed in a per-barcode form we can
join, so published labels **cannot** be used as the classification backbone here. That is a
limitation, not a choice, and it is why CNV evidence carries the weight.

**Clinical metadata.** `config/gse152048_clinical.tsv`: 11 patients, 7 primary / 2 lung
metastasis / 2 recurrent, all post-chemotherapy (2–6 cycles), histology 7 conventional /
3 chondroblastic / 1 intraosseous.

**Post-QC data.** 11 per-patient objects, raw counts preserved, 32,864-gene universe retained.

---

## 2. Non-malignant reference populations

CNV inference needs reference cells that are confidently non-malignant. In osteosarcoma the
defensible references are the **immune and endothelial compartments**, because they are not of
mesenchymal tumour lineage and their presence in the tumour is infiltrative:

| Reference | Markers (lineage only) |
|---|---|
| T / NK | `CD3D`, `CD3E`, `CD2`, `TRAC`, `NKG7`, `GNLY`, `KLRD1` |
| Myeloid / macrophage | `LYZ`, `CD68`, `CD14`, `AIF1`, `FCGR3A`, `ITGAM`, `CSF1R` |
| B / plasma | `MS4A1`, `CD79A`, `CD79B`, `JCHAIN`, `MZB1` |
| Endothelial | `PECAM1`, `VWF`, `CDH5`, `EGFL7`, `CLDN5` |

**Deliberately NOT used as references:** fibroblasts (`COL1A1`, `DCN`, `LUM`), osteoblasts
(`RUNX2`, `SP7`, `IBSP`, `COL1A1`, `SATB2`) and MSC-like cells. In an osteosarcoma these share
lineage with the tumour, and using them as a CNV reference would subtract the malignant signal
from itself. Osteoclasts (`ACP5`, `CTSK`, `MMP9`, `CALCR`) are monocyte-derived and
non-malignant, but they are multinucleated and carry unusual expression profiles, so they are
**excluded from the reference set** while still being annotated — they must not be called
malignant either.

`ALPL` is a canonical osteoblast marker and is deliberately **excluded** from every panel: it
is a frozen benchmark gene, so using it to define the osteoblastic lineage would make that
lineage circular with respect to ALPL's own tumor-axis outcome. A test enforces that no
benchmark gene appears in any marker panel.

Note the overlap with the frozen stromal controls (`PECAM1`, `CDH5`, `CD163`, `PTPRC`,
`CALCR`): those controls are evaluated on the *localization* axis, i.e. whether their expression
lands outside malignant cells. Using endothelial and immune lineage markers to *define* the
reference set is not circular — the controls test whether expression of those genes is correctly
localized, and the reference definition uses canonical lineage identity, not the controls'
expression levels. This dependency is recorded here so a reader can judge it.

---

## 3. CNV inference

**Method: inferCNV (the approved primary).** Verified feasible on this machine:
`bioconductor-infercnv 1.26.0`, R 4.5.3, `rjags` available, installed in a **separate** mamba
env (`osarc-infercnv`) so the validated Python environment is untouched. The Phase 0b finding
that the upstream repository is unmaintained stands as a recorded risk; the installed version
is pinned and recorded, and the alternative (CopyKAT) is not substituted silently.

**Genome assembly and gene order.** GENCODE v32 / GRCh38, staged at
`data/raw/gencode_v32/gencode.v32.primary_assembly.annotation.gtf.gz` with a recorded sha256 and
URL. GENCODE v32 is the annotation behind the CellRanger GRCh38 reference, which the matrices'
32,864 unversioned Ensembl IDs indicate. Gene-order file: `gene_order_gencode_v32.tsv`,
60,572 genes on chr1–22, X, Y, sorted by position; scaffolds and MT are excluded, since a
single-gene contig has no chromosomal neighbourhood and would create a spurious "chromosome".

**Per patient, never pooled.** Each patient is run separately, with that patient's own immune
and endothelial cells as the reference. Osteosarcoma genomes are copy-number chaotic and
patient-specific; a cohort-wide run would average distinct CNV profiles and blur exactly the
signal being used.

**Parameters.** `cutoff=0.1` (the inferCNV default for 10x data), `denoise=TRUE`,
`analysis_mode="subclusters"`, `cluster_by_groups=TRUE`, seed fixed. All recorded with the run.

**HMM is disabled for the pilot, and this is a compute decision rather than a method change.**
The classification below consumes only the *denoised residual matrix* — CNV burden and
consensus correlation — and never reads inferCNV's discrete HMM state calls. Running
`HMM=TRUE` with `HMM_type="i6"` in subcluster mode would add hours per patient producing output
that nothing downstream reads, so it is off. Two consequences are stated rather than hidden:
(i) no discrete gain/loss segment calls exist in the pilot, so the amplification-linked
expression feature -- distinguishing amplification-driven from lineage-driven surface
expression -- is **not** available and is deferred, not approximated;
(ii) if a later stage needs those states, the runs are redone with HMM enabled rather than
back-filled from the residuals.

---

## 4. Combining evidence, and the three classes

Two independent lines, then one deterministic rule:

- **Lineage annotation** (marker-score based, per cluster): `immune`, `endothelial`,
  `osteoclast`, `mesenchymal/osteoblastic` (the malignancy-*candidate* lineage), `other`.
- **CNV evidence** (per cell): a CNV burden score from inferCNV's denoised expression residuals
  — the fraction of the genome in a called gain or loss state, plus the correlation of a cell's
  CNV profile with its patient's malignant-consensus profile.

| Class | Rule |
|---|---|
| **non-malignant** | lineage ∈ {immune, endothelial, osteoclast} **and** CNV burden below the reference distribution's 95th percentile |
| **malignant** | lineage ∈ {mesenchymal/osteoblastic, other} **and** CNV burden above the reference 95th percentile **and** CNV-profile correlation with the patient consensus > 0.3 |
A cluster whose best marker panel does not beat the second by the margin is labelled
`uncertain`, and `uncertain` counts as a **malignancy candidate**, not as non-malignant: an
ambiguous marker profile is not evidence of being normal, and CNV evidence still has to be
earned. This matters quantitatively — 25,805 of 99,007 cells (26%, and 92% of BC11) are
`uncertain` — so the share of the final malignant set that rests on CNV evidence *without*
positive lineage support is reported per patient rather than absorbed silently.
`myocyte_pericyte` is likewise a candidate: pericytes are mesenchymal and in an osteosarcoma
cannot be assumed non-malignant, and they are not used as a CNV reference.

| **indeterminate** | every other combination — including a mesenchymal cell with low CNV burden, an immune-lineage cell with high burden (likely doublet or ambient), and any cell whose two lines disagree |

**Disagreement is preserved, not resolved by fiat.** The `indeterminate` class exists precisely
so that cells the two lines disagree about are neither credited to the tumour nor to the stroma.
Its counts are reported per patient, and it is **excluded from both the numerator and the
denominator** of every malignant-cell statistic.

**A mesenchymal or osteoblastic identity alone never establishes malignancy.** This is the
error the specification is built to avoid: `RUNX2`/`COL1A1`-high cells in an osteosarcoma may be
tumour or may be reactive stroma, and only the CNV line distinguishes them.

**Evaluability.** A patient is evaluable for a gene when it has ≥ 20 called malignant cells
(`decision_contract.yaml units.min_cells_per_person`, the same floor used for normal donors).
Patients below that stay **explicitly non-evaluable** and are reported, never dropped quietly,
and never dropped because their inclusion worsens a benchmark outcome.

---

## 5. Prespecified sensitivity analyses

1. **CNV burden threshold** at the reference 90th, 95th and 99th percentiles.
2. **Correlation threshold** at 0.2, 0.3 and 0.4.
3. **Marker-only classification** (no CNV): mesenchymal/osteoblastic = malignant. This is the
   naive alternative the plan warns against, run deliberately to quantify how different the
   answer would have been.
4. **Indeterminate cells reassigned** to malignant, then to non-malignant, as bounds.
5. **Leave-one-patient-out** over the per-patient tumour statistics.

Each is reported with its effect on the tumour axes, and the primary classification is never
silently replaced by a variant that produces a more favourable benchmark result.

---

## 6. Honest statement of what remains uncertain

- No published per-barcode labels are available to cross-check against, so
  annotation-versus-CNV agreement is measured between two lines computed here, not against an
  external ground truth.
- inferCNV's reference-based residuals cannot distinguish a true diploid tumour region from a
  region the reference also carries, so CNV burden is a lower bound on aneuploidy.
- All 11 patients are post-chemotherapy; treated tumour composition may differ from a
  treatment-naive tumour, and **no treated-versus-naive comparison is possible** in this cohort.
- Ambient RNA and doublets inflate apparent co-expression. Doublets are removed per patient by
  Scrublet where detection succeeds, and residual ambient contamination is a stated limitation,
  not a corrected quantity.
