# Phase 0b — verified contents of the primary normal reference

Zenodo record 18632238 (concept DOI `10.5281/zenodo.14168864`), Hanemaaijer et al. 2026
*Nat Immunol*, "Single-cell multiomics of pediatric bone marrow reveals age-related
differences in lineage differentiation linked to stromal signaling".

- Downloaded 2026-11-23. All five archives md5-verified `OK` against Zenodo checksums
  (`data/raw/zenodo_18632238/MANIFEST.txt`). 15 GB on disk, 19.0 GB uncompressed.
- Archive listings produced by reading each zip's central directory **without extracting**.
- `data/raw/` is `chmod a-w`. Nothing here was written into it. Two members were extracted
  to `data/interim/extract_spatial/` and `data/interim/extract_cite_meta/`.
- Everything below was read out of the files themselves, not from the paper or the Zenodo
  description. Where a number came from a summary table rather than the data, it says so.

---

## 1. Archive-level contents

| Archive | Uncompressed | What it actually holds |
|---|---|---|
| `20250917_cite.zip` | 14.49 GB | 16 CellRanger runs (raw + filtered `mtx.gz`), 12 `.RDS`, 1 `.loom`, pySCENIC output |
| `20250917_spatial.zip` | 3.52 GB | `adata_spatial_annotated.h5ad` (3.44 GB), Xenium, annotated; scripts |
| `20260213_loupe.zip` | 0.98 GB | `BM_map_Seurat5_ADT_RNA.cloupe` — Loupe Browser only, **not machine-readable** |
| `Figure_scripts.zip` | 0.01 GB | 7 `.Rmd` + 2 `.ipynb` figure scripts |
| `20250917_legendplex.zip` | <0.01 GB | 1 cytokine bead-assay CSV (20 KB). Not relevant to surface liability. |

The `.cloupe` is a closed 10x viewer format with no open reader. Treat the loupe archive as
**unusable as a pipeline input** — visual cross-check only.

---

## 2. The ADT panel: 144 antibodies, identical across all 16 runs

Extracted from every run's `filtered_feature_bc_matrix/features.tsv.gz`. Full list in
`adt_panel_zenodo18632238.tsv`.

- **16/16 runs carry the same 144 features.** Union = intersection = 144. No per-run panel
  heterogeneity, so one assay-scope decision covers the whole reference.
- Each run also carries **36,601 Gene Expression features** — whole-transcriptome RNA, not
  a targeted panel.
- **6 isotype controls** present: `Isotype_MOPC.173`, `Isotype_MOPC.21`, `Isotype_MPC.11`,
  `Isotype_RTK2071`, `Isotype_RTK2758`, `Isotype_RTK4530`. These are a genuine measured
  background for the "assay worked" predicate rather than an inferred one.
  *(Corrected 2026-11-23: an earlier version of this file said "8 isotype controls" while
  listing six. Six is right — re-counted from `adt_panel_zenodo18632238.tsv`. The antibody-QC
  rule must be written against 6.)*
- Per-cell ADT QC is available independently of the big objects: `meta_scDbl.RDS` carries
  `nCount_ADT` and `nFeature_ADT` for all 174,090 barcodes (section 3).

### 2.1 The panel defines compartments well

Tier A HSC/progenitor immunophenotype, covered by measured protein: `CD34`, `CD38`, `CD90`,
`CD45RA`, `CD123`, `CD49f`, `CD71`, `CD33`, `CD7`.
MSC/stromal immunophenotype, also covered: `CD271` (NGFR), `CD146` (MCAM), `CD105` (ENG),
`CD90` (THY1), `CD73` (NT5E), `CD29`, `Podoplanin`.

**This is the panel's real value: the safety-critical compartments can be gated on measured
protein rather than on transcript clustering alone.**

### 2.2 The panel cannot measure our candidate antigens — a hard scope limit

Checked directly against the five benchmark targets (`config/benchmarks.yaml`):

| Benchmark | Gene | In the 144-ADT panel? |
|---|---|---|
| LRRC15 | `LRRC15` | **No** |
| ALPL-1 | `ALPL` | **No** |
| FOLR1 | `FOLR1` | **No** |
| B7-H3 | `CD276` | **No** — panel has CD272, CD274, CD279; CD276 is absent |
| HER2 | `ERBB2` (CD340) | **No** |

It is an immunophenotyping panel of CD-series lineage markers, built to classify marrow
cells, not to survey the surfaceome. **No benchmark candidate — and almost nothing from a
2,886-protein surfaceome — will have measured protein evidence in this reference.**

### 2.3 Consequence for the gate — needs a plan decision before Phase 1b

The gate design requires, for HSC/progenitor, "single-cell RNA and measured ADT **if in
a panel**". That conditional now resolves, and it resolves to *not in a panel* for
essentially every candidate:

- Candidate-level ADT coverage will be `feature_outside_assay` at a rate near 100%.
- If measured ADT were required for the HSC/progenitor gate to reach `complete`, **every
  candidate would land in `insufficient_evidence` and the eligible set would be empty by
  construction** — an artifact of panel design, not a finding about safety.
- The defensible reading: ADT qualifies the **compartment definition**; single-cell **RNA**
  carries candidate-level gate evidence. The RNA-protein gap (the CAR binds protein; this
  gate scores RNA) is therefore not a footnote here, it is the operating condition of the entire Tier A gate.

**No plan edit is needed for this** *(revised 2026-11-23 after review)*. An earlier draft of
this file said the gate rule required changing before Phase 1b. It does not: the existing
rule already reads "measured ADT **if in a panel**", so an out-of-panel candidate falls to RNA
evidence by the contract as written. What Phase 0b changes is only that the conditional's
*other* branch is now known to be the common case. Three things do remain to be specified:

1. **Which panel counts for the pilot** — this 144-feature panel, GSE245108's, or their union.
2. **Exact overlap counts after identifier mapping** — `Hu.CD105_43A3`-style ADT names must be
   mapped to gene symbols before any overlap number is quotable. The table above is a
   check of five named benchmarks, not a mapped overlap census.
3. **Per-candidate documentation of which claims rest on RNA alone**, via the existing
   `protein_evidence` field.

Surfaced before any pipeline code was written, which is what Phase 0b was for.

---

## 3. CITE-seq cell-type annotations need Seurat after all

- `raw_data/*/clusters.tsv` is **not** cell-type annotation. Columns are `barcode, status,
  assignment, log_prob_singleton, log_prob_doublet, cluster0..2` — genotype-based **donor
  demultiplexing**. Useful for donor assignment and doublet exclusion; no lineage label.
- `output/meta_scDbl.RDS` (6.20 MB) — read with base `readRDS()`. A 174,090 × 14 data frame:
  `orig.ident, nCount_RNA, nFeature_RNA, percent_mito, log2_counts, log2_features,
  nCount_ADT, nFeature_ADT, status, assignment, lib.gen, class_sum, class, score_mean`.
  **It contains no lineage annotation.** QC, doublet calls and donor demux only.
  - 16 `orig.ident` libraries, matching the 16 runs.
  - `class`: 154,994 singlet / 19,096 doublet. `status`: 164,332 singlet, 8,194 doublet,
    1,564 unassigned.
  - 174,090 barcodes against ~90,710 cells in the paper, so this is a **pre-filter** table.
    The published cell set is defined downstream, inside the annotated object.
- Lineage labels therefore live only in the Seurat objects:
  `output/20250502_Annotated_BM_map.RDS` (6.44 GB) and
  `output/healthy_ref_combined_9donors.RDS` (635 MB, and "9donors" matches the paper).

`r-seuratobject` alone (not full Seurat) deserializes both objects; no analysis runs in R.

### 3.1 `healthy_ref_combined_9donors.RDS` — the donor design, but no labels

Seurat object, **90,710 cells** (matches the paper exactly). Assays: `RNA` 36,588 × 90,710 and
`ADT` 144 × 90,710. 26 metadata columns — QC, donor, and **no cell-type annotation.**

Donor design, read from the object (not from file names):

| individual | age | enriched | unenriched |
|---|---|---|---|
| 5 | 2.1 | 4,461 | 5,601 |
| 3 | 3.5 | 3,020 | 5,598 |
| 2 | 4.8 | 3,398 | 5,616 |
| 9 | 9.6 | 1,519 | 2,735 |
| 1 | 13.3 | 5,062 | 8,020 |
| 6 | 13.6 | 5,125 | 7,256 |
| 7 | 16.7 | 3,317 | 7,366 |
| 4 | 20.7 | 4,997 | 6,281 |
| 8 | 31.3 | 3,630 | 7,708 |

**9 donors, ages 2.1–31.3** — the "nine donors aged 2–32" claim verifies.

**New constraint the plan does not yet handle: every donor contributes both an *enriched* and
an *unenriched* library** (`enrichment`: 34,529 / 56,181). These are not interchangeable.
Pooling them makes any "fraction of cells expressing" estimate meaningless, because the
enrichment step changes the compartment mix by design. The rule has to be:

- **Frequencies and denominators** come from the **unenriched** fraction only.
- **Detection power** for a rare compartment may use the **enriched** fraction, reported as
  such, and never as a frequency.

### 3.2 `20250502_Annotated_BM_map.RDS` — the labels, and the real bone problem

90,710 cells × **118** metadata columns. Assays include `RNA`, `ADT`, `SCT`, plus
`prediction.score.celltype.disco` (54), `prediction.score.celltype.Stuart` (27) and
**`predicted_ADT_Stuart` (25 features — imputed protein, must stay in the imputed tier and
never merge with the measured 144)**. Metadata exported to `cite_annotated_metadata.tsv`.

Authors' own annotations are `ann_l1` / `ann_l2` / `ann_l3`.

| `ann_l1` | cells |
|---|---|
| Myeloid cell | 29,095 |
| **HSPC** | **22,247** |
| B cell | 21,122 |
| T cell | 9,913 |
| Dendritic cell | 4,054 |
| Erythroid cell | 1,995 |
| NK cell | 1,696 |
| **MSC** | **588** |

`ann_l3` resolves HSPC finely — `HSC` 4,826, `LMPP` 5,865, `EryP` 4,074, `MEP` 2,356,
`LyP` 1,339, `MkP` 664, `McP` 435. **`MSC` is a single undifferentiated label at `ann_l3`;
the atlas does not resolve osteoblast lineage at whole-transcriptome level.**

#### The Tier A HSC/progenitor gate is well-powered

22,247 HSPC cells across all 9 donors (673–3,890 per donor; 18,694 enriched / 3,553
unenriched), whole-transcriptome RNA, with measured ADT available to qualify the compartment.
**Every donor clears any sensible cell floor.** This part of the plan is on solid ground.

#### The bone compartment is not, and the circularity is total

`predicted.bandy` — label transfer from **Bandyopadhyay / GSE253355**, the elderly-OA
femoral-head dataset — is non-null for **exactly the 588 MSC cells and null for all 90,122
others.** Its sub-labels:

| `predicted.bandy` | cells | enriched | unenriched |
|---|---|---|---|
| Adipo-MSC | 481 | 458 | 23 |
| Fibro-MSC | 43 | 42 | 1 |
| **Osteo-MSC** | **31** | 23 | 8 |
| **Osteoblast** | **20** | 19 | **1** |
| APOD+ MSCs | 12 | 9 | 3 |
| THY1+ MSC | 1 | 1 | 0 |

**Worse than the totals suggest, in two ways.** Only **one** of the 20 osteoblasts is
unenriched, so osteoblast *prevalence* in source marrow is not estimable at all — only
detection within a selected fraction. And the 20 are not spread across donors: **15 of 20
come from a single donor** (individual 6), the rest being 2, 1, 1, 1 across four others. So
"20 cells across 9 donors" overstates it; it is effectively one donor.

Transfer confidence for these 588 is high (median 1.000), as are the hematopoietic transfers
(`predicted.score.Stuart` median 0.996, `predicted.score.disco` median 0.699).

So, stated plainly:

1. **In the whole-transcriptome pediatric atlas the osteoblast compartment is 20 cells**, and
   `Osteo-MSC` is 31. MSC per donor ranges 5–175 (donor 8 has 5), and 552 of 588 MSC come
   from the **enriched** fraction, so even their frequency is not estimable.
2. **The osteoblast-lineage labels exist only by transfer from GSE253355**, so there is no
   independent pediatric definition of "osteoblast" anywhere in this archive. The annotation
   dependency on GSE253355 is real and lands precisely on the compartment where that
   dataset's elderly-OA bias does damage (all 12 scRNA donors are 52–74, osteoarthritic
   femoral heads; osteosarcoma arises in actively growing bone).

   **But the dependency is in the classification, not the measurement** — a distinction an
   earlier draft of this file lost by calling the circularity "total". The *label* on those
   cells is borrowed from elderly OA bone; the *transcriptome measured in them* is pediatric
   and is an original observation. So the correct statement is: an expression value from these
   cells is independent evidence about pediatric marrow stroma, while the claim "these are
   osteoblasts" is not independent of GSE253355. Two consequences:
   - Expression measurements from these cells may be reported, and are not circular.
   - Agreement with GSE253355 on **which cells are osteoblasts** is circular and must never be
     counted as corroboration (gate rule 3's independence test).
3. The alternative is the spatial dataset — 265 `Osteo-MSC` cells, but only 476 genes
   (section 4).

**Therefore: for Tier B osteoblast/bone there is no whole-transcriptome, independently
labelled, adequately powered normal reference in this archive.** The choice is 20–31
transfer-labelled cells with 36,588 genes, or 265 author-labelled cells with 476 genes.
Neither supports a per-candidate bone-liability call for an arbitrary surfaceome gene.

This does not break the project — the Tier A gate, which is the hard constraint, is
well-powered. But it does mean **the project's bone-liability claim must be scoped down**, from "the pediatric atlas carries the liability call" to something defensible
about 476 genes and a few hundred cells.

---

## 4. The spatial h5ad: Python-native, genuinely pediatric, and sharply limited

`20250917_spatial/output/adata_spatial_annotated.h5ad` — read with `h5py`, structure only,
no matrix load. **163,325 cells × 476 features.** 13 layers, `X_spatial`/`X_scVI`/`X_resolvi`
embeddings.

It carries the bone compartments the plan needs, under the authors' own annotation
(`ann_l1`, `ann_l3`, and lineage-specific `ann_l3_MSC`):

| `ann_l1` | cells | | `ann_l3_MSC` | cells |
|---|---|---|---|---|
| Myeloid cell | 77,614 | | Adipo-MSC | 3,571 |
| B cell | 37,369 | | SEC | 2,410 |
| Erythroid cell | 22,590 | | AEC_VSMC | 709 |
| HSPC | 8,321 | | Fibro-Osteo-MSC | 598 |
| MSC | 4,950 | | Adipocyte | 478 |
| T cell | 4,745 | | **Osteo-MSC** | **265** |
| SEC | 2,410 | | Osteoclast | 82 |
| Megakaryocyte | 1,904 | | **Fibro-MSC** | **38** |
| NK / DC / AEC_VSMC | 1,584 / 1,129 / 709 | | | |

6 donors (`D2, D3, D5, D7, D8, D9`), two age groups (82,353 Young pediatric / 80,972 AYA),
`Disease status = Healthy`. The archive's composition table gives core ages 0.7y–23y.

### Correction to an earlier draft of this file

An earlier draft of this document said the spatial bone annotations "inherit their label
definitions from the elderly-OA reference." **That was wrong and is withdrawn.** The primary
annotations are the authors' own (`ann_l1`/`ann_l3*`). The `lt_*` columns are three
*separate* label-transfer cross-checks, not the primary labels.

### Limit 1 — the label-transfer columns are too weak to serve as corroboration

Three transfers exist, each with a confidence score: `lt_bandy_resolvi` (Bandyopadhyay =
**GSE253355**), `lt_bel_resolvi`, `lt_zeng`. Their score distributions, over 163,016 cells:

| Column | min | q25 | median | q75 | max |
|---|---|---|---|---|---|
| `lt_bandy_resolvi_score` | 0.013 | 0.048 | **0.075** | 0.121 | 1.000 |
| `lt_bel_resolvi_score` | 0.042 | 0.141 | **0.190** | 0.261 | 1.000 |
| `lt_zeng_score` | 0.042 | 0.118 | **0.163** | 0.241 | 1.000 |

A median Tangram transfer confidence of 0.075 against GSE253355 is very low; the best of the
three is 0.190. **None of these columns can be used as independent corroboration of a
compartment assignment at any defensible confidence floor.**

So the independence concern changes shape rather than disappearing: the primary labels are
*not* circular, and the transfer columns that *would* have been circular are also unusable.
Net effect — the spatial bone compartment rests on the authors' single annotation with **no
usable second opinion in this archive.** Record it that way; do not count three transfer
columns as three sources.

### Limit 2 — Xenium is a 476-gene targeted panel

Full panel recorded in `xenium_panel_476.tsv`. Against the benchmarks:

| Benchmark | Gene | On the 476-gene Xenium panel? |
|---|---|---|
| HER2 | `ERBB2` | **Yes** |
| LRRC15 | `LRRC15` | No |
| ALPL-1 | `ALPL` | No |
| FOLR1 | `FOLR1` | No |
| B7-H3 | `CD276` | No |

Also present and relevant: `THY1`, `NGFR`, `ENG`, `PDPN`, `ITGA6`, `CD34`, `KIT`, `LEPR`,
`CXCL12`, `PDGFRA/B`, `GPC3`, `ROR1`, `EGFR`, `MET`, `TNFRSF17` (BCMA).

**Any candidate not among these 476 is `feature_outside_assay` for every spatial claim.**
For a 2,886-protein surfaceome that is the overwhelming majority. The spatial dataset is a
*confirmatory* bone instrument for a handful of genes, not a screening instrument.

### Limit 3 — osteoblast-lineage cell counts are too low for most per-donor claims

**265 `Osteo-MSC` cells and 38 `Fibro-MSC` cells across 6 donors**, plus 598
`Fibro-Osteo-MSC` and 82 `Osteoclast`. The archive's per-core composition table shows these
collapsing to `NA`/1 in the older cores.

So `below_cell_or_donor_floor` will be a **common** missingness reason for the osteoblast/bone
compartment (Tier B), not a rare one. The donor and cell floors must be set from these numbers
in writing before the gate runs, and the honest outcome may be that the bone compartment
supports a call only in the young donors — on ~265 cells, for genes that are among the 476.

---

## 5. What this means for the plan

Nothing here invalidates the design. Four things tighten:

1. **The HSC/progenitor gate is RNA-led, with ADT qualifying the compartment** rather than
   supplying candidate-level evidence. The contract already permits this via its "if in a
   panel" conditional, so **no edit is required** — what is required is the panel choice,
   mapped overlap counts, and per-candidate `protein_evidence` recording (§2.3).
2. **The spatial dataset is confirmatory, not screening** — 476 genes, 6 donors. It cannot
   carry the bone-liability gate for an arbitrary candidate. The CITE-seq RNA
   (whole-transcriptome, 16 runs) has to.
3. **No usable second opinion on spatial compartment labels** (section 4, Limit 1). State it;
   do not present the three `lt_*` columns as corroboration.
4. **Bone-compartment cell floors are a live constraint**, with concrete numbers to set them
   from.

One refinement to the bone-gap argument: the growing-metaphysis gap is real, but
the *reason* the bone gap does not close is now better stated as **assay scope and cell
counts**, not only anatomy.

---

## 6. CELLxGENE Census — five-organ coverage VERIFIED

Metadata-only inventory, no expression matrix read. Script:
`scripts/phase0b/census_inventory.py`, run via `scripts/phase0b/run_census_inventory.sh`
(re-tabulates from the saved parquet; `--refresh` re-queries Census). Outputs:
`census_cells.parquet`, `census_summary.tsv`, `census_normal_summary.tsv`,
`census_dataset_by_compartment.tsv`, plus a timestamped run log under `logs/`.

**Pinned release — use this exact string, do not use the `stable` alias in the pipeline:**

| Field | Value |
|---|---|
| `census_version` | **`2025-11-08`** (LTS) |
| `census_schema_version` | 2.4.0 |
| `dataset_schema_version` | 7.0.0 |
| total / unique cells | 217,768,036 / 125,463,259 |

Filtered to `is_primary_data == True` (so re-deposits cannot be counted as independent
sources — two references agreeing is one observation if one consumed the other) and split by `suspension_type`,
because the plan forbids pooling snRNA with scRNA in one compartment summary.

`disease == 'normal'`, primary data only. Recomputed 2026-11-24 with **source-scoped**
donor identifiers:

| Organ | scRNA cells | scRNA donor records | scRNA bare labels | scRNA datasets | snRNA cells | snRNA donor records |
|---|---|---|---|---|---|---|
| lung | 2,632,674 | 467 | 454 | 29 | 516,154 | 45 |
| brain | 4,446,356 | 1,930 | 200 | 38 | 14,093,475 | 1,222 |
| liver | 774,297 | 287 | 121 | 21 | 181,729 | 20 |
| kidney | 454,057 | 125 | 120 | 13 | 203,992 | 48 |
| heart | 253,615 | 40 | 39 | 9 | 1,709,422 | 149 |

*Donor records* = distinct `(dataset_id, donor_id)` pairs. *Bare labels* = distinct
`donor_id` strings. **Neither one is a count of independent people.** Records overcount when
one person appears in several datasets: brain scRNA is 9.7× (1,930 vs 200; e.g. one Allen
donor label, H17.06.013, recurs in 24 datasets), and liver is 2.4×. Bare labels undercount when unrelated
studies reuse generic labels. The earlier "scRNA donors" column held bare labels. Lung,
kidney and heart change by under 3%, so organ-level representation is unaffected.

**What this establishes, stated precisely: organ-level representation for all five Tier A
organs on scRNA alone**, with ≥39 donors and ≥9 datasets each. The snRNA strata exist but are
not needed to reach that, so the snRNA-pooling question never has to be decided for these five
organs — keep them separate and use `cell` only.

*(Corrected 2026-11-23 after plan review. An earlier version of this section said the five
organs "clear the bar", which overstated it. Organ-level representation is not compartment
eligibility, and it is not what the gate requires.)*

**What it does NOT establish, and these are prerequisites, not caveats:**

1. **Cell-type eligibility.** `tissue_general` is an organ rollup. By the gate's qualification rule, organ-level
   sampling does **not** satisfy a named cell-type compartment — that is `partial`, not
   `complete`. The primary set holds 255 distinct lung cell types, 165 brain, 163 liver, 159
   kidney, 65 heart, but the **required** compartments have not been named yet, so none of
   those numbers is yet an eligibility claim.
2. **Donor independence across studies.** Dataset counts and `is_primary_data` do not
   establish it. The same donor can appear under different `donor_id` values in separate
   collections. Identifiers are now scoped (table above), but scoped records are still
   **not** people: a cross-dataset overlap check is needed before a donor floor is applied
   or any count is called independent.
3. **Per-dataset feature coverage.** A gene present in Census overall may be absent from a
   given dataset's feature universe.

**Built 2026-11-24:** `census_dataset_by_compartment.tsv`, one row per organ × suspension
type × dataset × cell type (4,045 rows, normal only), with cell counts and scoped donor
records. **Still required before the gate runs:** the named compartment list and donor
floors. The cross-dataset overlap check is done (§6.1). Floors should count
`n_persons_conservative`, not records.

### 6.1 Cross-dataset donor overlap — checked 2026-11-24

Script `scripts/phase0b/census_donor_overlap.py`, run via
`scripts/phase0b/run_census_donor_overlap.sh` (offline from cache; `--refresh` re-fetches).
Joins each `(dataset_id, donor_id)` record to its Census **collection** and to the donor's
`sex` / `development_stage`, then clusters records into estimated persons:

| Rule | Situation | Treatment |
|---|---|---|
| R1 | same label, same collection, attributes consistent | same person (both estimates) |
| R2 | attributes conflict: sex differs, or age intervals >1 y apart (fetal vs adult always conflicts) | different people (both estimates) |
| R3 | same **distinctive** label across collections, consistent | merged in **conservative** only |
| R4 | same **generic** label (`donor1`, `C42`, ≤4-digit numbers) across collections | never merged |

Labels seen in more than one dataset: 319 within-collection reuse, 35 collisions, 34
cross-collection candidates (e.g. Allen `H19.30.001` in 92 datasets across 3 collections,
KPMP kidney `20-687_N`, HDBR fetal `F35`), and 28 generic cross-collection labels.

`disease == 'normal'`, primary only, scRNA (`cell`):

| Organ | donor records | persons, liberal (R1+R2) | persons, conservative (+R3) | collections |
|---|---|---|---|---|
| lung | 467 | 461 | 460 | 25 |
| brain | 1,930 | 201 | **200** | 12 |
| liver | 287 | 127 | **127** | 14 |
| kidney | 125 | 125 | 120 | 12 |
| heart | 40 | 40 | 40 | 9 |

**Reading this.**
- Nearly all record inflation is **within-collection** (R1): brain falls 9.7× and liver
  2.3×. Cross-collection merging (R3) moves no organ by more than 5 persons. So the counts
  are not sensitive to the judgment-heavy rule.
- Bare-label counts were right for the wrong reason. Brain gives 200 persons against 200
  bare labels, but brain snRNA gives 850 against 840, because collisions split some labels.
- **Not detectable:** one person deposited under *different* labels in different
  collections. The conservative count is the most-merged estimate this metadata supports,
  **not a strict lower bound on people**.
- Collections, not datasets, are the unit for "independent study". Census has 38 brain scRNA
  datasets but only 12 collections.

**Per cell type** (scRNA, conservative persons; full table `census_compartment_donors.tsv`):

| Organ | cell types | ≥5 persons | ≥10 | ≥20 | ≥50 | ≥10 persons and ≥3 collections |
|---|---|---|---|---|---|---|
| lung | 246 | 198 | 151 | 104 | 55 | 77 |
| liver | 154 | 104 | 85 | 44 | 9 | 35 |
| kidney | 149 | 92 | 67 | 40 | 14 | 39 |
| brain | 138 | 64 | 48 | 33 | 21 | 23 |
| heart | 65 | 47 | 20 | 8 | 0 | 18 |

**Adverse for heart.** Only 40 persons in scRNA, and no heart cell type reaches 50. Heart
snRNA has 149 persons. If the donor floor is set above ~20, heart compartments will need
either snRNA (which reopens the pooling question §6 said could be avoided) or will land in
`insufficient_evidence`. That is a decision for whoever sets the floors, not a default.

Phase 1b's blocking input is **no longer blocking** — the scoped normal single-cell extract is
buildable, and the gate will not collapse to `insufficient_evidence` for want of normal
single-cell data. But it is not yet *verified sufficient* at compartment level.

---

## 7. GSE39058 — two platforms confirmed

GEO FTP lists exactly two series-matrix files, confirming the mixed-platform structure that
makes the 164-GSM / 47-patient discrepancy explicable:

- `GSE39058-GPL14951_series_matrix.txt.gz`
- `GSE39058-GPL15762_series_matrix.txt.gz`

Only the mRNA platform is usable here. The per-platform GSM → patient manifest still has to
be built from the matrix headers before any prevalence estimate uses this cohort, and it
remains the weakest of the three bulk cohorts (FFPE).

---

---

## 8. Count-to-metadata join — VERIFIED

The expression layer and the metadata exports must share keys, or none of the above is usable.
Checked against all 16 CellRanger `filtered_feature_bc_matrix/barcodes.tsv.gz` files, read
from inside the archive:

- Key convention: `<first-LX-of-pair>_<cellranger-barcode>`, e.g. run dir `LX227_LX228` →
  barcodes prefixed `LX227_`.
- `barcode` prefix **equals** `orig.ident` for **all 90,710 rows**.
- **90,710 of 90,710 metadata rows join to a filtered-matrix barcode. 0 unmatched.**

| | count |
|---|---|
| filtered matrix barcodes, all 16 runs | 176,247 |
| metadata rows (analysis cell set) | 90,710 |
| joined | 90,710 |
| metadata rows absent from any matrix | **0** |

**Consequence for the pipeline: the metadata is the authoritative cell set, not the matrix.**
176,247 filtered barcodes reduce to 90,710 analysis cells — 51.5%. Ingesting
`filtered_feature_bc_matrix` and treating its barcodes as cells would nearly double the
denominator and silently corrupt every fraction-of-cells estimate. The ingest must inner-join
to the exported metadata and assert the 90,710 count.

---

## 9. Phase 0b status checklist

| Item | Status | Evidence |
|---|---|---|
| Archive md5 integrity | ✅ verified | `data/raw/zenodo_18632238/MANIFEST.txt`, all 5 `OK` |
| Archive object contents | ✅ verified | §1, central-directory listings |
| ADT panel scope | ✅ verified | §2, `adt_panel_zenodo18632238.tsv` (144 features, 6 isotypes) |
| CITE-seq donor design | ✅ verified | §3.1, 9 donors, ages 2.1–31.3, enrichment strata |
| CITE-seq lineage labels | ✅ verified | §3.2, `cite_annotated_metadata.tsv` |
| Count-to-metadata join | ✅ verified | §8, 90,710/90,710, 0 unmatched |
| Spatial object + Xenium panel | ✅ verified | §4, `xenium_panel_476.tsv` |
| Census organ-level representation | ✅ verified | §6, release `2025-11-08` pinned |
| Census **cell-type** eligibility | ⬜ open | §6, required compartment list not yet named |
| Census scoped donor identifiers | ✅ verified | §6, `census_dataset_by_compartment.tsv` |
| Census cross-dataset donor overlap | ✅ verified | §6.1, `census_compartment_donors.tsv`; relabelled donors undetectable |
| Census heart donor depth (scRNA) | ⚠️ **finding** | §6.1 — 40 persons, no cell type ≥50 |
| Surfaceome three-way overlap | ✅ verified | §10, `surfaceome_measurability_summary.tsv` — CITE-RNA 2,719/2,801 genes; ADT exact 114; Xenium 161 |
| GSE39058 platform → patient manifest | ✅ verified | §10, `gse39058_manifest.tsv` — mRNA: 47 GSMs = **37 patients** |
| GSE245108 donor count | ✅ verified | §10 — 8 healthy + 3 AML (excluded) |
| ADT → gene mapping | ✅ verified | §10, `adt_gene_map.tsv` — 123 exact / 21 not single-gene |
| Tier A compartment coverage (draft) | ⚠️ **finding** | §10, `tier_coverage.tsv` — HSC fails floor 10 by construction |
| GSE152048 lesion site / primary-vs-met | ⬜ open | not in GEO metadata; needs the paper's clinical table |
| inferCNV support status | ⚠️ **finding** | §10 — "no longer supported" notice 2025→2026-10-25, then removed; no code commits since release v3.20 (2024-11-18) |
| Tier B bone evidence sufficiency | ⚠️ **finding** | §3.2 / §4 — effectively one donor, or 476 genes |
| HSC donor floor | ✅ **decided** 2026-11-25 | §11 — staged: 9 atlas donors for the pilot (provisional), per-source before production |
| GSE245108 qualified HSC donors | ✅ verified | §11, `gse245108_hsc_by_donor.tsv` — 8/8 healthy, ≥290 HSCs each |
| Pilot inputs staged | ✅ verified | §11 — GSE152048, GSE21257, GTEx v10 (md5 vs bucket) |
| GSE152048 clinical table | ⚠️ **finding** | §11, `config/gse152048_clinical.tsv` — all 11 patients post-chemotherapy |
| Reference copies re-staged | ✅ verified | §11 — GSE245108 from GEO; GSE253355 tables as a recorded manual copy |
| Test fixture | ✅ built | §11, `tests/fixtures/mini/` — synthetic, deterministic, 14 tests pass |
| Full Phase 0b reproducibility | ✅ verified | §11, `scripts/phase0b/run_all_phase0b.sh` — extraction regenerates all objects byte-identically |

Legend: ✅ verified from the data · 🟡 partially verified · ⬜ open · ⚠️ verified and adverse.

**Reproducibility.** All inventory scripts now live in `scripts/phase0b/` (they were in a
session scratchpad, which is not durable — corrected after review). `env/environment.yml`
now lists `cellxgene-census` and `r-seuratobject`, which the post-hoc installs had omitted,
and `env/environment.lock.yml` is re-exported with the workstation `prefix:` stripped.
**Note:** installing `r-seuratobject` silently upgraded `r-base` from 4.4.3 to **4.5.3**,
past its pin; the pins now record 4.5 to match the lock.

---

## 10. Still open in Phase 0b

- ~~GSE39058 manifest.~~ **Done 2026-11-24** (`scripts/phase0b/fetch_gse39058.sh` →
  `gse39058_manifest.tsv`; raw in `data/raw/GSE39058/`, sha256 recorded). mRNA is
  **GPL14951** (Illumina HumanHT-12 WG-DASL v4, FFPE-oriented); GPL15762 is miRNA. The 47 mRNA
  GSMs are **37 patients**: 32 standalone pretreatment biopsies, plus 5 patients with a
  biopsy/resection pair, each contributing the biopsy, a `_pair` **reanalysis duplicate** of
  that same biopsy, and a post-chemo resection. The duplicates are the same arrays
  re-normalized: r = 0.9970 with max |diff| = 0.243, identical across all five, against a
  median r = 0.62 between distinct samples. The prevalence denominator is **37 pretreatment
  biopsies**. The "47 patients" figure often quoted for this series is the mRNA *GSM* count, not patients. The
  manifest asserts no cross-platform patient link, because the headers give none.
- **GSE245108 donors, from GEO titles:** 8 healthy (BF21, BF32, BM27, BM32, WF26, WF32, WM22,
  WM34; adults 21–34) and 3 AML (`AML_7`, `AML_12`, `AML_14`, excluded by title prefix).
  Independence from the pediatric atlas is **unverified**, because the atlas used the DISCO
  BM aggregate as an input.
- **ADT → gene map** (`scripts/phase0b/adt_gene_map.py` → `adt_gene_map.tsv`, HGNC snapshot
  `data/raw/hgnc/2026-11-24/`): 123 exact, 7 multi-gene, 2 isoform-specific (CD45RA/RO),
  5 complex (TCR/BCR), 1 glycan epitope (CD57 = HNK-1; B3GAT1 is its synthase, not the
  antigen), 6 isotypes. **None of the five benchmarks, nor B4GALNT1/ST8SIA1, is on the ADT
  panel.** All are on CITE RNA; only ERBB2 is on Xenium.
- **Draft Tier A coverage** (`config/liability_tiers.yaml` → `scripts/phase0b/run_tier_coverage.sh`
  → `tier_coverage.tsv`; ≥20 cells per qualified person, prenatal donors excluded): 14 of 15
  required compartments meet a floor of 10 people. **marrow_HSC fails by construction** (9
  atlas donors), so the floor decision is open in the YAML. At a floor of 20, two more fail:
  brain mural/endothelial (17) and kidney podocyte (14). Heart cardiomyocytes reach 116
  **only through snRNA** (scRNA gives 7), and snRNA is admitted for that compartment alone,
  on an assay-scope argument.
- ~~Surfaceome overlap.~~ **Done 2026-11-25.** The Europe PMC REST bundle
  (`PMC6243280/supplementaryFiles`) delivered in full this time (46 MB; the earlier 564 K was a
  truncated transfer that still returned HTTP 200). A retry then returned 500, so the
  integrity-tested copy was staged with `fetch_surfaceome.sh --from-zip`, and `ACCESS_LOG.txt`
  records that it was a local copy. Staged at `data/raw/surfaceome/2026-11-25/`, sha256 recorded.
  The surfaceome is sheet `11.7_Surfaceome`: 2,886 UniProt entries, all distinct, which resolve to
  2,801 genes. `run_surfaceome_overlap.sh` → `surfaceome_measurability_{by_protein,summary}.tsv`.

  | Assay | UniProt entries | Distinct genes (of 2,801) |
  |---|---|---|
  | ADT exact | 114 | 114 (4.1%) |
  | ADT ambiguous only | 101 | 22 — 87 entries are HLA alleles |
  | Xenium (476-gene panel) | 240 | 161 (5.7%) |
  | CITE whole-transcriptome RNA | 2,802 | 2,719 (97.1%) |

  Identifier resolution: 2,794 entries map exactly via HGNC `uniprot_ids`, 88 fall back to the
  table's gene symbol (flagged), 2 are multi-HGNC (olfactory receptor paralogs) and 2 are
  unresolved (Q9N2J8, Q9N2K0, with no gene in either source). All are kept and flagged. The ~82
  genes absent from CITE RNA are mostly ORs, pseudogenes, ERVs and KIR/FCGR paralogs.
  **Consequence:** measured surface protein (ADT) covers about 4% of the surfaceome, and none of
  the five benchmarks. In practice the Tier A gate on the pediatric atlas is an **RNA gate**, so
  `protein_evidence = rna_only` will be the norm, not the exception.
- ~~HSC floor options.~~ **Decided 2026-11-25 by the owner: `staged_accept_9_then_per_source`.**
  See §11.
- **Independence refined 2026-11-25.** All 90,710 atlas cells are HD1–HD9, across 16 of the
  atlas's own `LX*` libraries. `predicted.disco` and `predicted.Stuart` cover 100% of cells and
  `predicted.bandy` 0.6% (the MSC subset). These are label transfers. In `Figure_scripts`,
  GSE189161 is a separate validation object, never merged. The atlas↔GSE253355 dependence is
  therefore **annotation, not shared donors**. Open: whether the DISCO BM reference contains
  GSE245108 cells (label independence only).
- Required Tier A **cell-type** compartments named, then checked against
  `census_cells.parquet` (section 6 caveat).
- ~~inferCNV support status.~~ **Checked 2026-11-24** against `github.com/broadinstitute/inferCNV`
  via the GitHub API. The README carried *"InferCNV is no longer supported. Please explore
  alternatives such as InferCNA, CopyKAT, and Numbat"* (edited 2025-11-14). Commit `1def6c9`
  (2026-10-25) **removed** that notice. The repo is not archived. The only commit on the
  default branch since 2025-11-15 is that README edit, and the last release is `v3.20`
  (2024-11-18). So the notice is gone but there is no sign of renewed maintenance. Treat it as
  **unmaintained, pinned at v3.20**. The decision left is the alternative malignant-cell call
  that the malignant-cell sensitivity analysis already requires.
- GSE152048 lesion site / primary-vs-metastatic from the paper's clinical table.

---

## 11. Session 2026-11-25 (afternoon) — HSC decision, pilot inputs, reproducibility

Every number below comes from a saved script, and all of them rerun in order with
`scripts/phase0b/run_all_phase0b.sh` (log in `logs/run_all_phase0b_*.log`).

### 11.1 HSC donor floor — decided, staged

- **Pilot:** the nine pediatric-atlas donors are accepted (`pilot_floor_override: 9`,
  `status: provisional_pilot_hsc_bound`). Every pilot HSC decision carries that status, and no
  pilot clearance carries into production unchanged. `tier_coverage.tsv` now reports the
  applied floor (9) **and** the default (10) side by side: 0 of 15 required compartments fall
  below the applied floor, and 1 (HSC) falls below the default.
- **Production:** a per-source rule (both cohorts must agree; never pooled), with ≥5 qualified
  donors per source **proposed, pending owner approval**.
- **9 vs 10 is not a standard.** `detection_probability.py` states the sampling arithmetic,
  (1−p)ⁿ, with its assumptions A1–A5. It is a lower bound on misses and **not** a clinical
  safety-risk estimate. Going from 9 to 10 donors moves the bound only from 0.134 to 0.107 at
  p = 0.2. Neither 9 nor 17 donors rules out an antigen expressed in 5–10% of people
  (p = 0.10: 0.387 at n = 9, 0.167 at n = 17).
- **Required HSC outputs, specified now and computed only after the benchmark freeze:**
  donor-level summaries, leave-one-donor-out, and donor-count sensitivity (definitions in
  `config/liability_tiers.yaml`, `required_hsc_outputs`). They are not computed yet: running
  them means reading candidate expression, which must not happen before `benchmarks.yaml` is
  frozen.

### 11.2 GSE245108 HSC donors (metadata only) — `gse245108_hsc_donors.py`

All **8/8** healthy donors qualify (≥20 HSCs under Zhang's own HSC-1/HSC-2 RNA labels), with
290 to 1,454 HSCs each and 5,500 assigned in total. Another 137 HSCs sit in two-donor pooled TNC
libraries and are never credited. Only four donors (BF21, BM27, WF26, WM34) carry their ID in
the cell UID. BF32 and BM32 map through the GEO `adt:` field. **WM22 and WF32 are inferred
from GSM order only**; a sex-gene check on the h5 matrices is a production prerequisite. The
person count does not depend on that mapping. GEO has four AML h5 files but three AML GSM
groups (AML-13 has no GSM), so the exclusion rule now matches names, not titles.

### 11.3 Panels — `adt_gene_map.py` on both panels, `panel_benchmark_check.py`

The GSE245108 panel (141 antibodies) needed 12 curated overrides. Notably, `FR.b` is folate
receptor **beta** (FOLR2), not FOLR1, so it is **not** protein evidence for the FOLR1 benchmark.
On either panel, no benchmark (LRRC15, ALPL, FOLR1, CD276, ERBB2) and no GD2-proxy enzyme
is present. Of the controls, PTPRC, CD163 and CD34 are on both panels, and PECAM1 is on the
atlas panel only. The atlas mapping output is unchanged by the new overrides.

### 11.4 GSE152048 — clinical table and matrices

- `config/gse152048_clinical.tsv`, transcribed from Supplementary Table 1 and checked
  cell-by-cell against the PDF by `gse152048_clinical_check.py`. Planted-error tests in
  `tests/` confirm the check catches errors.
- **Finding: every patient received preoperative chemotherapy (2–6 cycles); there is no
  treatment-naive tumor.** Lesions: 7 primary, 2 lung metastasis (BC10, BC17), 2 recurrent
  (BC11, BC20). Histology: 7 conventional, 3 chondroblastic, 1 intraosseous, despite GEO's
  uniform "Osteoblastic". Necrosis was ≥90% in only BC5 and BC6. A treatment-stratified
  claim is therefore impossible in this cohort, not merely underpowered.
- Raw matrices: **130,761 cells** (the paper's 99,668 is post-QC), 32,864 Ensembl features,
  identical across patients. The atlas uses a different universe (36,601), so cross-dataset
  joins must go through Ensembl IDs. Tarballs carry `._*`/`.DS_Store` members, which must be skipped.

### 11.5 GSE21257 and GTEx v10

- GSE21257: 53 GSMs on GPL10295. The manifest carries age, sex, histology, location, Huvos grade
  (unknown for 6) and metastasis group.
- GTEx v10: 19,616 samples, 54 tissues, 946 donors. The Tier A organs have 104–604 donors per
  tissue, except **kidney medulla (11)**. There is **no bone, no marrow and no donor under 20.**

### 11.6 Reproducibility

- Previously unscripted outputs now have scripts: `extract_zenodo_objects.sh` (RDS/h5ad
  extraction + Seurat metadata export) and `atlas_panels.py` (ADT and Xenium panels). A
  reproduction run regenerated **all six** extracted objects and both metadata TSVs
  **byte-identically**. The ADT panel was re-emitted in a deterministic sort order, with the
  same 144 rows; the old file's order came from a locale-dependent sort.
- `tests/fixtures/mini/` is a synthetic fixture (fictional genes `FXG*`, IDs `ENSFX*`): 2
  tumor patients, 575 normal cells across 8 compartments, and expected outcomes covering all three
  gate states. A rerun is byte-identical; `tests/test_mini_fixture.py` checks it.


## 12. Session 2026-11-25 (evening): production HSC rule approved, sex check, Census extract

### 12.1 HSC production rule: approved (owner, 2026-11-25)
- `staged_accept_9_then_per_source` stands. In the pilot, the 9 atlas donors are used and every HSC decision is
  `provisional_pilot_hsc_bound`.
- In production, at least **5 qualified donors per independent source**, never pooled across studies.
  A qualifying positive in either source flags the candidate. Eligibility needs qualifying
  below-threshold evidence from both sources.
- This is a methodological choice, not a standard. Its cost: with 5 donors, an antigen in 20% of
  people is missed by all of them with probability 0.33 (`detection_probability.py`).
- Recorded in `config/liability_tiers.yaml` `marrow_HSC.production_rule` (status `approved`).

### 12.2 GSE245108 sex-gene check: `gse245108_sex_check.py`: PASS
- Sex genes only (XIST and 7 chrY genes), read from the filtered h5 matrices.
- CD34-1 and CD271-1 are **male**: chrY+ in 97% of cells, XIST+ in ≤0.2%. That agrees with WM22.
- CD34-2 and CD271-2 are **female**: XIST+ in 92–95% of cells, chrY+ in ≤0.1%. That agrees with WF32.
- All four control libraries with documented donors are concordant: CD34-3 = BF32, CD34-4 = BM32,
  BF21-CD34 and WM34-CD34.
- Limit: sex cannot separate two donors of the same sex. WM22 and WF32 differ in sex, so a swap
  between them would have shown.

### 12.3 Census expression extract: `census_expression_extract.py`
- **plan** (metadata only) selects **1,975,511 cells** across 16 compartments.
  - Its cell counts and qualified-person counts equal `tier_coverage.tsv` for **all 16**, from a fresh query that now
    carries `soma_joinid`.
  - Gene universe: 2,811 symbols; 2,779 found in Census by Ensembl id. The 32 absent are
    ERV/KIR/OR loci, FCGR1C, MUC3B and VNN3.
- **Feature presence: a technical finding.** Census stores a zero for every gene a dataset did
  not measure, and such a zero is not `assayed_not_detected`.
  - Only **1,270 / 2,779** genes are measured in every contributing dataset of every compartment.
  - Counting persons per gene, only from datasets that measured it, **2,018 / 2,779** genes reach
    ≥10 qualified persons in every *required* Census compartment.
  - The losses concentrate in a few compartments:

    | Compartment | Genes below 10 measured persons |
    |---|---|
    | brain_oligodendrocyte | 714 |
    | brain_mural_endothelial | 718 |
    | kidney_podocyte | 361 |
    | each other compartment | ≤53 |

  - In brain_oligodendrocyte, one dataset supplies 78 of 85 persons and lacks those 714 genes.
  - A per-gene rule is proposed in `liability_tiers.yaml` `sources.census.feature_presence_rule`,
    pending approval with the scoring contract.
- **extract**: raw counts, one gzip h5ad per compartment, under `data/interim/census_extract/2025-11-08/`
  with a sha256 MANIFEST.
  - Census reads are slow: about 3–4 minutes even for compartments of 1–4k cells.
  - The full run started 2026-11-25 19:30 (`logs/census_extract_extract_20261125T193013.log`). It is
    resumable per compartment.
- **verify** (offline, sex genes only) checks each file's cells, order and metadata against the plan, and
  each donor record's XIST/chrY against its recorded sex. Test on the first two files:
  join keys intact; 37 of 38 callable donor records concordant (2.6%, threshold 5%).
- Sampling cells directly from Census for this check was tried and abandoned. The scattered reads
  needed more than 10 minutes for 41k cells.

### 12.4 Sub-label × assay coverage: `compartment_sublabel_coverage.py` (metadata only)

| Compartment | scRNA (accepted) | snRNA |
|---|---|---|
| brain_mural_endothelial | 17 qualified persons: cortex endothelium 8, endothelium 8, **pericyte 3 (134 cells, 4% of the pool)** | **479 qualified**, of which pericyte 269 (26,256 cells) |
| kidney_glomerular_endothelium | 7 | 8 |
| heart_cardiomyocyte (both accepted) | 7 | 109 |

## 13. Owner review round 2 (2026-11-25 night): contract, brain split, controls

### 13.1 One authoritative decision table: `config/decision_contract.yaml`
- It defines every expression state (`unmeasured`, `undetected`, `detected_below_threshold`, `above_threshold`), the
  coverage adequacy rule, the compartment evidence states, the gate tables (required and supporting), the
  precedence, the 4×4 HSC production table, the HSC stability rules, the tumor terms and the Tier B NA rule.
- Thresholds are design parameters with sensitivity grids:
  - detection fraction: 0.10 for scRNA and CITE-seq RNA, 0.05 for snRNA;
  - ADT: above the 99th percentile of the isotype controls;
  - tumor: patient detected at ≥ 0.10, high_malignant at a median ≥ 0.50, enrichment of 2×.
- None was chosen by looking at expression.
- `tests/test_decision_contract.py` checks that the contract is complete and deterministic, and that
  `liability_tiers.yaml`, `benchmarks.yaml` and the fixture rules use its terms and values.
- **Retired:** "conflicting negatives → insufficient_evidence". Undetected vs detected_below_threshold are
  both below threshold. Fixture case FXG05 now tests the per-gene feature-presence rule instead: srcB never
  measured the gene → insufficient_evidence. New cases:
  - FXG12: below threshold in both sources → eligible.
  - FXG13: positive in a supporting compartment that has inadequate coverage → flagged.

### 13.2 Brain vascular split (owner): `brain_endothelium` + `brain_pericyte`, both required, snRNA accepted
- Persons qualified at ≥ 20 cells; floors are checked **per assay** (`tier_coverage.py` now uses the best accepted assay,
  never a union across assays):

| Compartment | scRNA | snRNA | union (info) |
|---|---|---|---|
| brain_endothelium | 16 | **404** | 420 |
| brain_pericyte | 3 | **269** | 272 |

- Excluded labels, because they can't be assigned to either compartment: `mural cell`, `brain vascular cell`, smooth muscle,
  perivascular, leptomeningeal.
- Plan re-tabulated: 2,064,173 cells in 17 compartments. Cells and persons, per assay and as a union, equal
  `tier_coverage.tsv` for all 17.

### 13.3 Gene-specific coverage (feature presence, per assay)
- `census_extract_feature_presence.tsv` now reports, per gene × compartment × assay: datasets, cells, persons
  (total and measured), qualified measured persons, and the fraction of cells unmeasured.
- **2,019 / 2,811** universe genes have ≥ 10 qualified measured persons on some accepted assay in every required
  Census compartment. The 32 genes absent from Census count as unmeasured.
- Most shortfalls are in brain_oligodendrocyte (746) and kidney_podocyte (393).

### 13.4 Controls CACNA1C and PDGFRB: verified (membership and coverage only, no expression viewed)
- Both are in the Bausch-Fluck surfaceome.
- CACNA1C in heart_cardiomyocyte: snRNA 102 qualified measured persons (8 of 9 datasets measure it), scRNA 7.
- PDGFRB in brain_pericyte: snRNA 269, scRNA 3.
- Added as normal-tissue liability controls with `required_trigger`.

### 13.5 Tier B rows added: bone_MSC and bone_osteoblast_lineage
- bone_MSC: atlas MSC, 7 of 9 donors with ≥ 20 cells. Below the floor of 10, so its component is NA (not_assessed).
- bone_osteoblast_lineage: not assessable; there is no pediatric osteoblast reference.
- Every candidate carries `growth_plate_coverage: none`.

### 13.6 Census extract complete (2026-11-26)
- 17/17 compartment files, 2,064,173 cells × 2,779 genes, 760 MB, release 2025-11-08. sha256 per file in
  `data_provenance.md` §2.1 and `MANIFEST.tsv`.
- Brain split: brain_endothelium 65,631 cells (3,225 scRNA copied from the earlier combined file, 62,406 snRNA
  fetched in 2 h 16 min); brain_pericyte 26,390 (134 copied, 26,256 fetched in 41 min). The obsolete
  `brain_mural_endothelial.h5ad` was pruned. Scattered snRNA nuclei in very large brain datasets are slow to read:
  the Census returns whole storage tiles.
- `verify`: **PASS**. All 17 sha256 match; cells, order and dataset/donor/cell-type/person/sex columns equal the
  plan; 3,288 donor records, 2,098 sex-callable, 2,092 concordant, 6 discordant (0.3%, threshold 5%). The six are
  isolated metadata disagreements in single donor records (listed in `census_extract_join_check.tsv`), not a
  systematic join error.
