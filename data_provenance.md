# Data provenance

What was fetched, from where, when, and how to check that the local copy is the copy that was
analysed. Public resources change: records are re-released, symbols are renamed, endpoints move.
Every result in this repository should trace back to one row below.

**Conventions**

- Raw downloads live under `data/raw/` and are **write-once**. Files are `chmod 0444` after
  staging, and the `fetch_*.sh` scripts re-verify but never overwrite.
- Each raw directory carries `ACCESS_LOG.txt` (when, from what URL) and `SHA256SUMS` or
  `MANIFEST.txt` (what). Those small files are versioned in git; the data files are not.
- Check any staged source with `(cd data/raw/<dir> && sha256sum -c SHA256SUMS)`.
- Times are local (America/New_York, UTC−05:00) unless they carry an offset.

Status: **DRAFT, updated 2026-11-25 (afternoon).** Phase 0b inputs plus the pilot inputs staged so far. Pilot inputs not yet fetched are listed as
pending, not omitted.

---

## 1. Staged raw sources (`data/raw/`)

### 1.1 Pediatric bone marrow atlas — Zenodo record 18632238

| Field | Value |
|---|---|
| Citation | Hanemaaijer et al. 2026, *Nat Immunol*, doi:10.1038/s41590-026-02422-9, PMID 41703319 |
| Concept DOI | 10.5281/zenodo.14168864 → record **18632238** (published 2026-02-13) |
| Accessed | 2026-11-23T13:38:09-05:00 |
| Fetch | `scripts/phase0b/fetch_zenodo.sh` |
| Verification | md5 against Zenodo's own checksums, all `OK` (`data/raw/zenodo_18632238/MANIFEST.txt`) |
| **License** | **None declared in the Zenodo metadata.** Confirm terms before redistributing any derived object. |

| File | md5 | Bytes |
|---|---|---|
| `20250917_cite.zip` | `04a15667b17685e86471aae8a2754cd0` | 13,368,999,201 |
| `20250917_spatial.zip` | `a6203715480c58b5b5769194e046aabe` | 1,278,148,779 |
| `20260213_loupe.zip` | `a92493288ec4b2c424e5c8fc8a24a93a` | 850,743,127 |
| `Figure_scripts.zip` | `a604ffdd075d2bf7a2b8d4dbe96bbe5e` | 4,226,204 |
| `20250917_legendplex.zip` | `a213e6377032524b6d58d8ab658ff768` | 5,542 |

### 1.2 Bausch-Fluck in silico surfaceome — PNAS Dataset S1

| Field | Value |
|---|---|
| Citation | Bausch-Fluck et al. 2018, *PNAS* 115:E10988, doi:10.1073/pnas.1808790115, PMC6243280 |
| Source | Europe PMC REST bundle `https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6243280/supplementaryFiles` |
| Accessed | Bundle downloaded 2026-11-25 ≈02:06; staged 2026-11-25T02:10:01-05:00 |
| Fetch | `scripts/phase0b/fetch_surfaceome.sh --from-zip <bundle>` |
| Used | sheet `11.7_Surfaceome`, header row 1, **2,886** UniProt entries (asserted at read) |

| File | sha256 |
|---|---|
| `PMC6243280_supp.zip` | `1fc74dd43a4324c426f37b7756137a9018d765a1ed340821798c42679b88da55` |
| `pnas.1808790115.sd01.xls` | `c904a3c12360625a4a5245a52789f5210b673db8c4cdf9fc9aa867dd4ad257ce` |

Access notes:
- wlab.ethz.ch, the original host, serves its index page for every path. The PNAS and Europe
  PMC per-file links return 403, and NCBI PMC serves a bot challenge. The Europe PMC bundle is
  the only path that works from a script.
- The bundle endpoint is unreliable. One transfer returned HTTP 200 with a truncated 564 K body
  (the full bundle is ~46 MB), and a later retry returned 500. The staged copy is the full
  bundle downloaded minutes before staging. It passed `zipfile.testzip()` and a check that the
  expected member is present.
- `ACCESS_LOG.txt` names the temporary scratch path the bundle was staged from. That path no
  longer exists. **The sha256 above, not the path, identifies the file.**
- The dataset is from 2018 and static. The dated directory guards against silent re-release.

### 1.3 HGNC complete set

| Field | Value |
|---|---|
| Source | `https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt` |
| Accessed | 2026-11-24T14:02:45-05:00 |
| Fetch | `scripts/phase0b/fetch_hgnc.sh` → `data/raw/hgnc/2026-11-24/` |
| sha256 | `46b83736ec351f15e22331575dce2f08416c5233765b26a08c65e6b42e56b651` |
| Content | 45,471 genes. Used for UniProt → HGNC and symbol → Ensembl mapping (`status == Approved` only). |

HGNC renames symbols between releases, so it is snapshotted by date. A rerun on a new day
creates a new directory and leaves this one in place.

### 1.4 GSE39058 — osteosarcoma bulk (FFPE), series matrices

| Field | Value |
|---|---|
| Source | NCBI GEO, series matrices per platform |
| Accessed | 2026-11-24T13:57:03-05:00 |
| Fetch | `scripts/phase0b/fetch_gse39058.sh` |

| File | Platform | sha256 |
|---|---|---|
| `GSE39058-GPL14951_series_matrix.txt.gz` | mRNA, Illumina HumanHT-12 WG-DASL v4 | `62af3fd255d1e461c172868f117e1e0ba7a83339b0f7e75266a3da4184a16d88` |
| `GSE39058-GPL15762_series_matrix.txt.gz` | miRNA | `67939e846616d07359719ec74dcda2ad390634192fac2ff9df22d220801bf40f` |

Derived manifest: `data/interim/phase0b/gse39058_manifest.tsv`. The 47 mRNA GSMs are
**37 patients**, and the `_pair` GSMs are re-normalized duplicates (see INVENTORY.md §10).

### 1.5 GSE152048 — osteosarcoma single-cell (tumor; pilot input)

| Field | Value |
|---|---|
| Source | NCBI GEO, `suppl/` and `matrix/` |
| Accessed | 2026-11-25T13:11:56-05:00 (series matrix) to 13:1x (11 matrices) |
| Fetch | `scripts/phase0b/fetch_geo.sh GSE152048 {matrix,suppl} …` (integrity: `tar -tzf`) |
| Content | 11 patient tarballs, `BC{n}/{barcodes,features,matrix}`; **130,761 cells** before QC (the paper's 99,668 is post-QC); 32,864 Ensembl gene features, identical across patients (`gse152048_inventory.py`) |
| Gotcha | Tarballs carry macOS metadata members (`._*`, `.DS_Store`); ingestion must skip them |

| File | sha256 |
|---|---|
| `GSE152048_series_matrix.txt.gz` | `9d0985e6ede23594db8cf7316c6094bc18594317fbf54948cd0704edab4b7131` |
| `GSE152048_BC2.matrix.tar.gz` | `fe778f88dfef6a3096d1b4aaf84ccb270df22d8d3960aab7ad3653c45c903cec` |
| `GSE152048_BC3.matrix.tar.gz` | `790b09cec46db937f9cc92655da00a560f056c51cb1246d4039851c43d60d064` |
| `GSE152048_BC5.matrix.tar.gz` | `6fabfe9f5d47854a0048f579e3904227ed999a450615165be7c9e76ebbb3a99c` |
| `GSE152048_BC6.matrix.tar.gz` | `7832e3cafbf2a04592794fe6853192f441d1c1e6541aba6f8999718ffe3b003d` |
| `GSE152048_BC10.matrix.tar.gz` | `eac900f32cb65407616fd415bbfced2a897f9a59c65fcf48311cd59f30312d05` |
| `GSE152048_BC11.matrix.tar.gz` | `94b1b98dfda1bbb75e9fbed473c1bff4f9d55200f6d9fb6d9dd394a4d45146bf` |
| `GSE152048_BC16.matrix.tar.gz` | `171d18a3725d5502412f7d0f4a28dc08422a0b1221fe0e53de06c12ca9412083` |
| `GSE152048_BC17.matrix.tar.gz` | `2d4c80a0ca46bffcf5e148bb4c890c33318f75007e399e2e4c53cef571fb32c2` |
| `GSE152048_BC20.matrix.tar.gz` | `bafa2e092d0b6cdd2629d312448514db593933350a710372aadaf9f5f5fa2f9d` |
| `GSE152048_BC21.matrix.tar.gz` | `57988c14e3b5f09fe2432ee625b0c035287e0fcc5f0a75f17f2b308f64141342` |
| `GSE152048_BC22.matrix.tar.gz` | `33a88efe7a745d70748035d585977ec47c6f94c6a15fc507259b58fd1c822eb4` |

### 1.6 GSE152048 paper supplement — clinical table

| Field | Value |
|---|---|
| Citation | Zhou et al. 2020, *Nat Commun* 11:6322, doi:10.1038/s41467-020-20059-6, PMID 33303760, PMC7730477 |
| Source | Europe PMC REST bundle; staged 2026-11-25T13:15:51-05:00 with `fetch_epmc_supp.sh --from-zip` (bundle downloaded minutes earlier from the same URL, zip-tested) |
| License | Not verified by API (lookup failed). Nature Communications articles are normally CC BY 4.0 — confirm before redistributing. |
| Used | Supplementary Table 1 (in MOESM1 PDF) → `config/gse152048_clinical.tsv`, checked cell-by-cell by `gse152048_clinical_check.py` (+ mutation tests in `tests/`) |

| File | sha256 |
|---|---|
| `PMC7730477_supp.zip` | `31a0872f467e91dc3c6b21f4fa0276ec7e5f3371558e862492b0fdbece560d02` |
| `41467_2020_20059_MOESM1_ESM.pdf` | `e49ccbe7510769f607d2d55f123685c35b3b9e20678b6afab41c1e98fc6e44b6` |
| `41467_2020_20059_MOESM12_ESM.xlsx` | `53607403f5cda8f24105204401ddac360eafe0c3ddf4266fda6a557072d7a421` |

### 1.7 GSE21257 — osteosarcoma bulk, pilot cohort

| Field | Value |
|---|---|
| Accessed | 2026-11-25T13:11:56-05:00; `fetch_geo.sh GSE21257 matrix …` |
| Content | 53 GSMs, platform GPL10295; age, sex, histology, location, Huvos grade, metastasis group, status (`gse21257_manifest.py`) |
| sha256 | `GSE21257_series_matrix.txt.gz` `4ec968afb5ccbeb34ba56787723647d96a0375e82935b1ea696496a6213e8e18` |

Expression is read from the series matrix table; `GSE21257_RAW.tar` (raw arrays) is not staged.

### 1.8 GSE245108 — metadata + 8 h5 matrices (second HSC source, production)

| Field | Value |
|---|---|
| Accessed | 2026-11-25T13:11:52-05:00; `fetch_geo.sh GSE245108 {suppl,matrix} …` |
| Used | per-cell annotations → HSC donor counts (`gse245108_hsc_donors.py`); antibody panel → `adt_gene_map_gse245108.tsv` |
| h5 staged | 2026-11-25T18:48 (`fetch_geo.sh GSE245108 suppl …`): CD34-1/2/3/4, CD271-1/2, BF21-CD34, WM34-CD34, for the sex-gene check of library → donor assignments (`gse245108_sex_check.py`; sex genes only). |
| Not staged | the other healthy h5 files (CD271-3/4, the remaining BF21/BM27/WF26/WM34 libraries, TNC pools), needed for the production per-source rule; AML h5 files are never staged |

| File | sha256 |
|---|---|
| `GSE245108_Level3M-titrated-cell-annotation.txt.gz` | `b13f41038dc2252e9ccd2401d62391d3a64e0b95bbc20ded728e4e250e023e80` |
| `GSE245108_Level3R-Titrated-Titration-Annotation.txt.gz` | `76f62348365a3c8b8c38781e9f02be781f0a083dc33d286964eb500031a20685` |
| `GSE245108_titrated_AML_annotation.txt.gz` | `4bd89ed06363855c6919d0ba9a216413eec5d6fa6ab90d072544c6a3cb58deac` |
| `GSE245108_titrated_mix_human.csv.gz` | `f1bee5ec4e99293ce8238fcd460e844952c4aee71481e5ffaf8a0d5e562145de` (decompressed it is byte-identical to the earlier local copy, sha256 `f6861368…`) |
| `GSE245108_series_matrix.txt.gz` | `96c0bf4a40f57569abea0f4ce66b46404314b7175999b59ec2a3b6faf46de68b` |
| `GSE245108_CD34-1_filtered_feature_bc_matrix.h5` | `ae94c2f7203c36f3c2b6a24e1fe1f22075504cf3e05633ff7306b394540b58da` |
| `GSE245108_CD34-2_filtered_feature_bc_matrix.h5` | `d695316e60600896df6f448d76aad9513795fad890e5f01a6ec861fd9ad4e838` |
| `GSE245108_CD271-1_filtered_feature_bc_matrix.h5` | `6565c5be6edacb85b08fd70d63aec7c18aab986ddaa1bb0e85ee2e6bbdea5eba` |
| `GSE245108_CD271-2_filtered_feature_bc_matrix.h5` | `c3a66aacb1d6ef82e03d17103aeb28040bbf8cb1177276d5d45cf8b31731d58f` |
| `GSE245108_CD34-3_filtered_feature_bc_matrix.h5` | `a47b9b2e950f403fdf436d5b4a9ff51152f2d5d934439caad99461a6e90880f2` |
| `GSE245108_CD34-4_filtered_feature_bc_matrix.h5` | `9232192ceeb4eb366ac5cf18e8a27f3ad9414ab3c5889bd3f5cf38af32a9e5b1` |
| `GSE245108_BF21-CD34_filtered_feature_bc_matrix.h5` | `827d028992890aa68bbbef48019ae3cabe95899f552471e8438b126bf5ff236a` |
| `GSE245108_WM34-CD34_filtered_feature_bc_matrix.h5` | `3b1d9e66f48cf345b19f9b5b0305d5e161585a0d8f1fd81faa9208eb4c59a10e` |

### 1.9 GTEx v10 — normal bulk (pilot input)

| Field | Value |
|---|---|
| Source | public bucket `gs://adult-gtex` (HTTPS) |
| Accessed | 2026-11-25T13:17:24-05:00; `scripts/phase0b/fetch_gtex.sh` |
| Verification | each object's md5 checked against the md5 the bucket publishes; object `generation` recorded in `ACCESS_LOG.txt` |
| Content | 59,033 genes × 19,616 samples, 54 tissues, 946 donors (`gtex_inventory.py`). No bone, no marrow, no donor under 20; kidney medulla has 11 donors |

| File | sha256 |
|---|---|
| `GTEx_Analysis_v10_RNASeQCv2.4.2_gene_tpm.gct.gz` | `63508984a06d05f42a633cd367ad08251a61c706dfe9161d21b7c1288ca24a82` |
| `GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz` | `b951fd32aae5cad48435026e07225860596a411a75efd0519e00f330b7a98294` |
| `description.tsv` | `4f1bf9d2f963437bdf8b98b1787b46de16ea7e07d0e086bf2513dbd1dc409163` |
| `GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt` | `98c246b3855edf62cb050982a7ca50f3069d010624baea47ef84a9465900ca4b` |
| `GTEx_Analysis_v10_Annotations_SampleAttributesDD.xlsx` | `6bf26310791dc53cdff57e99fb1d143a003a02ac6931bff699d3f676f02ce647` |
| `GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt` | `2313caeaaf3718ac8aead8c6b9eab92b3f613509cfe1a6f7b6286310a7200e73` |
| `GTEx_Analysis_v10_Annotations_SubjectPhenotypesDD.xlsx` | `a7e699597f22e9c58791534db2f1519b7b78120231bd52aa1084c1b93abea2e0` |
| `GTEx_Analysis_v10_Sample_Tissue_Changes_From_v8.txt` | `834634e79f320b946d22472ff65f6517cff4ac4b6642f7997defd56f4d7111ac` |

### 1.10 GSE253355 paper tables — MANUAL copy

| Field | Value |
|---|---|
| Citation | Bandyopadhyay et al. 2024, *Cell* 187:3120–3140, doi:10.1016/j.cell.2024.04.013, PMID 38714197, PMC11162340 |
| Why manual | Europe PMC REST returns "not open access" for PMC11162340; the publisher supplement needs a browser |
| Staged | 2026-11-25T13:19:48-05:00 by `stage_local_copy.sh` from the owner's 2026-11-23 download; `ACCESS_LOG.txt` says MANUAL DOWNLOAD |

| File | sha256 |
|---|---|
| `mmc1.xlsx` (Table S1, donors) | `299d0444807f5f571b2df49f4d7c8504b1b6441a8ccc7a1799f82f30ff580b3f` |
| `mmc2.xlsx` (Table S2, markers) | `e0a15923663d39a1b9c3c4d3f3d6f03f8d97f01619da1c5438bc223bfef51376` |

---

## 2. Queried services (no raw file staged)

### 2.1 CELLxGENE Census

| Field | Value |
|---|---|
| Release | **`2025-11-08`**, pinned in `scripts/phase0b/census_inventory.py` (`PINNED_CENSUS_VERSION`). The moving alias `stable` is allowed only with a printed warning that results are not reproducible. |
| Client | `cellxgene-census` 1.18.0 |
| Queried | 2026-11-23 (cell-level metadata extract written 15:07). Donor and dataset tables re-derived 2026-11-24. |
| Scope | Metadata only, no expression matrices: lung, heart, brain, kidney, liver, `disease == 'normal'`, `is_primary_data == True` |
| Extract | `data/interim/phase0b/census_cells.parquet` (not versioned, 50 MB), sha256 `06c39e1d2021c7b6ae0be4423f92dc6702b32a328562cf2feca0ab29cc075fa8` |

Rebuild: `scripts/phase0b/run_census_inventory.sh`. Re-tabulating from the parquet needs no
network. The donor-overlap tables come from `scripts/phase0b/run_census_donor_overlap.sh`.

**Expression extract (pilot input), 2026-11-25.** `scripts/phase0b/census_expression_extract.py`,
same release `2025-11-08`, `X_name = raw`:

| Step | What | Output |
|---|---|---|
| `plan` (metadata only; queried 2026-11-25 18:5x, re-queried 21:0x after the brain split) | **2,064,173 cells in 17 Census compartments** after the split (first plan: 1,975,511 in 16), with `soma_joinid`; 1,084,101 prenatal cells excluded. Cell and qualified-person counts equal `tier_coverage.tsv` for all 17 compartments (per assay and union). Gene universe: 2,811 symbols (surfaceome + benchmark/control/GD2-proxy genes + 7 sex genes), 2,779 matched to Census by Ensembl id, 32 absent (mostly ERV/KIR/OR loci). | `census_extract_plan_cells.parquet` (not versioned), `census_extract_{dataset_coverage,gene_universe,feature_presence}.tsv` |
| `extract` (finished 2026-11-26 00:5x; brain split re-extracted, scRNA cells copied from the earlier combined file, snRNA fetched; obsolete `brain_mural_endothelial.h5ad` pruned) | raw counts, one gzip h5ad per compartment, each re-read and checked against the plan; 17 files, 2,064,173 cells x 2,779 genes, 760 MB | `data/interim/census_extract/2025-11-08/*.h5ad` + `MANIFEST.tsv` (sha256 per file; not versioned) |
| `verify` (offline, sex genes only; 2026-11-26) | per file: cells, order and metadata equal the plan; per donor record: XIST/chrY vs recorded sex. **PASS**: 17/17 sha256 match, join keys intact; 3,288 donor records, 2,098 sex-callable, 6 discordant (0.3%; threshold 5%) | `census_extract_join_check.tsv` |

Per-file sha256 (`MANIFEST.tsv` itself: `abc67181fdfe4c86703b54cc072887f80cf7f2430c0bc95fc4acdbfa398d165a`):

| File | Cells | nnz | sha256 |
|---|---|---|---|
| `brain_astrocyte.h5ad` | 71,430 | 14,691,612 | `e769ad83557a260a66e7432c227c9a89c845f3769415ab0643c2d4898a135c97` |
| `brain_endothelium.h5ad` | 65,631 | 11,079,750 | `6124fef6920a6430bfec2edb7f1ea793f1a6a306682920bc28dcc7d84be2ae32` |
| `brain_neuron.h5ad` | 893,183 | 220,467,103 | `b2887cde2893b7b0faf66b6149b7033e8ecd3134f58ca71e9138e0ebdc65858d` |
| `brain_oligodendrocyte.h5ad` | 69,237 | 11,981,422 | `f8bea49f05281b079573c954f2c1aab30785ca6e107c66411fefdc8602d48453` |
| `brain_pericyte.h5ad` | 26,390 | 4,940,040 | `962cbd91a76d127ac53f081cd1db684eba427e41b23f642f2cebfc7b0ed1b304` |
| `heart_cardiomyocyte.h5ad` | 249,189 | 32,995,236 | `906358a840874e2e50d4a43351625e94e332620e02c41ca30ea66edf7e01a7a0` |
| `heart_endothelium.h5ad` | 92,672 | 11,496,733 | `f4fc40c1a30df8cdb23e7a6e09663f1fee5409069c08c94f2cc20dee5e7aca3b` |
| `kidney_glomerular_endothelium.h5ad` | 985 | 124,769 | `c4e8aabec73d1926ac937fb11722854ca2419cd6b41335a516776b98a1b0c4b0` |
| `kidney_podocyte.h5ad` | 737 | 100,188 | `3fad4661543b7375e91b8ffe37131c1eb61de2bcfce98dae432504554488bc07` |
| `kidney_proximal_tubule.h5ad` | 73,412 | 5,214,507 | `1c014f556d5d0351aec9a503e84de99021272dbb54f3553a5651418c34b8b52a` |
| `liver_cholangiocyte.h5ad` | 4,270 | 741,161 | `935dd24eff5976a84958098445e6e0cc64ce2999d5c6fa2fe1ce6f4ba9d8cb78` |
| `liver_hepatocyte.h5ad` | 90,899 | 7,204,806 | `fcc3bf07f2ff7f43398e1d7cc7aa7e5a4a430a061c3864775f05f089210170f9` |
| `liver_sinusoidal_endothelium.h5ad` | 26,003 | 2,927,062 | `0904e032a9642e7cf7196d830cbc6fdbaf0fdce8bf88fd218f37b03b6542129a` |
| `lung_AT1.h5ad` | 103,973 | 17,805,540 | `e82b9f626e8f2c2ccb79f0d95a64db11cb3572651e25716330e2d470351bc5e0` |
| `lung_AT2.h5ad` | 211,923 | 32,671,903 | `54ef9b6dfe571a3523e7b86102573a1d077af5a0ba981522f91ff22277040a94` |
| `lung_capillary_endothelium.h5ad` | 51,308 | 5,890,198 | `4c27e75411e772aaaf61a70cfc0a8351876fe4f1aa63019f987808e2dddf554d` |
| `lung_club.h5ad` | 32,931 | 4,553,053 | `c88bb18fcf8bf39d519a596bc4b13e414ec27263cac607fa8770985561ebccf9` |

### 2.2 GitHub API — inferCNV maintenance status

Checked 2026-11-24 against `github.com/broadinstitute/inferCNV`. The "no longer supported"
README notice was added 2025-11-14 and removed in commit `1def6c9` (2026-10-25). There have been
no code commits since, and the last release is `v3.20` (2024-11-18). **Pin v3.20**, with CopyKAT
as the alternative malignant-cell call.

---

## 3. Local reference copies outside `data/raw/` (not versioned)

These were downloaded for reading and for small lookups. They are publisher or GEO
supplementary files, are not ours to redistribute, and are excluded by `.gitignore`. Hashes are
recorded so that any value taken from them can be traced back.

| Path | What | Fetched | sha256 |
|---|---|---|---|
| `GSE245108/GSE245108_titrated_mix_human.csv` | Zhang et al. 2024 *Nat Immunol* CITE-seq antibody panel, 141 features (server date 2023-09-28) | 2026-11-23 | `f6861368c13f3c161439d645122781cdcde811db82058716d7cfb309a2326178` |
| `GSE253355/mmc1.xlsx` | Bandyopadhyay et al. 2024 *Cell*, Table S1 (donor composition) | 2026-11-23 | `299d0444807f5f571b2df49f4d7c8504b1b6441a8ccc7a1799f82f30ff580b3f` |
| `GSE253355/mmc2.xlsx` | Same paper, Table S2 (cluster markers) | 2026-11-23 | `e0a15923663d39a1b9c3c4d3f3d6f03f8d97f01619da1c5438bc223bfef51376` |

**Resolved 2026-11-25.** Both are now staged immutably under `data/raw/` and the analysis
reads only those copies: the GSE245108 panel from GEO (§1.8, byte-identical to the local copy
once decompressed) and the GSE253355 tables as a recorded manual copy (§1.10). The local
folders above are kept only for reading.

---

## 4. Derived extracts that are expensive to rebuild (not versioned)

| Path | Built | From | sha256 |
|---|---|---|---|
| `data/interim/phase0b/cite_annotated_metadata.tsv` | 2026-11-23 15:04 | `20250502_Annotated_BM_map.RDS` inside `20250917_cite.zip` (`export_seurat_meta.R`) | `8124014cc10f661de222f21623274c9eee3dd90f69ff9630ab09cf271c91d356` |
| `data/interim/extract_cite_meta/*.RDS` | 2026-11-23 15:00–15:03 | unzipped from `20250917_cite.zip` | — (byte copies of zip members; verify via the zip md5) |
| `data/interim/extract_spatial/adata_spatial_annotated.h5ad` | 2026-11-23 15:00 | unzipped from `20250917_spatial.zip` | — (as above) |

All of §4 is rebuilt by `scripts/phase0b/extract_zenodo_objects.sh`; `atlas_panels.py`
rebuilds `adt_panel_zenodo18632238.tsv` and `xenium_panel_476.tsv` from them. The whole of
Phase 0b reruns, in order, with `scripts/phase0b/run_all_phase0b.sh`.

---

## 5. Software

Environment `osarc-cart`. Pins are in `env/environment.yml`, and the full solve is in
`env/environment.lock.yml` (re-exported 2026-11-25 after `xlrd` was added). Key resolved versions:

| Package | Version |
|---|---|
| python | 3.12.16 |
| pandas / numpy / pyarrow | 2.2.3 / 1.26.4 / 17.0.0 |
| anndata / scanpy | 0.10.9 / 1.10.4 |
| cellxgene-census | 1.18.0 |
| xlrd | 2.0.2 |
| r-base / r-seuratobject | 4.5.3 / 5.4.0 |
| nextflow / openjdk | 24.10.6 / 21.0.10 |

Installing `r-seuratobject` silently upgraded `r-base` from 4.4.3 to 4.5.3, past its earlier pin.
The pin now records 4.5.

---

## 6. Frozen configuration

Frozen **2026-11-27** on the owner's written approval, after six required corrections (GTEx
integration into the Tier A gate, ADT positive-control qualification, decision-state
completeness, threshold interpretation, configuration hashes, documentation consistency). The
three hashes below are the complete rule set the Phase 1b pilot runs under: with them, any pilot
result can be reconstructed exactly.

| Artifact | State | sha256 |
|---|---|---|
| `config/benchmarks.yaml` | **FROZEN** 2026-11-27, schema 0.2 | `9bf420e8af39acb7605159a3f443b2ca97d94651e756e0747a198d71c1057d92` |
| `config/decision_contract.yaml` | **APPROVED_PROVISIONAL** 2026-11-27, schema 0.2 — approved for the pilot; the scoring contract freezes at the end of Phase 1b | `79be435ac83a3eedd5c615843fc76b4f9bdfa4b96a3394db14358d596d712a80` |
| `config/liability_tiers.yaml` | **APPROVED_PROVISIONAL** 2026-11-27, schema 0.2 | `7e601d23ef9e287406a3ffdcc3634a7c876eb6dab375cc6f306eef569b808dff` |

Both rule-file hashes are also recorded inside `config/benchmarks.yaml` (`rule_files`), so the
frozen expectations are pinned to the exact definitions they were written against;
`tests/test_decision_contract.py::test_freeze_pins_both_rule_files` recomputes them and fails if
either file is edited without a re-freeze. Verify with:

```bash
sha256sum config/benchmarks.yaml config/decision_contract.yaml config/liability_tiers.yaml
```

**Editorial re-freeze of `config/liability_tiers.yaml`, 2026-12-05, owner-authorised.**
One `absent_reason` prose string (the `organ_bulk` bone entry) carried a cross-reference to a
private planning document that is not part of the repository; the reference was removed so that
committed files stand on their own. **Nothing else changed:** no threshold, compartment, tier,
role, tissue list, donor floor or expected outcome.

The change is *provably* non-functional rather than merely asserted to be. `absent_reason` is
read by exactly one place in the codebase — a test asserting it is non-empty. The code that
computes decisions reads `compartments`, `organ_bulk`, `role`, `tier` and `tissues`, and never
the content of `absent_reason`.

It was nonetheless verified by regeneration, not by inspection. The full configuration-dependent
chain was rerun (`integrate_liability`, `hsc_production_decision`, `uniprot_topology`,
`empty_set_diagnosis`, `external_signature_comparison`, `decision_packets`) and **all 146
derived tables in `data/interim/` are byte-identical** to the pre-edit baseline. All four
checksum manifests still verify and the full test suite passes.

The upstream stochastic steps — inferCNV and scDblFinder — were deliberately **not** rerun. They
do not read this configuration, and rerunning a stochastic step could alter published outputs
and break the manifests, which would damage reproducibility rather than demonstrate it.

| File | sha256 (2026-12-05) |
|---|---|
| `config/benchmarks.yaml` | `166c94ef4e6ee1dfcab6e9d8e457f7a58ebbba1ce17af60735a4d8674c4c6c24` |
| `config/decision_contract.yaml` | `79be435ac83a3eedd5c615843fc76b4f9bdfa4b96a3394db14358d596d712a80` (unchanged) |
| `config/liability_tiers.yaml` | `fbb7efac3b62e5eac15e86a748144de76c8fd3ef50ddb0d0852396e84c663678` |

The superseded `liability_tiers.yaml` hash frozen on 2026-11-27 —
`7e601d23ef9e287406a3ffdcc3634a7c876eb6dab375cc6f306eef569b808dff` — is retained in
`config/benchmarks.yaml` as `superseded_sha256`, so the original freeze remains auditable.

**Pre-analysis correction, 2026-11-27 (same day, before the freeze commit).** The owner
reviewed the three files, verified the hashes, and required five targeted corrections, all
applied before any score was computed: (1) the ADT coverage contradiction — no *benchmark* gene
is on either panel, but 114 of 2,801 surfaceome genes do map exactly, so the pilot is now
declared **RNA-only** with measured ADT reported as protein evidence and qualified ADT gating
deferred to production; (2) removal of the claim that 1 TPM is approximately one transcript per
cell (TPM is relative); (3) `unmeasured` and `no_qualified_units` made mutually exclusive by an
explicit predicate; (4) four documentation fixes — the HSC table is 5x5, snRNA is accepted for
three compartments, benchmark reporting is three axes plus a descriptive rank, and
`high_median_low_prevalence` includes the exact-half boundary rather than a strict minority;
(5) the postmortem caveat no longer claims a uniform direction of bias. **No threshold, donor
requirement, benchmark target, control gene or project scope changed.**

Superseded hashes, kept so the change record is auditable:

| Artifact | Hash before the correction |
|---|---|
| `config/benchmarks.yaml` | `f8d51b908d04037075196f716aa8b046cefb679b96ca5daf6800217e157256b1` |
| `config/decision_contract.yaml` | `dd4b9f0bae0f3eb52ea1c4b0e5e959a6bc962f7687f959b36e0ff2a03da10566` |
| `config/liability_tiers.yaml` | `6c306201bf898b5bbe307ec17f49695b38c474ae213aedaf102a16f457bc0aea` |

**What freezing commits to.** `benchmarks.yaml` is never edited again; the one permitted revision
is a new file (`benchmarks.rev1.yaml`) citing the original published failures, and it may not be
informed by the holdout cohort. No benchmark score had been computed when these files were
frozen. **GSE16091 remains an untouched holdout:** not ingested, not normalized, thresholded or
batch-corrected with any pilot cohort, and it substantiates bulk expression replication only.

**What it does not commit to.** The thresholds in `decision_contract.yaml` are project-specific
heuristics for an exploratory ranking, not validated CAR-T safety thresholds; each carries a
prespecified sensitivity grid that is run and reported. The scoring contract — composite
weighting, Tier B aggregation — is deliberately *not* frozen here and freezes at the end of
Phase 1b.

---

## 6b. Phase 1b derived evidence (normal-tissue liability checkpoint, 2026-11-27)

Generated by `scripts/phase1b/run_phase1b.sh` under the configurations frozen on 2026-11-27
(section 6). All inputs are the staged pilot sources; nothing was re-downloaded, and GSE16091
was not opened.

| Artifact | Rows | Produced by |
|---|---|---|
| `candidate_universe.tsv` | 2,801 candidates | `candidate_universe.py` |
| `atlas_join_check.tsv` | 2 assays, both `identical` TRUE | `atlas_counts_export.R` |
| `atlas_excluded_assays.tsv` | 4 excluded by rule | `atlas_counts_export.R` |
| `atlas_features.tsv` | RNA 2,694 / ADT 0 of 2,801 measured | `atlas_counts_export.R` |
| `atlas_evidence.tsv` | 140,088 | `atlas_counts_export.R` |
| `marrow_donor_evidence.tsv` | 72,738 | `marrow_evidence.py` |
| `marrow_compartment_evidence.tsv` | 8,403 | `marrow_evidence.py` |
| `marrow_hsc_decisions.tsv` | 2,801 | `marrow_evidence.py` |
| `marrow_hsc_stability.tsv` | 2,694 | `marrow_evidence.py` |
| `census_donor_evidence.parquet` | 13,083,525 | `census_evidence.py` |
| `census_assay_evidence.tsv` | 55,380 | `census_evidence.py` |
| `census_compartment_evidence.tsv` | 47,073 | `census_evidence.py` |
| `gtex_tissue_evidence.tsv` | 53,219 | `gtex_evidence.py` |
| `gtex_organ_evidence.tsv` | 19,607 | `gtex_evidence.py` |
| `gtex_sensitivity.tsv` | 58,821 | `gtex_evidence.py` |
| `integrated_evidence_table.parquet` | 72,826 | `integrate_liability.py` |
| `liability_candidate_decisions.tsv` | 2,801 | `integrate_liability.py` |
| `coverage_census.tsv` | 3 decision states | `integrate_liability.py` |
| `missingness_crosstab.tsv` | 22 compartments x 4 causes | `integrate_liability.py` |
| `benchmark_liability_report.tsv` | 16 genes | `benchmark_liability_report.py` |
| `gse152048_ingest_check.tsv` | 11 patients | `validate_tumor_inputs.py` |
| `gse21257_ingest_check.tsv` | 53 samples | `validate_tumor_inputs.py` |
| `bone_smoke_test.tsv` (Phase 1) | 8,403 | `phase1/bone_smoke_test.py` |

Findings summary: `docs/phase1b_normal_liability_findings.md`.
Run logs and the resumable per-compartment cache are gitignored (regenerable).

**Pending input, recorded not guessed.** The GPL10295 probe-to-gene annotation is not in the
GSE21257 series matrix, so gene-level bulk prevalence cannot be computed yet. Probe IDs are in
`gse21257_probes.tsv`; fetching the platform table is the first action of the bulk step.

---

## 7. Pending — named inputs not yet fetched

Each gets its own section above when it is staged, with its release or version pinned.

| Input | Role | Pin to record |
|---|---|---|
| ~~GSE152048~~ | staged 2026-11-25 (§1.5) | — |
| ~~GSE21257~~ | staged 2026-11-25 (§1.7) | — |
| ~~GTEx v10~~ | staged 2026-11-25 (§1.9) | — |
| GSE245108 remaining healthy h5 matrices | HSC second source for the **production** per-source rule (8 of the healthy h5 files staged, §1.8) | GEO access date; AML rule as applied |
| GSE253355 matrices | Stromal cross-check (not pilot) | GEO access date |
| ~~Scoped normal single-cell expression for the five Tier A organs~~ | planned and extracting 2026-11-25 (§2.1); per-file sha256 in its `MANIFEST.tsv` | — |
| Human Protein Atlas | Protein/IHC evidence | release number (HPA reclassifies) |
| DepMap / CCLE | Dependency, cell-line expression | release (e.g. `25Qx`) |
| TARGET-OS | Bulk with outcome | portal + data release |
| GSE16091 | **Held-out** bulk cohort | Fetch only after the final configuration is recorded. Log the access date here when it is opened. |
