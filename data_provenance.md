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

Status: **DRAFT, 2026-11-25.** Phase 0b inputs only. Pilot inputs not yet fetched are listed as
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

**To do:** values from these files feed the analysis (the GSE245108 panel check and the
GSE253355 donor ages), so the files should be re-staged under `data/raw/` by a fetch script
before Phase 1b, so that their immutability is enforced rather than assumed.

---

## 4. Derived extracts that are expensive to rebuild (not versioned)

| Path | Built | From | sha256 |
|---|---|---|---|
| `data/interim/phase0b/cite_annotated_metadata.tsv` | 2026-11-23 15:04 | `20250502_Annotated_BM_map.RDS` inside `20250917_cite.zip` (`export_seurat_meta.R`) | `8124014cc10f661de222f21623274c9eee3dd90f69ff9630ab09cf271c91d356` |
| `data/interim/extract_cite_meta/*.RDS` | 2026-11-23 15:00–15:03 | unzipped from `20250917_cite.zip` | — (byte copies of zip members; verify via the zip md5) |
| `data/interim/extract_spatial/adata_spatial_annotated.h5ad` | 2026-11-23 15:00 | unzipped from `20250917_spatial.zip` | — (as above) |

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

| Artifact | State | sha256 | Commit |
|---|---|---|---|
| `config/benchmarks.yaml` | **DRAFT, not frozen** | *(record at freeze)* | *(record at freeze)* |
| `config/liability_tiers.yaml` | PROVISIONAL; `marrow_HSC.floor_decision: OPEN` | n/a until frozen | — |

At freeze: `sha256sum config/benchmarks.yaml`, fill in the row, and commit both files together in
a commit containing nothing else. The file must be frozen before any benchmark score is
computed.

---

## 7. Pending — named inputs not yet fetched

Each gets its own section above when it is staged, with its release or version pinned.

| Input | Role | Pin to record |
|---|---|---|
| GSE152048 | Tumor single-cell (11 patients) | GEO access date; sha256 of the 11 `BC{n}.matrix.tar.gz` |
| GSE21257 | Bulk, pilot cohort (53) | GEO access date; series-matrix sha256 |
| GTEx | Normal bulk | **v10**; file names + sha256 |
| GSE245108 (healthy donors) | HSC second source, *only if the HSC floor decision is pool or per-source* | GEO access date; AML exclusion rule as applied |
| GSE253355 matrices | Stromal cross-check (not pilot) | GEO access date |
| Human Protein Atlas | Protein/IHC evidence | release number (HPA reclassifies) |
| DepMap / CCLE | Dependency, cell-line expression | release (e.g. `25Qx`) |
| TARGET-OS | Bulk with outcome | portal + data release |
| GSE16091 | **Held-out** bulk cohort | Fetch only after the final configuration is recorded. Log the access date here when it is opened. |
