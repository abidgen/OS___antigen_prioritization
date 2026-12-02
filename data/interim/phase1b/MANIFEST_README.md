# Manifests in this directory — what a clone can and cannot verify

Each `*MANIFEST*.txt` here is an **immutable published snapshot**: `sha256  bytes  path`, one
line per recorded output. Verify the whole set with

```bash
python3 -I scripts/phase1b/make_manifest.py data/interim/phase1b --verify-only   # exit 1 on drift
```

`make_manifest.py` refuses to overwrite an existing manifest. A correction is published as a new
versioned file whose header states what it supersedes; the earlier snapshot stays on disk.

## Expected verification result

| Manifest | Entries | Expected |
|---|---|---|
| `TUMOR_PHASE_MANIFEST.txt` | 34 | all verify |
| `FULL_FEATURE_MANIFEST.txt` | 4 | all verify |
| `SENSITIVITY_MANIFEST_v2.txt` | 32 | all verify |
| `INTEGRATED_PILOT_MANIFEST.txt` | 13 | all verify |
| `SENSITIVITY_MANIFEST.txt` (v1) | 7 | **6 drifted, by design** — superseded by `_v2`; the drift is the documented full-feature correction, recorded in `docs/phase1b_final_pilot_report.md` |

So `--verify-only` **exits 1 on a correct tree** while v1 remains superseded. Exit 0 would mean
the v1 snapshot had been silently rewritten. Treat a run that prints no per-manifest lines as
broken rather than clean.

## Five manifest-referenced files are deliberately not in Git

They are hashed and recorded, but excluded by `.gitignore` as reference resources, parquet
duplicates of a committed TSV, or cell-level intermediates. **A fresh clone cannot verify these
five lines**; every other line verifies from the repo alone.

| File | Size | Why excluded | How to regenerate |
|---|---|---|---|
| `gpl10295_probe_map.tsv` | 5.2M | downloaded reference, not ours | `scripts/phase1b/fetch_gpl_annot.sh` then `gpl10295_probe_map.py` |
| `tumor_lesion_subgroups.tsv` | 784K | cell-level intermediate | `scripts/phase1b/tumor_qc.py` |
| `tumor_full_feature_patient_expression.parquet` | 732K | parquet duplicate of a committed TSV | `scripts/phase1b/full_feature_evidence.py` |
| `classification_strict_variant.tsv.gz` | 460K | cell-level variant labels | `scripts/phase1b/classification_downstream_sensitivity.py` |
| `integrated_pilot_candidate_evidence.parquet` | 240K | parquet duplicate of the committed `.tsv.gz` | `scripts/phase1b/integrated_pilot_evidence.py` |

Regenerating a file does not reproduce its recorded hash bit-for-bit in every case (compression
and parquet metadata are not canonical). The recorded hash proves the file has not changed on the
machine that produced it; it is not a cross-machine build attestation.

Large matrices, inferCNV objects, H5AD files, remaining cell-level intermediates and all logs
are outside Git by policy and are not manifest-recorded.
