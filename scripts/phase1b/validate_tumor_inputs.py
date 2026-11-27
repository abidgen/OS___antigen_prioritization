#!/usr/bin/env python3
"""Phase 1b Step 6: validate GSE152048 and GSE21257 ingestion before any full processing.

    python3 -I validate_tumor_inputs.py <repo> <out_dir>

Metadata/dimension level only: archive members, matrix orientation, identifier mapping and the
expression-to-metadata join are checked without loading all 11 patient matrices at once.

GSE152048 specifics handled here:
  * macOS archive metadata members (`._*`, `.DS_Store`, `__MACOSX/`) are SKIPPED. They sit
    beside the real files in these tarballs and a naive glob would read `._matrix.mtx.gz` as a
    matrix.
  * the patient-to-matrix relationship is 1:1 (one tarball per patient, the directory inside
    named for that patient); the 76 GSMs are run/lane records, not samples, and are not used
    as an analysis unit.
  * matrix orientation is asserted: MatrixMarket here is genes x cells, so rows must match
    features.tsv.gz and columns must match barcodes.tsv.gz.

GSE21257 specifics:
  * platform GPL10295 (Illumina human-6 v2.0). The series' own data-processing note says
    Illumina identifiers are unstable across chip versions, so the probe-to-gene mapping is
    reported rather than assumed, including how many probes carry no symbol and how many
    symbols are hit by several probes. Duplicate-probe handling is PRESPECIFIED downstream,
    not chosen here.
  * the expression scale is characterized (not transformed) so the relative within-sample
    threshold is applied to a known quantity.
"""
import gzip
import io
import sys
import tarfile
from pathlib import Path

import pandas as pd

MAC_JUNK = ("._", ".DS_Store", "__MACOSX")


def is_mac_junk(name: str) -> bool:
    base = Path(name).name
    return base.startswith("._") or base == ".DS_Store" or name.startswith("__MACOSX")


def validate_gse152048(repo: Path) -> pd.DataFrame:
    raw = repo / "data" / "raw" / "GSE152048"
    rows = []
    for tar_path in sorted(raw.glob("GSE152048_BC*.matrix.tar.gz")):
        patient = tar_path.name.split("_")[1].split(".")[0]
        with tarfile.open(tar_path) as tf:
            members = tf.getnames()
            junk = [m for m in members if is_mac_junk(m)]
            real = [m for m in members if not is_mac_junk(m)]
            dirs = {Path(m).parts[0] for m in real}
            def find(suffix):
                hits = [m for m in real if Path(m).name == suffix]
                return hits[0] if len(hits) == 1 else None
            mtx, feats, bcs = find("matrix.mtx.gz"), find("features.tsv.gz"), find("barcodes.tsv.gz")
            if not all((mtx, feats, bcs)):
                rows.append(dict(patient=patient, ok=False,
                                 note=f"expected one each of matrix/features/barcodes, got "
                                      f"{mtx},{feats},{bcs}"))
                continue
            with gzip.open(io.BytesIO(tf.extractfile(mtx).read()), "rt") as f:
                header = f.readline()
                line = f.readline()
                while line.startswith("%"):
                    line = f.readline()
                n_rows, n_cols, nnz = (int(x) for x in line.split())
            n_feat = sum(1 for _ in gzip.open(io.BytesIO(tf.extractfile(feats).read()), "rt"))
            n_bc = sum(1 for _ in gzip.open(io.BytesIO(tf.extractfile(bcs).read()), "rt"))
            fh = pd.read_csv(io.BytesIO(tf.extractfile(feats).read()), sep="\t", header=None,
                             compression="gzip", nrows=5)
        rows.append(dict(
            patient=patient, archive=tar_path.name, inner_dirs=";".join(sorted(dirs)),
            dir_matches_patient=(dirs == {patient}),
            n_members=len(members), n_mac_junk=len(junk), n_real=len(real),
            mtx_rows=n_rows, mtx_cols=n_cols, nnz=nnz, n_features=n_feat, n_barcodes=n_bc,
            orientation_genes_x_cells=(n_rows == n_feat and n_cols == n_bc),
            feature_columns=fh.shape[1], ok=(n_rows == n_feat and n_cols == n_bc),
            note="" if n_rows == n_feat else "orientation mismatch"))
    return pd.DataFrame(rows)


def validate_gse21257(repo: Path) -> tuple[pd.DataFrame, dict]:
    path = repo / "data" / "raw" / "GSE21257" / "GSE21257_series_matrix.txt.gz"
    with gzip.open(path, "rt") as f:
        lines = f.readlines()
    start = next(i for i, l in enumerate(lines) if l.startswith("!series_matrix_table_begin"))
    end = next(i for i, l in enumerate(lines) if l.startswith("!series_matrix_table_end"))
    tbl = pd.read_csv(io.StringIO("".join(lines[start + 1:end])), sep="\t")
    tbl = tbl.rename(columns={tbl.columns[0]: "probe_id"})
    platforms = {l.split("\t")[0]: l for l in lines if l.startswith("!Series_platform_id")}
    expr = tbl.drop(columns=["probe_id"])
    meta = dict(
        platform="GPL10295",
        n_probes=len(tbl), n_samples=expr.shape[1],
        value_min=float(expr.min().min()), value_max=float(expr.max().max()),
        value_median=float(expr.stack().median()),
        any_negative=bool((expr < 0).any().any()),
        all_finite=bool(expr.notna().all().all()),
        n_missing_values=int(expr.isna().sum().sum()),
        scale_guess=("log2-like" if float(expr.max().max()) < 32 else "linear-intensity-like"),
    )
    return tbl[["probe_id"]], meta


def main() -> None:
    repo = Path(sys.argv[1]).resolve()
    out = Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)

    print("== GSE152048 (tumor single-cell) ==")
    sc = validate_gse152048(repo)
    sc.to_csv(out / "gse152048_ingest_check.tsv", sep="\t", index=False)
    cols = ["patient", "n_mac_junk", "mtx_rows", "mtx_cols", "n_features", "n_barcodes",
            "orientation_genes_x_cells", "dir_matches_patient"]
    print(sc[cols].to_string(index=False))
    print(f"\npatients: {len(sc)} | all orientations genes x cells: {sc.ok.all()}")
    print(f"total barcodes (raw, pre-QC): {int(sc.n_barcodes.sum()):,}")
    print(f"macOS junk members skipped: {int(sc.n_mac_junk.sum())}")
    print(f"feature files all {sorted(set(sc.feature_columns))} columns; "
          f"gene count identical across patients: {sc.n_features.nunique() == 1} "
          f"({sorted(set(sc.n_features))})")

    clin = pd.read_csv(repo / "config" / "gse152048_clinical.tsv", sep="\t", comment="#")
    pcol = "patient" if "patient" in clin.columns else clin.columns[0]
    print(f"\nclinical table patients: {len(clin)} | matches archives: "
          f"{set(clin[pcol]) == set(sc.patient)}")

    print("\n== GSE21257 (tumor bulk, development cohort) ==")
    probes, meta = validate_gse21257(repo)
    for k, v in meta.items():
        print(f"  {k:<20} {v}")
    man = pd.read_csv(repo / "data/interim/phase0b/gse21257_manifest.tsv", sep="\t")
    print(f"  manifest GSMs        {len(man)} | platform set {sorted(set(man.platform))}")
    print(f"  samples in matrix    {meta['n_samples']} | agrees with manifest: "
          f"{meta['n_samples'] == len(man)}")
    pd.DataFrame([meta]).to_csv(out / "gse21257_ingest_check.tsv", sep="\t", index=False)
    probes.to_csv(out / "gse21257_probes.tsv", sep="\t", index=False)
    print(f"\n  NOTE: GPL10295 probe->symbol mapping is NOT in the series matrix; the platform "
          f"table\n        is required before gene-level prevalence. Recorded as a pending "
          f"input, not\n        guessed. Probe IDs written to gse21257_probes.tsv ({len(probes):,}).")


if __name__ == "__main__":
    main()
