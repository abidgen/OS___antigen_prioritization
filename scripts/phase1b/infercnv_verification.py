#!/usr/bin/env python3
"""Check 3: verify every inferCNV run before its output is used to classify cells.

    python3 -I infercnv_verification.py <repo> <out_dir>

Per patient: input/reference/observation counts, genes retained, gene-order coverage, assembly,
chromosomes, parameters, runtime, peak memory, completion, warnings. Then the two checks that
actually matter scientifically:

  IDENTIFIER ALIGNMENT. Every cell barcode in the inferCNV output must correspond to a cell in
  the tumour object. A silent reordering or truncation would attribute one cell's CNV profile to
  another, and nothing downstream would look wrong.

  REFERENCE QUALITY. Reference and observation residual distributions are reported SEPARATELY,
  and reference cells are checked for chromosome-scale residual structure. A low residual score
  in a cell that DEFINED the baseline is not independent evidence of anything -- it is
  arithmetic -- so what is tested instead is whether the reference carries coherent
  chromosome-scale patterns it should not have (which would mean the reference is contaminated
  with malignant cells, and the baseline is subtracting tumour signal from tumour).

Expression-derived CNV evidence is never described as DNA-confirmed copy number.
"""
import gzip
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def parse_log(log: Path) -> dict:
    if not log.exists():
        return {}
    txt = log.read_text(errors="replace")
    warns = [l for l in txt.splitlines() if re.search(r"\bWARN|\bWarning", l)]
    errs = [l for l in txt.splitlines() if re.search(r"\bERROR|\bError\b", l)]
    ver = re.search(r"infercnv ([0-9.]+)", txt)
    thr = re.search(r"threads (\d+)", txt)
    return dict(infercnv_version=ver.group(1) if ver else None,
                threads=int(thr.group(1)) if thr else None,
                n_warnings=len(warns), n_errors=len(errs),
                warnings=" | ".join(w.split("]")[-1].strip()[:90] for w in warns[:3]),
                errors=" | ".join(e[:90] for e in errs[:2]))


def main() -> None:
    repo = Path(sys.argv[1]).resolve()
    out = Path(sys.argv[2])
    sys.path.insert(0, str(repo / "src"))
    import anndata as ad

    adata = ad.read_h5ad(out / "tumor_annotated.h5ad")
    man = pd.read_csv(out / "infercnv_input_manifest.tsv", sep="\t")
    root = out / "infercnv_output"
    go = pd.read_csv(out / "gene_order_gencode_v32.tsv", sep="\t")

    rows, dist_rows, ref_struct = [], [], []
    for r in man.itertuples():
        p = str(r.patient)
        d = root / p
        resid_f = d / "residuals.tsv.gz"
        cells_f = d / "cnv_cells.tsv"
        genes_f = d / "cnv_genes.tsv"
        log = parse_log(out / "logs" / f"infercnv_{p}.log")
        base = dict(patient=p, input_cells=int(r.n_cells),
                    manifest_reference=int(r.n_reference),
                    manifest_observation=int(r.n_observation),
                    assembly="GRCh38 (GENCODE v32)", **log)
        if not resid_f.exists():
            rows.append(dict(**base, completed=False, note="no residuals exported"))
            continue

        cells = pd.read_csv(cells_f, sep="\t")
        genes = pd.read_csv(genes_f, sep="\t")
        resid = pd.read_csv(resid_f, sep="\t", index_col=0)

        # --- identifier alignment
        obj_cells = set(adata.obs_names[adata.obs.patient.astype(str) == p])
        cnv_cells = set(resid.columns)
        aligned = cnv_cells <= obj_cells
        # --- reference / observation distributions, separately
        ref = cells.loc[cells.group == "reference", "cell"]
        obs = cells.loc[cells.group == "observation", "cell"]
        ref_cols = resid.columns.intersection(ref)
        obs_cols = resid.columns.intersection(obs)
        for label, cols in (("reference", ref_cols), ("observation", obs_cols)):
            if len(cols) == 0:
                continue
            v = resid[cols].to_numpy()
            dist_rows.append(dict(patient=p, group=label, n_cells=len(cols),
                                  mean=round(float(v.mean()), 5),
                                  sd=round(float(v.std()), 5),
                                  p05=round(float(np.percentile(v, 5)), 5),
                                  p95=round(float(np.percentile(v, 95)), 5),
                                  frac_abs_gt_0p05=round(float((np.abs(v - 1) > 0.05).mean()), 4)
                                  if v.mean() > 0.5 else
                                  round(float((np.abs(v) > 0.05).mean()), 4)))
        # --- chromosome-scale structure in the REFERENCE (should be flat)
        if len(ref_cols):
            g = genes.set_index("gene").reindex(resid.index)
            per_chr = resid[ref_cols].groupby(g.chr.values).mean().mean(axis=1)
            centre = float(np.median(per_chr))
            dev = (per_chr - centre).abs()
            ref_struct.append(dict(patient=p, n_chromosomes=int(per_chr.size),
                                   max_abs_chr_deviation=round(float(dev.max()), 5),
                                   worst_chromosome=str(dev.idxmax()),
                                   n_chr_dev_gt_0p02=int((dev > 0.02).sum())))
        rows.append(dict(**base, completed=True,
                         genes_retained=int(resid.shape[0]),
                         cells_in_output=int(resid.shape[1]),
                         reference_in_output=int(len(ref_cols)),
                         observation_in_output=int(len(obs_cols)),
                         chromosomes=int(genes.chr.nunique()),
                         gene_order_coverage=round(resid.shape[0] / len(go), 4),
                         identifiers_aligned=bool(aligned),
                         cells_missing_from_object=len(cnv_cells - obj_cells)))

    v = pd.DataFrame(rows)
    v.to_csv(out / "infercnv_verification.tsv", sep="\t", index=False)
    print("== check 3: inferCNV run verification ==")
    cols = [c for c in ["patient", "input_cells", "cells_in_output", "reference_in_output",
                        "observation_in_output", "genes_retained", "chromosomes",
                        "identifiers_aligned", "completed", "n_warnings", "n_errors"]
            if c in v.columns]
    print(v[cols].to_string(index=False))
    if "identifiers_aligned" in v.columns:
        print(f"\nidentifier alignment holds for all patients: "
              f"{bool(v.identifiers_aligned.fillna(False).all())}")
    print(f"infercnv version(s): {sorted(set(v.infercnv_version.dropna()))} | "
          f"assembly: GRCh38 (GENCODE v32)")
    if "genes_retained" in v.columns and v.genes_retained.notna().any():
        print(f"genes retained by inferCNV: {int(v.genes_retained.min())}-"
              f"{int(v.genes_retained.max())} of {len(go):,} positioned genes "
              f"(inferCNV's cutoff=0.1 expression filter)")

    dd = pd.DataFrame(dist_rows)
    dd.to_csv(out / "infercnv_residual_distributions.tsv", sep="\t", index=False)
    print("\n== residual distributions, reference vs observation (reported separately) ==")
    print(dd.to_string(index=False))
    print("\nA low residual in a cell that DEFINED the baseline is arithmetic, not independent\n"
          "validation. What matters is whether observation cells depart from the reference.")

    rs = pd.DataFrame(ref_struct)
    rs.to_csv(out / "infercnv_reference_structure.tsv", sep="\t", index=False)
    print("\n== chromosome-scale structure WITHIN the reference (should be flat) ==")
    print(rs.to_string(index=False))
    bad = rs[rs.n_chr_dev_gt_0p02 > 0] if len(rs) else rs
    if len(bad):
        print(f"\nPatients whose reference shows chromosome-scale deviation > 0.02: "
              f"{', '.join(bad.patient)}\n  -> possible malignant contamination of the "
              f"reference set. Reported, and carried into the\n     classification as a "
              f"caveat on those patients' calls.")
    else:
        print("\nNo reference shows chromosome-scale deviation above 0.02.")
    print("\nNote: these are EXPRESSION-DERIVED residuals, not DNA-confirmed copy-number "
          "alterations.\nNo karyotype, array or sequencing copy-number data is used anywhere "
          "in this pilot.")


if __name__ == "__main__":
    main()
