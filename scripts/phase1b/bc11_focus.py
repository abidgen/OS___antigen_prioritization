#!/usr/bin/env python3
"""Check 5: focused scrutiny of BC11, whose cells are ~92% uncertain-lineage.

    python3 -I bc11_focus.py <repo> <out_dir> [PATIENT]

BC11 is the patient most exposed to the decision that `uncertain` lineage stays a malignancy
candidate: 9,612 of its 10,424 cells carry no nameable marker profile. If its malignant calls
rest entirely on CNV evidence, that must be visible rather than folded into a cohort total.

The same rule is applied to BC11 as to every other patient. No patient-specific exception is
made, and if the rule leaves BC11 with few or no malignant cells, that is the finding.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def main() -> None:
    repo = Path(sys.argv[1]).resolve()
    out = Path(sys.argv[2])
    patient = sys.argv[3] if len(sys.argv) > 3 else "BC11"
    sys.path.insert(0, str(repo / "src"))
    import anndata as ad
    from scoring import contract as K
    from scoring.annotate import MARKERS

    C = K.load()
    adata = ad.read_h5ad(out / "tumor_classified.h5ad")
    obs = adata.obs
    sub = obs[obs.patient.astype(str) == patient]
    print(f"=== {patient}: {len(sub):,} cells of {len(obs):,} in the cohort ===")

    # --- 1. reference adequacy
    man = pd.read_csv(out / "infercnv_input_manifest.tsv", sep="\t").set_index("patient")
    r = man.loc[patient]
    print(f"\nreference cells: {int(r.n_reference):,} | observation: {int(r.n_observation):,} "
          f"| sufficient: {bool(r.reference_sufficient)}")
    print("reference composition by lineage:")
    ref_lin = sub[sub.lineage.isin(("T_NK", "myeloid", "B_plasma", "endothelial"))]
    print(ref_lin.lineage.value_counts().to_string())

    # --- 2. classification outcome under the common rule
    print(f"\n== classes under the SAME rule as every other patient ==")
    print(sub.cell_class.value_counts().to_string())
    print("\nreasons:")
    print(sub.classification_reason.value_counts().to_string())
    print("\nevidence confidence:")
    print(sub.evidence_confidence.value_counts().to_string())

    # --- 3. CNV score distributions
    print("\n== CNV burden and consensus correlation ==")
    for cl, g in sub.groupby("cell_class", observed=True):
        print(f"  {cl:<16} n={len(g):>6,} burden median "
              f"{g.cnv_burden.median():.4f} (p05 {g.cnv_burden.quantile(.05):.4f}, "
              f"p95 {g.cnv_burden.quantile(.95):.4f}) | corr median "
              f"{g.cnv_correlation.median():.3f}")
    bimodal = sub.cnv_burden.dropna()
    if len(bimodal):
        hist, edges = np.histogram(bimodal, bins=12)
        print("\n  burden histogram:")
        for h, e in zip(hist, edges):
            print(f"    {e:.3f} {'#' * max(1, int(40 * h / hist.max())):<40} {h:,}")

    # --- 4. chromosome-scale coherence
    d = out / "infercnv_output" / patient
    resid_f = d / "residuals.tsv.gz"
    if resid_f.exists():
        resid = pd.read_csv(resid_f, sep="\t", index_col=0)
        genes = pd.read_csv(d / "cnv_genes.tsv", sep="\t").set_index("gene")
        cells = pd.read_csv(d / "cnv_cells.tsv", sep="\t")
        ref = pd.Index(cells.loc[cells.group == "reference", "cell"])
        chrs = genes.reindex(resid.index).chr.values
        mal = sub.index[sub.cell_class == "malignant"].intersection(resid.columns)
        nonmal = sub.index[sub.cell_class == "non_malignant"].intersection(resid.columns)
        rows = []
        for c in sorted(set(chrs), key=lambda x: (len(x), x)):
            m = chrs == c
            rows.append(dict(chromosome=c, n_genes=int(m.sum()),
                             reference_mean=round(float(resid.loc[m, resid.columns.intersection(ref)].mean().mean()), 4),
                             malignant_mean=round(float(resid.loc[m, mal].mean().mean()), 4) if len(mal) else None,
                             nonmalignant_mean=round(float(resid.loc[m, nonmal].mean().mean()), 4) if len(nonmal) else None))
        ch = pd.DataFrame(rows)
        ch.to_csv(out / f"{patient}_chromosome_profile.tsv", sep="\t", index=False)
        print(f"\n== per-chromosome mean residual ({patient}) ==")
        print(ch.to_string(index=False))
        if len(mal):
            dev = (ch.malignant_mean - ch.reference_mean).abs()
            print(f"\nlargest malignant-vs-reference chromosome deviation: "
                  f"{dev.max():.4f} on {ch.chromosome[dev.idxmax()]}")
            print("Coherent chromosome-scale departure from the reference is what distinguishes "
                  "aneuploid\ncells from noise. A flat profile would mean the malignant calls "
                  "rest on scattered\nper-gene noise, not on copy-number structure.")

    # --- 5. markers, depth, doublets
    print("\n== QC characteristics vs the rest of the cohort ==")
    rest = obs[obs.patient.astype(str) != patient]
    for col in ("total_counts", "n_genes_by_counts", "pct_counts_mt", "doublet_score"):
        if col in obs.columns:
            print(f"  {col:<22} {patient} median {sub[col].median():>10.2f} | "
                  f"cohort median {rest[col].median():>10.2f}")
    dump = out / "doublet_scores" / f"{patient}.tsv.gz"
    if dump.exists():
        dd = pd.read_csv(dump, sep="\t")
        print(f"  doublets predicted      {int(dd.predicted_doublet.sum())} of {len(dd):,} "
              f"(uncertain in both directions; see doublet_verification.tsv)")

    print("\n== marker-panel scores, this patient vs the rest ==")
    score_cols = [c for c in obs.columns if c.startswith("score_")]
    cmp = pd.DataFrame({patient: sub[score_cols].mean(), "cohort": rest[score_cols].mean()})
    cmp["difference"] = (cmp[patient] - cmp["cohort"]).round(3)
    print(cmp.round(3).to_string())
    print("\nA uniformly low profile across every panel is what `uncertain` means here: no "
          "lineage\nasserts itself, which is not evidence of being normal.")

    sub[["patient", "leiden", "lineage", "lineage_margin", "cell_class",
         "classification_reason", "evidence_confidence", "cnv_burden", "cnv_correlation",
         "total_counts", "pct_counts_mt"]].to_csv(
        out / f"{patient}_cells.tsv.gz", sep="\t", index=True)
    print(f"\nwrote {out / f'{patient}_cells.tsv.gz'} and the chromosome profile")


if __name__ == "__main__":
    main()
