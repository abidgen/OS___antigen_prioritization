#!/usr/bin/env python3
"""Prespecified detection-threshold sensitivity for the tumor axes.

    python3 -I tumor_threshold_sensitivity.py <repo> <out_dir>

The contract's scRNA detection fraction is 0.10 with a prespecified grid of 0.05 and 0.20
(decision_contract thresholds.detection_fraction.scRNA). At the primary threshold only 19 of
2,237 evaluable genes reach `high_malignant`, and all four scoreable benchmarks fail the tumor
axes. This sweep separates two explanations that look identical in the primary table:

  (a) the biology is genuinely absent in called malignant cells, or
  (b) the threshold is stringent relative to this cohort's sequencing depth, where a gene needs
      at least one UMI in >=10% of cells and the median cell carries ~1,580 genes.

Nothing here changes the primary result: the frozen threshold stays 0.10.
"""
import sys
from pathlib import Path
import pandas as pd


def main():
    repo, out = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
    sys.path.insert(0, str(repo / "src"))
    from scoring import contract as K
    from scoring.tumor import PatientTumor, localization, tumor_signal

    C = K.load()
    pp = pd.read_parquet(out / "tumor_patient_expression.parquet")
    bench = [b["gene"] for b in C.benchmarks["benchmarks"]]
    ctl = C.benchmarks["controls"]
    stromal = [g["gene"] for g in ctl["stromal_signal"]["genes"]]
    taus = [C.detection_threshold("cell")] + C.detection_sensitivity_grid("cell")

    NONMAL = [c[len("nonmal_"):-len("_cells")] for c in pp.columns
              if c.startswith("nonmal_") and c.endswith("_cells")]
    rows, bench_rows = [], []
    for tau in sorted(set(taus)):
        cats = {}
        for gene, g in pp.groupby("gene"):
            pts = []
            for r in g.itertuples():
                nonmal = {}
                for lin in NONMAL:
                    n = getattr(r, f"nonmal_{lin}_cells", None)
                    if n and n > 0:
                        nonmal[lin] = (int(n), int(getattr(r, f"nonmal_{lin}_detected", 0)))
                pts.append(PatientTumor(gene=gene, patient=r.patient,
                                        n_malignant=int(r.n_malignant),
                                        n_malignant_detected=int(r.n_malignant_detected),
                                        nonmalignant=nonmal))
            ts = tumor_signal(pts, C, gene=gene, tau=tau)
            cats[ts.label] = cats.get(ts.label, 0) + 1
            if gene in bench or gene in stromal:
                loc = localization(pts, C, gene=gene, tau=tau)
                bench_rows.append(dict(gene=gene, tau=tau, kind=
                                       "benchmark" if gene in bench else "stromal_control",
                                       tumor_signal=ts.label, localization=loc.cohort_call,
                                       median_f=ts.median_f,
                                       n_detected_patients=ts.n_detected_patients,
                                       n_evaluable=ts.n_evaluable,
                                       majority=ts.majority_detected))
        rows.append(dict(tau=tau, is_primary=(tau == C.detection_threshold("cell")), **cats))
    s = pd.DataFrame(rows).fillna(0)
    s.to_csv(out / "tumor_threshold_sensitivity.tsv", sep="\t", index=False)
    b = pd.DataFrame(bench_rows)
    b.to_csv(out / "tumor_threshold_sensitivity_benchmarks.tsv", sep="\t", index=False)
    print("== tumor_signal category counts by detection threshold ==")
    print(s.to_string(index=False))
    print("\n== benchmarks and stromal controls across the grid ==")
    print(b.sort_values(["kind", "gene", "tau"]).to_string(index=False))
    print("\nThe frozen primary threshold is 0.10 and is unchanged. This table shows how much "
          "of the\nbenchmark outcome is threshold-driven rather than absent signal.")


if __name__ == "__main__":
    main()
