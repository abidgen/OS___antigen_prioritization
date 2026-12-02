#!/usr/bin/env python3
"""Item 3: controlled within-patient UMI downsampling, a diagnostic sensitivity analysis.

    python3 -I depth_downsampling.py <repo> <out_dir>

The detection fraction is associated with sequencing depth across the 11 patients (see
docs/benchmark_failure_investigation.md 2.1). That association is observational: depth is
confounded with cohort composition, histology and cell count. This experiment makes the
comparison within patients instead, by removing depth rather than inferring its effect.

METHOD. Each cell's counts are thinned to a target depth: a cell with total UMIs T keeps each
transcript with probability p = min(1, target / T), so a gene with count n becomes
Binomial(n, p). Thinning only ever REMOVES reads. Nothing is imputed, no undetected transcript
is filled in, and no shallow sample is extrapolated to a hypothetical higher depth -- the
analysis runs in one direction only, from deeper to shallower.

DEPTH LEVELS, PRESPECIFIED FROM THE OBSERVED DISTRIBUTION and not from any recovery outcome:
the minimum, 25th percentile and median of the eleven patients' own median UMI counts, rounded
to the nearest 100. These are properties of the cohort's depth distribution; no benchmark or
candidate gene was consulted in choosing them. A patient already at or below a level is left
unthinned at that level and recorded as such, because raising its depth is not possible and
pretending otherwise would be extrapolation.

Seeds are fixed (0, 1, 2 -> three independent replicates per level) so every number is
reproducible. The existing malignant-cell classifications and raw counts are used as they
stand; nothing is re-QC'd, re-clustered or re-classified.

This is diagnostic. It changes no primary result and proposes no revision.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

SEEDS = (0, 1, 2)


def main() -> None:
    repo, out = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
    sys.path.insert(0, str(repo / "src"))
    import anndata as ad
    from scoring import contract as K
    from scoring.benchmarks import control_genes, gd2_proxy_genes
    from scoring.malignancy import MALIGNANT
    from scoring.tumor import PatientTumor, tumor_signal

    C = K.load()
    tau = C.tumor_detect_fraction
    adata = ad.read_h5ad(out / "tumor_classified.h5ad")
    obs = adata.obs
    patients = sorted(obs.patient.astype(str).unique())

    med = obs.groupby("patient", observed=True).total_counts.median()
    levels = sorted({int(round(v / 100.0) * 100) for v in
                     (med.min(), med.quantile(0.25), med.median())})
    lv = pd.DataFrame({"level_target_median_umis": levels,
                       "derived_from": ["min of patient medians",
                                        "25th percentile of patient medians",
                                        "median of patient medians"][:len(levels)],
                       "chosen_before_any_gene_was_read": True})
    lv.to_csv(out / "downsampling_levels.tsv", sep="\t", index=False)
    print("== observed per-patient median UMIs ==")
    print(med.round(0).astype(int).to_string())
    print(f"\n== prespecified depth levels (from the distribution above, not from recovery) ==")
    print(lv.to_string(index=False))

    ctl = control_genes(C)
    bench = [b["gene"] for b in C.benchmarks["benchmarks"]]
    dec = pd.read_csv(out / "liability_candidate_decisions.tsv", sep="\t")
    el40 = sorted(dec[dec.decision == "eligible_for_exploratory_ranking"].gene)
    genes = [g for g in dict.fromkeys(bench + list(ctl["stromal_signal"])
                                      + list(ctl["normal_tissue_liability"]) + el40
                                      + list(gd2_proxy_genes(C))) if g in adata.var_names]
    print(f"\ngenes evaluated: {len(genes)} "
          f"({len(bench)} benchmarks, {len(ctl['stromal_signal'])} stromal controls, "
          f"{len([g for g in el40 if g in adata.var_names])} measurable liability-eligible)")

    counts = adata.layers["counts"]
    counts = counts.tocsc() if sp.issparse(counts) else sp.csc_matrix(counts)
    gi = {g: adata.var_names.get_loc(g) for g in genes}
    pats = obs.patient.astype(str).to_numpy()
    mal = (obs.cell_class.astype(str) == MALIGNANT).to_numpy()
    total = obs.total_counts.to_numpy().astype(float)

    raw = {g: np.asarray(counts[:, gi[g]].todense()).ravel().astype(np.int64) for g in genes}

    rows = []
    for g in genes:
        d = raw[g]
        for p in patients:
            pm = (pats == p) & mal
            n = int(pm.sum())
            if not n:
                continue
            rows.append(dict(gene=g, patient=p, level="observed", seed=None,
                             n_malignant=n, n_detected=int((d[pm] > 0).sum()),
                             detection_fraction=float((d[pm] > 0).mean()),
                             median_umis_used=float(np.median(total[pm])),
                             thinned=False))
    for level in levels:
        keep_p = np.minimum(1.0, level / np.maximum(total, 1.0))
        thinned_any = keep_p < 1.0
        for seed in SEEDS:
            rng = np.random.default_rng(seed)
            for g in genes:
                d = raw[g]
                td = rng.binomial(d, keep_p)
                for p in patients:
                    pm = (pats == p) & mal
                    n = int(pm.sum())
                    if not n:
                        continue
                    rows.append(dict(
                        gene=g, patient=p, level=str(level), seed=seed, n_malignant=n,
                        n_detected=int((td[pm] > 0).sum()),
                        detection_fraction=float((td[pm] > 0).mean()),
                        median_umis_used=float(np.median(
                            np.minimum(total[pm], float(level)))),
                        thinned=bool(thinned_any[pm].any())))
        print(f"  level {level:>6,}: thinned cells "
              f"{int(thinned_any.sum()):,} of {len(total):,} "
              f"({thinned_any.mean():.1%}); untouched cells already at or below it")
    d = pd.DataFrame(rows)
    d.to_csv(out / "downsampling_detection_sensitivity.tsv", sep="\t", index=False)

    # average over seeds for reporting; the per-seed rows stay in the file
    agg = (d.groupby(["gene", "patient", "level"], as_index=False)
             .agg(n_malignant=("n_malignant", "first"),
                  detection_fraction=("detection_fraction", "mean"),
                  detection_fraction_sd=("detection_fraction", "std"),
                  any_thinning=("thinned", "any")))
    print("\n== patient-level malignant detection fraction, observed vs each depth level ==")
    for g in bench:
        if g not in gi:
            continue
        piv = agg[agg.gene == g].pivot_table(index="patient", columns="level",
                                             values="detection_fraction", aggfunc="first")
        cols = ["observed"] + [str(l) for l in levels]
        print(f"\n--- {g} ---")
        print(piv[[c for c in cols if c in piv.columns]].round(4).to_string())

    print("\n== cohort axis under each depth level (mean over the three seeds) ==")
    srows = []
    for level in ["observed"] + [str(l) for l in levels]:
        for g in genes:
            sub = agg[(agg.gene == g) & (agg.level == level)]
            pts = [PatientTumor(gene=g, patient=r.patient, n_malignant=int(r.n_malignant),
                                n_malignant_detected=int(round(r.detection_fraction
                                                               * r.n_malignant)),
                                gene_measured=True)
                   for r in sub.itertuples()]
            ts = tumor_signal(pts, C, gene=g)
            srows.append(dict(level=level, gene=g, tumor_signal=ts.label,
                              median_detection_fraction=ts.median_f,
                              n_patients_meeting_threshold=sum(
                                  1 for q in pts if q.is_evaluable(C)
                                  and (q.f_malignant or 0) >= tau),
                              is_benchmark=g in bench,
                              is_stromal_control=g in set(ctl["stromal_signal"]),
                              is_liability_eligible=g in set(el40)))
    S = pd.DataFrame(srows)
    print(S[S.is_benchmark].pivot_table(index="gene", columns="level",
                                        values="median_detection_fraction",
                                        aggfunc="first").round(4).to_string())
    print("\n  tumor_signal:")
    print(S[S.is_benchmark].pivot_table(index="gene", columns="level", values="tumor_signal",
                                        aggfunc="first").to_string())
    print("\n== stromal controls ==")
    print(S[S.is_stromal_control].pivot_table(index="gene", columns="level",
                                              values="median_detection_fraction",
                                              aggfunc="first").round(4).to_string())
    print("\n== liability-eligible candidates meeting the threshold in >= 1 patient ==")
    e = S[S.is_liability_eligible]
    for level in ["observed"] + [str(l) for l in levels]:
        s = e[e.level == level]
        print(f"  level {level:<10} {int((s.n_patients_meeting_threshold > 0).sum()):>2} of "
              f"{len(s)} | moderate/high "
              f"{int(s.tumor_signal.isin(['moderate', 'high_malignant']).sum()):>2}")

    print("\n== how much of the detection fraction depth explains, WITHIN patient ==")
    deepest = med.idxmax()
    for g in bench:
        if g not in gi:
            continue
        o = agg[(agg.gene == g) & (agg.level == "observed")].set_index("patient")
        lo = agg[(agg.gene == g) & (agg.level == str(levels[0]))].set_index("patient")
        loss = ((o.detection_fraction - lo.detection_fraction)
                / o.detection_fraction.replace(0, np.nan))
        print(f"  {g:<8} at the shallowest level the detection fraction falls by "
              f"{loss.mean():.1%} on average (max {loss.max():.1%}); "
              f"{deepest} {o.detection_fraction.get(deepest, float('nan')):.4f} -> "
              f"{lo.detection_fraction.get(deepest, float('nan')):.4f}")
    print("\nThinning a deep library toward a shallow one REDUCES the detection fraction, which "
          "shows\nthe metric is depth-sensitive in the direction the association suggested. It "
          "does NOT show\nwhat a shallow patient's detection fraction would have been at "
          "greater depth: that would\nrequire extrapolation, which is not performed.")
    print(f"\nwrote {out / 'downsampling_detection_sensitivity.tsv'} and "
          f"{out / 'downsampling_levels.tsv'}")


if __name__ == "__main__":
    main()
