#!/usr/bin/env python3
"""Item 8: GSE21257 bulk tumour expression, all 53 pre-chemotherapy biopsies.

    python3 -I gse21257_bulk.py <repo> <out_dir>

A SEPARATE ESTIMAND. Bulk detection is defined within this cohort and is never blended with
malignant-cell evidence, never pooled with another bulk cohort, and never used as evidence of
malignant-cell localization -- a bulk biopsy contains tumour, stroma, immune infiltrate, bone
and marrow, so "expressed in GSE21257" is silent on which cell type expresses it.

Threshold (frozen in decision_contract tumor_terms.bulk_detected, prespecified before any
expression value was read): log2 expression above the SAMPLE's own 50th percentile over all
measured genes; sensitivity at the 25th and 75th percentiles. This is a RELATIVE threshold --
being above a sample's median is not proof of absolute transcript abundance, and on a
~48,700-probe array roughly half of all probes clear it by construction.

Probe -> gene aggregation follows `gpl10295_aggregation_policy.tsv`, also prespecified: max
across probes primary, mean across probes as the sensitivity, 3 ambiguous multi-symbol probes
dropped.

GSE21257 is **pre-chemotherapy** (53 diagnostic biopsies); GSE152048 is **post-chemotherapy**
(every patient received 2-6 preoperative cycles). The cohorts are compared descriptively only.
No causal treatment effect is inferred from any difference between them: they differ in
platform, preservation, tissue composition, patient population and measurement unit as well.

GSE16091 is NOT touched by this script.
"""
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PERCENTILES = {"primary": 50.0, "sensitivity_low": 25.0, "sensitivity_high": 75.0}


def read_series_matrix(path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """The expression table plus the per-sample characteristics, from the GEO series matrix."""
    meta_rows, samples, header, rows = [], None, None, []
    in_table = False
    with gzip.open(path, "rt") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_table:
                parts = [p.strip('"') for p in line.split("\t")]
                if header is None:
                    header = parts
                else:
                    rows.append(parts)
                continue
            if line.startswith("!Sample_geo_accession"):
                samples = [p.strip('"') for p in line.split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1") or \
                    line.startswith("!Sample_title") or \
                    line.startswith("!Sample_source_name_ch1"):
                meta_rows.append([p.strip('"') for p in line.split("\t")])
    tab = pd.DataFrame(rows, columns=header).set_index(header[0])
    tab.index.name = "probe_id"
    tab = tab.apply(pd.to_numeric, errors="coerce")
    md = {}
    for r in meta_rows:
        key, vals = r[0].lstrip("!"), r[1:]
        if key == "Sample_characteristics_ch1":
            field = vals[0].split(":")[0].strip().replace(" ", "_").lower()
            key = f"char_{field}"
            vals = [v.split(":", 1)[1].strip() if ":" in v else v for v in vals]
        n = 1
        base = key
        while key in md:
            n += 1
            key = f"{base}_{n}"
        md[key] = vals
    meta = pd.DataFrame(md, index=samples)
    meta.index.name = "sample"
    return tab, meta


def main() -> None:
    repo = Path(sys.argv[1]).resolve()
    out = Path(sys.argv[2])
    sys.path.insert(0, str(repo / "src"))
    from scoring import contract as K
    from scoring.benchmarks import control_genes, gd2_proxy_genes
    from scoring.tumor import bulk_signal

    C = K.load()
    tab, meta = read_series_matrix(repo / "data/raw/GSE21257/GSE21257_series_matrix.txt.gz")
    tab = tab.reindex(columns=meta.index)
    print(f"GSE21257: {tab.shape[0]:,} probes x {tab.shape[1]} samples")
    assert tab.shape[1] == 53, f"expected 53 samples, got {tab.shape[1]}"
    meta.to_csv(out / "gse21257_sample_metadata.tsv", sep="\t")
    for col in [c for c in meta.columns if c.startswith("char_")]:
        vc = meta[col].value_counts()
        print(f"  {col:<28} {len(vc):>3} levels | top: "
              f"{', '.join(f'{k}={v}' for k, v in vc.head(3).items())}")
    print(f"  value range {tab.min().min():.3f} .. {tab.max().max():.3f}  "
          f"(log2-like, GEO-normalized as deposited; not renormalized here)")

    # ---- probe mapping coverage ----------------------------------------------------------
    pm = pd.read_csv(out / "gpl10295_probe_map.tsv", sep="\t", comment="#")
    pol = pd.read_csv(out / "gpl10295_aggregation_policy.tsv", sep="\t").iloc[0]
    print(f"\n== probe mapping coverage (policy: {pol.policy}, sensitivity {pol.sensitivity}, "
          f"prespecified={bool(pol.prespecified_before_expression_read)}) ==")
    pm["on_array"] = pm.probe_id.isin(tab.index)
    cov = (pm.groupby("mapping_status")
             .agg(n_probes=("probe_id", "size"), n_on_array=("on_array", "sum"),
                  n_genes=("gene", "nunique")))
    print(cov.to_string())
    mapped = pm[(pm.mapping_status.isin(["exact", "alias_resolved"])) & pm.on_array]
    print(f"\n  probes on the array            {len(tab):>7,}")
    print(f"  probes with an HGNC gene       {len(mapped):>7,} "
          f"({len(mapped) / len(tab):.1%})")
    print(f"  distinct genes represented     {mapped.gene.nunique():>7,}")
    print(f"  probes per gene (median/max)   "
          f"{int(mapped.groupby('gene').size().median())} / "
          f"{int(mapped.groupby('gene').size().max())}")
    unmapped = pm[(~pm.mapping_status.isin(["exact", "alias_resolved"])) & pm.on_array]
    print(f"  UNMAPPED or ambiguous probes   {len(unmapped):>7,} "
          f"({len(unmapped) / len(tab):.1%}) -- these carry no gene-level evidence, "
          f"never zero")
    unmapped.mapping_status.value_counts().to_frame("n").to_csv(
        out / "gse21257_unmapped_features.tsv", sep="\t")
    cov.to_csv(out / "gse21257_probe_coverage.tsv", sep="\t")

    # ---- probe -> gene, both policies ---------------------------------------------------
    expr = tab.loc[mapped.probe_id.values]
    expr.index = mapped.gene.values
    gene_max = expr.groupby(level=0).max()
    gene_mean = expr.groupby(level=0).mean()
    print(f"\ngene-level matrix: {gene_max.shape[0]:,} genes x {gene_max.shape[1]} samples")

    # ---- sample-relative thresholds, over ALL measured genes per sample ------------------
    thresholds = {name: gene_max.quantile(q / 100.0, axis=0)
                  for name, q in PERCENTILES.items()}
    thr = pd.DataFrame(thresholds)
    thr.index.name = "sample"
    thr.to_csv(out / "gse21257_sample_thresholds.tsv", sep="\t")
    print("\n== sample-relative thresholds (per sample, over all mapped genes) ==")
    print(thr.describe().round(4).to_string())

    # ---- candidate / benchmark / control gene sets ---------------------------------------
    cand = pd.read_csv(out / "candidate_universe.tsv", sep="\t", comment="#")
    surf = set(cand[cand.candidate.astype(str).isin(["True", "true"])].gene)
    dec = pd.read_csv(out / "liability_candidate_decisions.tsv", sep="\t")
    el40 = set(dec[dec.decision == "eligible_for_exploratory_ranking"].gene)
    ctl = control_genes(C)
    bench = {b["gene"] for b in C.benchmarks["benchmarks"]}
    proxy = set(gd2_proxy_genes(C))
    report = sorted(surf | bench | proxy | set(ctl["stromal_signal"])
                    | set(ctl["normal_tissue_liability"]))

    rows = []
    for gene in report:
        base = dict(gene=gene, is_surfaceome_candidate=gene in surf,
                    is_liability_eligible=gene in el40, is_benchmark=gene in bench,
                    is_gd2_proxy=gene in proxy,
                    is_stromal_control=gene in set(ctl["stromal_signal"]),
                    is_liability_control=gene in set(ctl["normal_tissue_liability"]),
                    n_probes=int((mapped.gene == gene).sum()))
        if gene not in gene_max.index:
            rows.append(dict(base, bulk_state="unmapped_on_gpl10295", n_samples=0,
                             n_detected=0, prevalence=None, majority_detected=False))
            continue
        vmax = gene_max.loc[gene]
        vmean = gene_mean.loc[gene]
        rec = dict(base, bulk_state="measured",
                   median_log2_max_probe=float(vmax.median()),
                   min_log2=float(vmax.min()), max_log2=float(vmax.max()),
                   median_log2_mean_probe=float(vmean.median()))
        for name in PERCENTILES:
            sig = bulk_signal({s: float(v) for s, v in vmax.items()},
                              thresholds[name].to_dict(), gene=gene, cohort="GSE21257",
                              percentile=PERCENTILES[name])
            rec[f"n_detected_{name}"] = sig.n_detected
            rec[f"prevalence_{name}"] = sig.n_detected / sig.n_samples
            rec[f"majority_detected_{name}"] = sig.majority_detected
        sig_mean = bulk_signal({s: float(v) for s, v in vmean.items()},
                               thresholds["primary"].to_dict(), gene=gene, cohort="GSE21257",
                               percentile=50.0)
        rec["n_detected_mean_probe_policy"] = sig_mean.n_detected
        rec["prevalence_mean_probe_policy"] = sig_mean.n_detected / sig_mean.n_samples
        rec["n_samples"] = 53
        rec["n_detected"] = rec["n_detected_primary"]
        rec["prevalence"] = rec["prevalence_primary"]
        rec["majority_detected"] = rec["majority_detected_primary"]
        rows.append(rec)
    bulk = pd.DataFrame(rows)
    bulk.to_csv(out / "gse21257_bulk_expression.tsv", sep="\t", index=False)

    print("\n== gene-level coverage of the reported sets ==")
    for label, gs in (("surfaceome candidates", surf), ("liability-eligible 40", el40),
                      ("benchmarks", bench), ("stromal controls", set(ctl["stromal_signal"])),
                      ("liability controls", set(ctl["normal_tissue_liability"])),
                      ("GD2 proxies", proxy)):
        s = bulk[bulk.gene.isin(gs)]
        m = int((s.bulk_state == "measured").sum())
        print(f"  {label:<24} {len(gs):>5,} requested | mapped on GPL10295 {m:>5,} "
              f"| unmapped {len(gs) - m:>4,}")

    print("\n== cohort prevalence over the surfaceome candidates (primary, 50th pct) ==")
    s = bulk[(bulk.is_surfaceome_candidate) & (bulk.bulk_state == "measured")]
    print(f"  genes measured                         {len(s):>6,}")
    print(f"  majority of the 53 samples detected    {int(s.majority_detected.sum()):>6,}")
    print("  prevalence distribution:")
    print(s.prevalence.describe().round(4).to_string())
    print("\n  threshold sensitivity (count with majority_detected):")
    for name, q in PERCENTILES.items():
        print(f"    {name:<18} ({q:>4.0f}th pct) "
              f"{int(s[f'majority_detected_{name}'].sum()):>6,}")
    print(f"    mean-probe policy (50th pct) "
          f"{int((s.prevalence_mean_probe_policy > 0.5).sum()):>6,}")

    print("\n== the five benchmarks in GSE21257 bulk ==")
    b = bulk[bulk.is_benchmark].sort_values("prevalence", ascending=False)
    print(b[["gene", "n_probes", "bulk_state", "median_log2_max_probe", "n_detected_primary",
             "prevalence_primary", "prevalence_sensitivity_low", "prevalence_sensitivity_high",
             "majority_detected_primary"]].round(4).to_string(index=False))

    print("\n== the five stromal and six liability controls ==")
    c = bulk[bulk.is_stromal_control | bulk.is_liability_control]
    print(c[["gene", "is_stromal_control", "is_liability_control", "bulk_state",
             "median_log2_max_probe", "prevalence_primary",
             "majority_detected_primary"]].round(4).to_string(index=False))

    print("\n== the 40 liability-eligible candidates in GSE21257 bulk ==")
    e = bulk[bulk.is_liability_eligible].sort_values("prevalence", ascending=False)
    print(e[["gene", "n_probes", "bulk_state", "median_log2_max_probe", "n_detected_primary",
             "prevalence_primary", "prevalence_sensitivity_low", "prevalence_sensitivity_high",
             "majority_detected_primary"]].round(4).to_string(index=False))
    e.to_csv(out / "gse21257_eligible40_bulk.tsv", sep="\t", index=False)

    # ---- descriptive cross-cohort comparison --------------------------------------------
    ff = pd.read_csv(out / "tumor_full_feature_gene_summary.tsv", sep="\t").set_index("gene")
    cmp_genes = sorted((bench | el40 | set(ctl["stromal_signal"])) & set(bulk.gene))
    crows = []
    for g in cmp_genes:
        r = bulk[bulk.gene == g].iloc[0]
        f = ff.loc[g] if g in ff.index else None
        crows.append(dict(
            gene=g,
            gse21257_bulk_state=r.bulk_state,
            gse21257_prevalence_53_samples=r.prevalence,
            gse21257_median_log2=r.get("median_log2_max_probe"),
            gse152048_feature_status=(f.feature_status if f is not None else None),
            gse152048_median_malignant_detection_fraction=(
                f.median_detection_fraction if f is not None else None),
            gse152048_mean_pseudobulk_cpm_malignant=(
                f.mean_pseudobulk_cpm_malignant if f is not None else None),
            gse152048_localization=(f.localization if f is not None else None)))
    cmpd = pd.DataFrame(crows)
    cmpd.to_csv(out / "gse21257_vs_gse152048_descriptive.tsv", sep="\t", index=False)
    print("\n== DESCRIPTIVE cross-cohort comparison (benchmarks + stromal controls) ==")
    show = cmpd[cmpd.gene.isin(bench | set(ctl["stromal_signal"]))]
    print(show.round(4).to_string(index=False))
    print("\nGSE21257 is pre-chemotherapy bulk tissue; GSE152048 is post-chemotherapy "
          "single-cell.\nThe two columns measure different things on different material. A "
          "difference between them\nis NOT a treatment effect, and bulk prevalence is NOT "
          "evidence of malignant-cell localization.")
    print(f"\nwrote {out / 'gse21257_bulk_expression.tsv'}, "
          f"{out / 'gse21257_eligible40_bulk.tsv'}, "
          f"{out / 'gse21257_probe_coverage.tsv'}, "
          f"{out / 'gse21257_sample_thresholds.tsv'}, "
          f"{out / 'gse21257_sample_metadata.tsv'}, "
          f"{out / 'gse21257_unmapped_features.tsv'} and "
          f"{out / 'gse21257_vs_gse152048_descriptive.tsv'}")


if __name__ == "__main__":
    main()
