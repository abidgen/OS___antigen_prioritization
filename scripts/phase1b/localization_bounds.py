#!/usr/bin/env python3
"""Item 7: localization sensitivity to the identity of the indeterminate mesenchymal cells.

    python3 -I localization_bounds.py <repo> <out_dir>

The primary classification contains NO non-malignant fibroblasts or pericytes: those lineages
are tumour-lineage candidates, so a low-CNV fibroblast becomes `indeterminate` rather than
non-malignant. The non-malignant comparison group therefore excludes exactly the stromal cells
that LRRC15, CD276 and ERBB2 are expressed in, and any apparent malignant restriction for those
genes is conditional on where the uncertain mesenchymal cells sit.

THESE ARE SCENARIOS, NOT MATHEMATICAL BOUNDS. The two extreme assignments are the most and
least favourable ways to treat one ambiguous population; no bound has been established, because
the detection fractions are themselves estimates with sampling error, the classification could
be wrong in other ways, and a mixed population (some reactive stroma, some tumour) is not
represented by either extreme. The column names keep the historical `bound_` prefix so earlier
outputs stay comparable, and the `scenario_` columns carry the same values under the accurate
name.

Three scenarios, reported side by side. The PRIMARY is unchanged and none of these
reclassifies a cell:

  primary                     non-malignant comparison = established non-malignant lineages
  scenario_as_nonmalignant    indeterminate mesenchymal cells added as an extra non-malignant
                              class -- the least favourable reading
  scenario_as_malignant       indeterminate mesenchymal cells added to the MALIGNANT numerator
                              -- the most favourable reading

NAMED mesenchymal lineages are kept separate from `uncertain` and `proliferating`. Asserting
that every `uncertain` cell is mesenchymal would be an assumption, not an observation: an
`uncertain` cell is one that NO marker panel claims, which is a statement about the annotation,
not about the cell's lineage. So a fourth scenario uses the named lineages only.

CATEGORY STABILITY IS NOT SPECIFICITY. A localization call can stay the same across scenarios
simply because the gene sits below the detection threshold in every group, which is the case
for most candidates here. The CONTINUOUS detection fractions and the malignant/non-malignant
enrichment ratio are therefore reported alongside every categorical call, and those are what
show how much the evidence actually moves.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

MES_NAMED = ("fibroblast", "myocyte_pericyte", "osteoblastic", "chondroblastic")
MES_UNCERTAIN = ("uncertain", "proliferating")
MES_ALL = MES_NAMED + MES_UNCERTAIN
EST_NONMAL = ("T_NK", "myeloid", "B_plasma", "endothelial", "osteoclast")

SCENARIOS = {
    "primary": "established non-malignant lineages only",
    "bound_stromal": "indeterminate mesenchymal (named + uncertain) as non-malignant",
    "bound_malignant": "indeterminate mesenchymal (named + uncertain) as malignant",
    "scenario_named_mesenchymal_as_nonmalignant":
        "only the NAMED indeterminate mesenchymal lineages as non-malignant",
}


def main():
    repo, out = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
    sys.path.insert(0, str(repo / "src"))
    import anndata as ad
    from scoring import contract as K
    from scoring.tumor import PatientTumor, localization

    C = K.load()
    tau = C.tumor_detect_fraction
    ratio_req = C.enrichment_ratio
    adata = ad.read_h5ad(out / "tumor_classified.h5ad")
    obs = adata.obs
    counts = adata.layers["counts"]
    counts = counts.tocsc() if sp.issparse(counts) else sp.csc_matrix(counts)

    dec = pd.read_csv(out / "liability_candidate_decisions.tsv", sep="\t")
    eligible40 = dec.loc[dec.decision == "eligible_for_exploratory_ranking", "gene"].tolist()
    bench = [b["gene"] for b in C.benchmarks["benchmarks"]]
    ctl = C.benchmarks["controls"]
    stromal = [g["gene"] for g in ctl["stromal_signal"]["genes"]]
    genes = [g for g in dict.fromkeys(bench + stromal + eligible40) if g in adata.var_names]
    print(f"genes evaluated: {len(genes)} (benchmarks + stromal controls + liability-eligible)")
    print(f"detection threshold tau = {tau}, enrichment ratio requirement = {ratio_req}")

    cell_census = pd.DataFrame({
        "n_cells": obs.groupby(["cell_class", "lineage"], observed=True).size()}).reset_index()
    cell_census.to_csv(out / "localization_cell_census.tsv", sep="\t", index=False)
    im = obs[(obs.cell_class == "indeterminate")]
    print(f"\n== the indeterminate population, {len(im):,} cells ==")
    print(f"  NAMED mesenchymal lineages     "
          f"{int(im.lineage.isin(MES_NAMED).sum()):>7,}  "
          f"({', '.join(MES_NAMED)})")
    print(f"  uncertain / proliferating      "
          f"{int(im.lineage.isin(MES_UNCERTAIN).sum()):>7,}  "
          f"NOT demonstrably mesenchymal: no panel claims them")
    print(f"  established non-malignant lin. "
          f"{int(im.lineage.isin(EST_NONMAL).sum()):>7,}  "
          f"excluded from every mesenchymal scenario")

    rows, cont_rows = [], []
    for gene in genes:
        gi = adata.var_names.get_loc(gene)
        cnt = np.asarray(counts[:, gi].todense()).ravel()
        pts = {k: [] for k in SCENARIOS}
        tot = dict(mal=0, mal_d=0, nm=0, nm_d=0, imn=0, imn_d=0, imu=0, imu_d=0)
        for patient, idx in obs.groupby("patient", observed=True).groups.items():
            m = obs.index.get_indexer(idx)
            o = obs.loc[idx]
            c = cnt[m]
            det = c > 0
            mal = (o.cell_class == "malignant").to_numpy()
            indet = (o.cell_class == "indeterminate").to_numpy()
            im_named = indet & o.lineage.isin(MES_NAMED).to_numpy()
            im_unc = indet & o.lineage.isin(MES_UNCERTAIN).to_numpy()
            im_all = indet & o.lineage.isin(MES_ALL).to_numpy()
            nonmal_by_lin = {}
            for lin in EST_NONMAL:
                k = ((o.cell_class == "non_malignant") & (o.lineage == lin)).to_numpy()
                if k.sum():
                    nonmal_by_lin[lin] = (int(k.sum()), int(det[k].sum()))
            est_nm = (o.cell_class == "non_malignant").to_numpy()
            tot["mal"] += int(mal.sum()); tot["mal_d"] += int(det[mal].sum())
            tot["nm"] += int(est_nm.sum()); tot["nm_d"] += int(det[est_nm].sum())
            tot["imn"] += int(im_named.sum()); tot["imn_d"] += int(det[im_named].sum())
            tot["imu"] += int(im_unc.sum()); tot["imu_d"] += int(det[im_unc].sum())

            base = dict(gene=gene, patient=patient, n_malignant=int(mal.sum()),
                        n_malignant_detected=int(det[mal].sum()))
            pts["primary"].append(PatientTumor(**base, nonmalignant=dict(nonmal_by_lin)))
            nm2 = dict(nonmal_by_lin)
            if im_all.sum():
                nm2["indeterminate_mesenchymal"] = (int(im_all.sum()),
                                                    int(det[im_all].sum()))
            pts["bound_stromal"].append(PatientTumor(**base, nonmalignant=nm2))
            nm3 = dict(nonmal_by_lin)
            if im_named.sum():
                nm3["indeterminate_named_mesenchymal"] = (int(im_named.sum()),
                                                          int(det[im_named].sum()))
            pts["scenario_named_mesenchymal_as_nonmalignant"].append(
                PatientTumor(**base, nonmalignant=nm3))
            both = mal | im_all
            pts["bound_malignant"].append(PatientTumor(
                gene=gene, patient=patient, n_malignant=int(both.sum()),
                n_malignant_detected=int(det[both].sum()),
                nonmalignant=dict(nonmal_by_lin)))

        row = dict(gene=gene, is_benchmark=gene in bench, is_stromal_control=gene in stromal,
                   is_liability_eligible=gene in eligible40)
        for variant, p in pts.items():
            loc = localization(p, C, gene=gene)
            row[f"{variant}_localization"] = loc.cohort_call
            row[f"{variant}_n_assessable"] = loc.n_assessable
        # CONTINUOUS quantities, pooled over the cohort
        f_mal = tot["mal_d"] / tot["mal"] if tot["mal"] else None
        f_nm = tot["nm_d"] / tot["nm"] if tot["nm"] else None
        f_imn = tot["imn_d"] / tot["imn"] if tot["imn"] else None
        f_imu = tot["imu_d"] / tot["imu"] if tot["imu"] else None
        f_im = ((tot["imn_d"] + tot["imu_d"]) / (tot["imn"] + tot["imu"])
                if (tot["imn"] + tot["imu"]) else None)
        f_mal_perm = ((tot["mal_d"] + tot["imn_d"] + tot["imu_d"])
                      / (tot["mal"] + tot["imn"] + tot["imu"])
                      if (tot["mal"] + tot["imn"] + tot["imu"]) else None)
        f_nm_cons = ((tot["nm_d"] + tot["imn_d"] + tot["imu_d"])
                     / (tot["nm"] + tot["imn"] + tot["imu"])
                     if (tot["nm"] + tot["imn"] + tot["imu"]) else None)
        def er(num, den):
            if num is None or den is None:
                return None
            return round(num / den, 4) if den > 0 else None
        row.update(
            pooled_f_malignant=None if f_mal is None else round(f_mal, 5),
            pooled_f_established_nonmalignant=None if f_nm is None else round(f_nm, 5),
            pooled_f_indeterminate_named_mesenchymal=None if f_imn is None else round(f_imn, 5),
            pooled_f_indeterminate_uncertain_proliferating=(
                None if f_imu is None else round(f_imu, 5)),
            pooled_f_indeterminate_mesenchymal_all=None if f_im is None else round(f_im, 5),
            enrichment_ratio_primary=er(f_mal, f_nm),
            enrichment_ratio_scenario_as_nonmalignant=er(f_mal, f_nm_cons),
            enrichment_ratio_scenario_as_malignant=er(f_mal_perm, f_nm),
            n_malignant_cells=tot["mal"], n_established_nonmalignant_cells=tot["nm"],
            n_indeterminate_named_mesenchymal=tot["imn"],
            n_indeterminate_uncertain_proliferating=tot["imu"])
        # why a categorical call cannot move
        below = (f_mal is not None and f_mal < tau
                 and (f_nm is None or f_nm < tau)
                 and (f_im is None or f_im < tau))
        row["all_groups_below_tau"] = bool(below)
        rows.append(row)
    d = pd.DataFrame(rows)
    d["localization_changes_under_scenarios"] = (
        (d.primary_localization != d.bound_stromal_localization)
        | (d.primary_localization != d.bound_malignant_localization)
        | (d.primary_localization
           != d.scenario_named_mesenchymal_as_nonmalignant_localization))
    d["localization_changes_under_bounds"] = d.localization_changes_under_scenarios
    d.to_csv(out / "localization_bounds.tsv", sep="\t", index=False)

    print("\n== scenarios, categorical calls (benchmarks and stromal controls) ==")
    sub = d[d.is_benchmark | d.is_stromal_control]
    print(sub[["gene", "is_benchmark", "primary_localization", "bound_stromal_localization",
               "bound_malignant_localization",
               "scenario_named_mesenchymal_as_nonmalignant_localization"]].to_string(
                   index=False))

    print("\n== CONTINUOUS detection fractions, pooled (benchmarks and stromal controls) ==")
    print(sub[["gene", "pooled_f_malignant", "pooled_f_established_nonmalignant",
               "pooled_f_indeterminate_named_mesenchymal",
               "pooled_f_indeterminate_uncertain_proliferating",
               "pooled_f_indeterminate_mesenchymal_all"]].to_string(index=False))
    print("\n== CONTINUOUS enrichment ratios (malignant / non-malignant detection) ==")
    print(sub[["gene", "enrichment_ratio_primary",
               "enrichment_ratio_scenario_as_nonmalignant",
               "enrichment_ratio_scenario_as_malignant"]].to_string(index=False))
    print(f"\nThe frozen enrichment requirement is {ratio_req}x. A ratio that falls below it "
          f"under the\nleast favourable scenario is NOT robust malignant enrichment even when "
          f"the categorical\ncall does not move.")

    print("\n== liability-eligible genes whose categorical call MOVES ==")
    el = d[d.is_liability_eligible]
    moved = el[el.localization_changes_under_scenarios]
    print(f"{len(moved)} of {len(el)} eligible genes change call under at least one scenario")
    if len(moved):
        print(moved[["gene", "primary_localization", "bound_stromal_localization",
                     "bound_malignant_localization"]].to_string(index=False))
    print(f"\nBUT {int(el.all_groups_below_tau.sum())} of {len(el)} eligible genes sit below "
          f"tau = {tau} in the malignant, established\nnon-malignant AND indeterminate "
          f"mesenchymal groups alike. For those the categorical call\nCANNOT move, so its "
          f"stability says nothing about malignant specificity -- it reflects the\nthreshold, "
          f"not the biology.")
    print("\n== continuous enrichment for the measurable liability-eligible candidates ==")
    print(el.sort_values("pooled_f_malignant", ascending=False)[
        ["gene", "pooled_f_malignant", "pooled_f_established_nonmalignant",
         "pooled_f_indeterminate_mesenchymal_all", "enrichment_ratio_primary",
         "enrichment_ratio_scenario_as_nonmalignant", "all_groups_below_tau"]].to_string(
             index=False))
    print("\n== call distribution by scenario (eligible genes) ==")
    for v in SCENARIOS:
        print(f"  {v:<44} {el[f'{v}_localization'].value_counts().to_dict()}")
    print("\nThe primary localization is unchanged. These scenarios describe how the call "
          "depends on\none ambiguous population; they are not formal bounds and none of them "
          "reclassifies a cell.")


if __name__ == "__main__":
    main()
