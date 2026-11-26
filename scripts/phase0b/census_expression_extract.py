#!/usr/bin/env python3
"""Scoped CELLxGENE Census expression extract for the Tier A compartments (lung, heart,
brain, kidney, liver), in three steps that are run in order:

  plan    METADATA ONLY. Selects every cell that config/liability_tiers.yaml admits to a
          Census compartment, with its soma_joinid, and writes:
            census_extract_plan_cells.parquet      one row per selected cell
            census_extract_dataset_coverage.tsv    compartment x dataset: cells, donor
                                                   records, qualified persons, assays, sexes
            census_extract_gene_universe.tsv       genes to extract, with origin, Census
                                                   feature id and match status
            census_extract_feature_presence.tsv    gene x compartment x assay: datasets, cells,
                                                   persons total vs MEASURED, missingness
          and checks that its per-compartment cell and qualified-person counts equal
          tier_coverage.tsv exactly (same rules, fresh query).
  extract Raw counts for the gene universe, one h5ad per compartment, under
          --extract-dir (default data/interim/census_extract/<release>/). Each file is
          re-opened and checked: soma_joinid order equals the plan, integer counts, no NaN.
          Cells already extracted in another file of this release (same gene universe) are
          copied from disk, not re-downloaded; --prune-obsolete then deletes files of
          compartments no longer in the plan. A manifest with sha256 is written.
          Nothing is summarized: no detection fraction,
          no score, no benchmark readout.
  verify  OFFLINE, on the extracted files, reading SEX GENES ONLY (never a candidate). Checks
          that (a) each file's cells, order and metadata equal the plan, and (b) each donor
          record's XIST / chrY expression agrees with its recorded sex. (b) cannot pass if
          expression rows were attached to the wrong cells. Writes census_extract_join_check.tsv.
          (Sampling cells from Census instead was tried and is too slow: scattered reads.)

Rules shared with tier_coverage.py (and checked against its output): Census release pinned,
is_primary_data == True, disease == 'normal', suspension_type in the compartment's
accepted_assays, cell_type in its census_labels, prenatal donors excluded, persons =
floors.person_count from census_donor_persons.tsv, qualified = >= floors.min_cells_per_person.

FEATURE PRESENCE MATTERS: Census stores zeros for genes a dataset never measured. A zero
there is NOT assayed_not_detected. census_extract_feature_presence.tsv and the per-cell
`dataset_id` in each h5ad let the gate tell the two apart; the extract also stores, per
compartment, a dataset x gene presence matrix in uns['feature_presence'].

Usage:
  python -I census_expression_extract.py plan    <tiers.yaml> <benchmarks.yaml> <hgnc.txt> <phase0b_dir>
  python -I census_expression_extract.py extract <phase0b_dir> [--extract-dir DIR] [--only ID ...]
  python -I census_expression_extract.py verify  <phase0b_dir> [--extract-dir DIR] [--min-cells 20]
"""
import argparse
import hashlib
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

PINNED = "2025-11-08"
ORGANISM = "homo_sapiens"
PRENATAL = re.compile(r"post-fertilization|LMP month|Carnegie|embryonic|fetal", re.IGNORECASE)
OBS_COLS = ["soma_joinid", "dataset_id", "donor_id", "cell_type", "assay", "suspension_type",
            "sex", "development_stage", "tissue", "tissue_general", "disease", "raw_sum", "nnz"]
# Sex genes: used only for the join check. Y genes are summed.
XIST = "XIST"
YGENES = ["RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "ZFY", "USP9Y"]


def q(v: str) -> str:
    return "'" + v.replace("'", "\\'") + "'"


def open_census(version: str):
    import cellxgene_census
    if version == "stable":
        sys.exit("refusing the moving 'stable' alias; pin a release")
    return cellxgene_census.open_soma(census_version=version)


def cfg_compartments(tiers: dict) -> list[dict]:
    out = []
    for c in tiers["compartments"]:
        if "census_labels" in c:
            out.append({"id": c["id"], "organ": c["organ"], "role": c["role"],
                        "labels": list(c["census_labels"]),
                        "assays": list(c["accepted_assays"])})
    return out


# ------------------------------------------------------------------------------- plan
def feature_presence(cells: pd.DataFrame, uni: pd.DataFrame, measured: pd.DataFrame,
                     minc: int) -> pd.DataFrame:
    """Per gene x compartment x assay: datasets, cells and persons, total vs MEASURED.

    A person's cells count for a gene only from datasets that measured it; a person is
    qualified for the gene with >= minc such cells in that compartment and assay.
    Genes absent from Census are kept with zero measured coverage (explicitly missing).
    """
    genes = uni.reset_index(drop=True)
    vj = genes["var_joinid"].to_numpy()
    out = []
    for (cid, susp), g in cells.groupby(["compartment", "suspension_type"]):
        P = pd.crosstab(g["person"], g["dataset_id"])                  # persons x datasets
        dss = list(P.columns)
        m = measured[measured["dataset_id"].isin(dss)]
        M = np.zeros((len(dss), len(genes)), dtype=bool)               # datasets x genes
        col = {v: j for j, v in enumerate(vj) if v >= 0}
        row = {x: i for i, x in enumerate(dss)}
        for x, v in zip(m["dataset_id"], m["var_joinid"]):
            if v in col:
                M[row[x], col[v]] = True
        Pm = P.to_numpy()
        pc = Pm @ M                                                    # persons x genes, measured cells
        n_cells_ds = Pm.sum(axis=0)
        n_cells_meas = n_cells_ds @ M
        out.append(pd.DataFrame({
            "symbol": genes["symbol"], "feature_id": genes["feature_id"], "compartment": cid,
            "suspension_type": susp, "n_datasets": len(dss), "n_datasets_measured": M.sum(axis=0),
            "n_cells": int(n_cells_ds.sum()), "n_cells_measured": n_cells_meas,
            "frac_cells_unmeasured": np.round(1 - n_cells_meas / n_cells_ds.sum(), 4),
            "n_persons": P.shape[0], "n_persons_measured": (pc > 0).sum(axis=0),
            "n_persons_qualified_measured": (pc >= minc).sum(axis=0)}))
    return pd.concat(out, ignore_index=True)


def gene_universe(census, d: Path, bench_path: str, hgnc_path: str) -> pd.DataFrame:
    surf = pd.read_csv(d / "surfaceome_measurability_by_protein.tsv", sep="\t", dtype=str)
    rows = [{"symbol": s, "origin": "surfaceome"} for s in surf["hgnc_symbol"].dropna()]
    b = yaml.safe_load(open(bench_path))
    extra = [x["gene"] for x in b["benchmarks"]]
    for grp in b["controls"].values():
        extra += [g["gene"] for g in grp["genes"]]
    extra += b["gd2_proxy"]["genes"]
    rows += [{"symbol": s, "origin": "benchmarks_yaml"} for s in extra]
    rows += [{"symbol": s, "origin": "sex_gene_join_check"} for s in [XIST] + YGENES]
    u = (pd.DataFrame(rows).groupby("symbol", sort=True)["origin"]
         .agg(lambda o: ";".join(sorted(set(o)))).reset_index())
    # multi_hgnc rows carry "A;B": split so each symbol is looked up
    u = u.assign(symbol=u["symbol"].str.split(";")).explode("symbol")
    u = u.groupby("symbol")["origin"].agg(lambda o: ";".join(sorted(set(";".join(o).split(";"))))).reset_index()
    hg = pd.read_csv(hgnc_path, sep="\t", dtype=str, usecols=["symbol", "ensembl_gene_id"])
    u = u.merge(hg, on="symbol", how="left")
    var = (census["census_data"][ORGANISM].ms["RNA"].var
           .read(column_names=["soma_joinid", "feature_id", "feature_name"]).concat().to_pandas())
    by_id = var.set_index("feature_id")
    by_name = var.drop_duplicates("feature_name", keep=False).set_index("feature_name")
    st, fid, vj = [], [], []
    for s, e in zip(u["symbol"], u["ensembl_gene_id"]):
        if isinstance(e, str) and e in by_id.index:
            st.append("matched_ensembl"); fid.append(e); vj.append(int(by_id.at[e, "soma_joinid"]))
        elif s in by_name.index:
            st.append("matched_symbol_only"); fid.append(by_name.at[s, "feature_id"])
            vj.append(int(by_name.at[s, "soma_joinid"]))
        else:
            st.append("not_in_census"); fid.append(""); vj.append(-1)
    u["census_match"], u["feature_id"], u["var_joinid"] = st, fid, vj
    return u


def plan(a) -> None:
    d = Path(a.phase0b_dir)
    tiers = yaml.safe_load(open(a.tiers))
    fl = tiers["floors"]
    release = tiers["sources"]["census"]["release"]
    if release != PINNED:
        sys.exit(f"liability_tiers.yaml census release {release} != pinned {PINNED}")
    comps = cfg_compartments(tiers)
    persons = pd.read_csv(d / "census_donor_persons.tsv", sep="\t", dtype=str, keep_default_na=False)
    persons["prenatal"] = persons["stages"].str.split(";").map(lambda st: any(PRENATAL.search(s) for s in st))
    persons = persons[["dataset_id", "donor_id", fl["person_count"], "prenatal"]].rename(
        columns={fl["person_count"]: "person"})

    frames = []
    saved = d / "census_extract_plan_cells.parquet"
    reuse = a.from_parquet and saved.exists()
    if reuse:   # re-tabulate a plan already queried; the compartment set must match the YAML
        prev = pd.read_parquet(saved)
        if set(prev["compartment"]) != {c["id"] for c in comps} or prev["release"].iloc[0] != release:
            sys.exit("saved plan does not match liability_tiers.yaml compartments/release; rerun without --from-parquet")
        print(f"plan: re-tabulating the saved {saved.name} ({len(prev):,} cells); obs not re-queried")
    with open_census(release) as census:
        obs = census["census_data"][ORGANISM].obs
        for c in ([] if reuse else comps):
            labels = ", ".join(q(l) for l in c["labels"])
            susp = ", ".join(q(s) for s in c["assays"])
            df = obs.read(value_filter=(
                f"tissue_general == {q(c['organ'])} and is_primary_data == True and "
                f"disease == 'normal' and suspension_type in [{susp}] and cell_type in [{labels}]"),
                column_names=OBS_COLS).concat().to_pandas()
            for col in df.columns:
                if isinstance(df[col].dtype, pd.CategoricalDtype):
                    df[col] = df[col].astype(str)
            missing = sorted(set(c["labels"]) - set(df["cell_type"]))
            if missing:
                print(f"  {c['id']}: labels with no normal primary cells in accepted assays: {missing}")
            df["compartment"] = c["id"]
            frames.append(df)
            print(f"  {c['id']}: {len(df):,} cells (before prenatal exclusion)")
        uni = gene_universe(census, d, a.benchmarks, a.hgnc)
        pres = census["census_data"][ORGANISM].ms["RNA"]["feature_dataset_presence_matrix"]
        dsets = census["census_info"]["datasets"].read(
            column_names=["soma_joinid", "dataset_id"]).concat().to_pandas()
        cells = prev if reuse else pd.concat(frames, ignore_index=True)
        ds_needed = dsets[dsets["dataset_id"].isin(cells["dataset_id"].unique())]
        vj = uni.loc[uni["var_joinid"] >= 0, "var_joinid"].astype(np.int64).to_numpy()
        tbl = pres.read((ds_needed["soma_joinid"].to_numpy(), vj)).tables().concat().to_pandas()
    if cells["soma_joinid"].duplicated().any():
        sys.exit("a cell was selected by two compartments: labels overlap within an organ")

    if not reuse:
        cells = cells.merge(persons, on=["dataset_id", "donor_id"], how="left", validate="many_to_one")
        if cells["person"].isna().any():
            sys.exit("selected cells without a person key: rerun census_donor_overlap")
        n_pre = int(cells["prenatal"].sum())
        if fl["exclude_prenatal_donors"]:
            cells = cells[~cells["prenatal"]].copy()
        cells = cells.drop(columns="prenatal").sort_values(["compartment", "dataset_id", "soma_joinid"])
        cells["release"] = release
        cells.to_parquet(saved, index=False)
        print(f"plan: {len(cells):,} cells kept; {n_pre:,} prenatal cells excluded")

    # cross-check against tier_coverage.tsv (built from the saved metadata parquet)
    tc = pd.read_csv(d / "tier_coverage.tsv", sep="\t").set_index("id")
    minc = fl["min_cells_per_person"]
    bad = []
    for cid, g in cells.groupby("compartment"):
        # qualified per assay (never summed across assays), as tier_coverage.py
        qs = [set(n.index[n >= minc]) for n in
              (h.groupby("person").size() for _, h in g.groupby("suspension_type"))]
        nq_union, nq_best = len(set().union(*qs)), max(len(q) for q in qs)
        exp_cells = int(tc.at[cid, "n_cells_accepted"])
        exp_u, exp_b = int(tc.at[cid, "persons_qualified_accepted"]), int(tc.at[cid, "persons_qualified_best_assay"])
        ok = (len(g) == exp_cells and nq_union == exp_u and nq_best == exp_b)
        print(f"  check {cid}: cells {len(g):,} vs {exp_cells:,}; qualified persons best assay "
              f"{nq_best} vs {exp_b}, union {nq_union} vs {exp_u} -> {'OK' if ok else 'MISMATCH'}")
        if not ok:
            bad.append(cid)
    if bad:
        sys.exit(f"plan disagrees with tier_coverage.tsv for {bad}")

    # compartment x dataset coverage
    rows = []
    for (cid, ds), g in cells.groupby(["compartment", "dataset_id"]):
        per = g.groupby("person").size()
        rows.append({"compartment": cid, "dataset_id": ds, "n_cells": len(g),
                     "n_donor_records": g["donor_id"].nunique(),
                     "n_persons": g["person"].nunique(),
                     "n_persons_qualified_in_dataset": int((per >= minc).sum()),
                     "assays": ";".join(sorted(g["assay"].unique())),
                     "suspension_types": ";".join(sorted(g["suspension_type"].unique())),
                     "cell_types": ";".join(sorted(g["cell_type"].unique())),
                     "sexes": ";".join(f"{k}:{v}" for k, v in g.groupby("person")["sex"].first().value_counts().items())})
    cov = pd.DataFrame(rows).sort_values(["compartment", "n_cells"], ascending=[True, False])
    cov.to_csv(d / "census_extract_dataset_coverage.tsv", sep="\t", index=False)

    # gene universe and feature presence
    uni.to_csv(d / "census_extract_gene_universe.tsv", sep="\t", index=False)
    tbl = tbl.rename(columns={"soma_dim_0": "ds_joinid", "soma_dim_1": "var_joinid"})
    tbl = tbl[tbl["soma_data"]].merge(dsets.rename(columns={"soma_joinid": "ds_joinid"}), on="ds_joinid")
    fp = feature_presence(cells, uni, tbl, minc)
    fp.to_csv(d / "census_extract_feature_presence.tsv", sep="\t", index=False)
    print(f"gene universe: {len(uni)} symbols; "
          + ", ".join(f"{k}={v}" for k, v in uni["census_match"].value_counts().items()))
    # gene-specific coverage on the BEST accepted assay (adequacy is per assay)
    best = fp.groupby(["symbol", "compartment"])["n_persons_qualified_measured"].max().unstack()
    req = [c["id"] for c in comps if c["role"] == "required"]
    floor = fl["pilot_min_persons"]
    ok = (best[req] >= floor).all(axis=1)
    print(f"feature presence: {int(ok.sum())}/{len(ok)} universe genes have >= {floor} qualified "
          f"measured persons on some accepted assay in EVERY required Census compartment")
    print((best[req] < floor).sum().rename("genes_below_floor").to_string())
    print("wrote census_extract_plan_cells.parquet, _dataset_coverage.tsv, _gene_universe.tsv, "
          "_feature_presence.tsv")


# ------------------------------------------------------------------------------- verify
def fetch(census, joinids: np.ndarray, var_joinids: np.ndarray):
    import cellxgene_census
    return cellxgene_census.get_anndata(
        census, organism="Homo sapiens", measurement_name="RNA", X_name="raw",
        obs_coords=np.sort(joinids), var_coords=np.sort(var_joinids),
        obs_column_names=["soma_joinid", "dataset_id", "donor_id", "cell_type", "suspension_type"],
        var_column_names=["soma_joinid", "feature_id", "feature_name"])


def verify(a) -> None:
    """Offline, on the extracted h5ad files (every cell, sex genes only)."""
    import anndata as adata
    d = Path(a.phase0b_dir)
    cells = pd.read_parquet(d / "census_extract_plan_cells.parquet")
    out = Path(a.extract_dir or d.parent / "census_extract" / cells["release"].iloc[0])
    man = pd.read_csv(out / "MANIFEST.tsv", sep="\t")
    rows, problems = [], []
    for _, m in man.iterrows():
        f = out / m["file"]
        if m["compartment"] not in set(cells["compartment"]):
            continue
        if sha256(f) != m["sha256"]:
            problems.append(f"{m['file']}: sha256 differs from MANIFEST")
            continue
        ad = adata.read_h5ad(f)
        plan_c = cells[cells["compartment"] == m["compartment"]].sort_values("soma_joinid")
        # (a) join keys: same cells, same order, same metadata as the plan
        if not np.array_equal(ad.obs["soma_joinid"].to_numpy(), plan_c["soma_joinid"].to_numpy()):
            problems.append(f"{m['file']}: soma_joinid order differs from the plan"); continue
        for col in ("dataset_id", "donor_id", "cell_type", "person", "sex"):
            if not np.array_equal(ad.obs[col].astype(str).to_numpy(), plan_c[col].astype(str).to_numpy()):
                problems.append(f"{m['file']}: obs column {col} differs from the plan")
        # (b) sex concordance per donor record, from the expression rows
        names = list(ad.var["symbol"])
        X = ad.X.tocsc()
        xist = np.asarray(X[:, names.index(XIST)].todense()).ravel() > 0
        yidx = [names.index(g) for g in YGENES if g in names]
        ypos = np.asarray(X[:, yidx].sum(axis=1)).ravel() > 0
        o = ad.obs[["dataset_id", "donor_id", "person", "sex"]].astype(str).assign(x=xist, y=ypos)
        for (ds, dn), g in o.groupby(["dataset_id", "donor_id"]):
            rows.append({"compartment": m["compartment"], "dataset_id": ds, "donor_id": dn,
                         "person": g["person"].iloc[0], "n_cells": len(g),
                         "xist_pos": int(g["x"].sum()), "chrY_pos": int(g["y"].sum()),
                         "metadata_sex": g["sex"].iloc[0]})
    if not rows:
        sys.exit("no extracted compartments to verify")
    t = pd.DataFrame(rows)
    # pool a donor record across compartments before calling its sex
    r = (t.groupby(["dataset_id", "donor_id", "person", "metadata_sex"], as_index=False)
         .agg(compartments=("compartment", lambda c: ";".join(sorted(set(c)))),
              n_cells=("n_cells", "sum"), xist_pos=("xist_pos", "sum"), chrY_pos=("chrY_pos", "sum")))
    r["frac_xist_pos"] = (r["xist_pos"] / r["n_cells"]).round(4)
    r["frac_chrY_pos"] = (r["chrY_pos"] / r["n_cells"]).round(4)
    fx, fy = r["frac_xist_pos"], r["frac_chrY_pos"]
    r["expression_sex"] = np.select([(fx >= 0.2) & (fy < 0.1), (fy >= 0.2) & (fx < 0.1)],
                                    ["female", "male"], "mixed_or_low")
    r.loc[r["n_cells"] < a.min_cells, "expression_sex"] = "too_few_cells"
    callable_ = r["metadata_sex"].isin(["female", "male"]) & r["expression_sex"].isin(["female", "male"])
    r["concordant"] = pd.array([pd.NA] * len(r), dtype="boolean")
    r.loc[callable_, "concordant"] = r.loc[callable_, "expression_sex"] == r.loc[callable_, "metadata_sex"]
    r.to_csv(d / "census_extract_join_check.tsv", sep="\t", index=False)
    called = r[callable_]
    disc = called[~called["concordant"].astype(bool)]
    print(f"files verified: {len(man)} ({', '.join(man['compartment'])})")
    missing = sorted(set(cells["compartment"]) - set(man["compartment"]))
    stale = sorted(set(man["compartment"]) - set(cells["compartment"]))
    print(f"plan compartments not yet extracted: {missing or 'none'}")
    if stale:
        problems.append(f"extracted compartments no longer in the plan: {stale} (extract --prune-obsolete)")
    print(f"join keys: {'OK' if not problems else 'PROBLEMS'}")
    for p_ in problems:
        print("  " + p_)
    print(f"sex check: {len(r)} donor records; {len(called)} callable; "
          f"{len(called) - len(disc)} concordant, {len(disc)} discordant; "
          f"uncalled: " + ", ".join(f"{k}={v}" for k, v in r.loc[~callable_, "expression_sex"].value_counts().items()))
    if len(disc):
        print(disc[["dataset_id", "donor_id", "n_cells", "frac_xist_pos", "frac_chrY_pos", "metadata_sex"]].to_string(index=False))
    rate = len(disc) / max(len(called), 1)
    # A wrong join scrambles sex at ~50%; a few discordant records are metadata errors.
    if problems or rate > 0.05:
        sys.exit(f"FAIL: join problems={len(problems)}, sex discordance {rate:.1%} (threshold 5%)")
    print(f"PASS: join keys intact; sex discordance {rate:.1%} (threshold 5%)")


# ------------------------------------------------------------------------------- extract
def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def extract(a) -> None:
    import anndata as adata
    import scipy.sparse as sp
    d = Path(a.phase0b_dir)
    cells = pd.read_parquet(d / "census_extract_plan_cells.parquet")
    release = cells["release"].iloc[0]
    out = Path(a.extract_dir or d.parent / "census_extract" / release)
    out.mkdir(parents=True, exist_ok=True)
    uni = pd.read_csv(d / "census_extract_gene_universe.tsv", sep="\t", dtype={"var_joinid": int},
                      keep_default_na=False)
    uni = uni[uni["var_joinid"] >= 0].sort_values("var_joinid")
    fp = pd.read_csv(d / "census_extract_feature_presence.tsv", sep="\t")
    comps = a.only or sorted(cells["compartment"].unique())
    man_path = out / "MANIFEST.tsv"
    man = pd.read_csv(man_path, sep="\t") if man_path.exists() else pd.DataFrame()
    reuse = {}   # file -> sorted soma_joinids, for files whose genes equal the universe
    for _, m in (man.iterrows() if len(man) else []):
        fpath = out / m["file"]
        if fpath.exists():
            b = adata.read_h5ad(fpath, backed="r")
            if list(b.var["feature_id"]) == list(uni["feature_id"]):
                reuse[fpath] = b.obs["soma_joinid"].to_numpy()
            b.file.close()
    with open_census(release) as census:
        pres = census["census_data"][ORGANISM].ms["RNA"]["feature_dataset_presence_matrix"]
        dsets = census["census_info"]["datasets"].read(column_names=["soma_joinid", "dataset_id"]).concat().to_pandas()
        for cid in comps:
            f = out / f"{cid}.h5ad"
            if f.exists() and len(man) and (man["compartment"] == cid).any():
                print(f"exists: {f.name}"); continue
            plan_c = cells[cells["compartment"] == cid].sort_values("soma_joinid").reset_index(drop=True)
            parts, got, t0 = [], [], time.time()
            want = plan_c["soma_joinid"].to_numpy()
            todo = np.ones(len(want), dtype=bool)
            for fpath, fj in reuse.items():            # copy rows already on disk
                hit = todo & np.isin(want, fj)
                if not hit.any():
                    continue
                pos = np.searchsorted(fj, want[hit])
                b = adata.read_h5ad(fpath, backed="r")
                sub = b[pos].to_memory()
                b.file.close()
                if not np.array_equal(sub.obs["soma_joinid"].to_numpy(), want[hit]):
                    sys.exit(f"{cid}: reuse from {fpath.name} returned the wrong cells")
                parts.append(sp.csr_matrix(sub.X).astype(np.float32)); got.append(want[hit])
                todo &= ~hit
                print(f"  {cid}: reused {hit.sum():,} cells from {fpath.name}", flush=True)
            fetch_j = want[todo]
            for i in range(0, len(fetch_j), a.chunk):
                jj = fetch_j[i:i + a.chunk]
                ad = fetch(census, jj, uni["var_joinid"].to_numpy())
                order = np.argsort(ad.obs["soma_joinid"].to_numpy())
                if not np.array_equal(ad.obs["soma_joinid"].to_numpy()[order], jj):
                    sys.exit(f"{cid}: chunk {i} returned different cells than requested")
                vo = np.argsort(ad.var["soma_joinid"].to_numpy())
                if not np.array_equal(ad.var["soma_joinid"].to_numpy()[vo], uni["var_joinid"].to_numpy()):
                    sys.exit(f"{cid}: returned genes differ from the universe")
                parts.append(sp.csr_matrix(ad.X)[order][:, vo].astype(np.float32)); got.append(jj)
                print(f"  {cid}: fetched {min(i + a.chunk, len(fetch_j)):,}/{len(fetch_j):,} "
                      f"({time.time() - t0:.0f}s)", flush=True)
            gj = np.concatenate(got)
            X = sp.vstack(parts).tocsr()[np.argsort(gj)]
            if not np.array_equal(np.sort(gj), want):
                sys.exit(f"{cid}: assembled cells differ from the plan")
            if np.isnan(X.data).any() or not np.all(X.data == np.round(X.data)):
                sys.exit(f"{cid}: raw counts are not finite integers")
            ds_c = dsets[dsets["dataset_id"].isin(plan_c["dataset_id"].unique())]
            pt = pres.read((ds_c["soma_joinid"].to_numpy(), uni["var_joinid"].to_numpy())).tables().concat().to_pandas()
            pt = pt[pt["soma_data"]].merge(ds_c.rename(columns={"soma_joinid": "soma_dim_0"}), on="soma_dim_0")
            pm = (pd.crosstab(pt["dataset_id"], pt["soma_dim_1"]).reindex(
                index=sorted(plan_c["dataset_id"].unique()), columns=uni["var_joinid"], fill_value=0) > 0)
            obs = plan_c.copy()
            obs.index = obs["soma_joinid"].astype(str).to_numpy()
            obs.index.name = None
            var = uni.set_index("feature_id", drop=False)
            var.index.name = None
            obj = adata.AnnData(X=X, obs=obs, var=var)
            obj.uns["feature_presence"] = {"dataset_id": list(pm.index),
                                           "matrix": pm.to_numpy().astype(np.uint8)}
            obj.uns["provenance"] = {"census_release": release, "X_name": "raw", "compartment": cid,
                                     "script": "scripts/phase0b/census_expression_extract.py"}
            tmp = f.with_suffix(".h5ad.partial")
            obj.write_h5ad(tmp, compression="gzip")
            back = adata.read_h5ad(tmp, backed="r")
            if not (np.array_equal(back.obs["soma_joinid"].to_numpy(), plan_c["soma_joinid"].to_numpy())
                    and back.shape == (len(plan_c), len(uni))):
                sys.exit(f"{cid}: re-read file does not match the plan")
            back.file.close()
            tmp.rename(f)
            row = {"compartment": cid, "file": f.name, "n_cells": len(plan_c), "n_genes": len(uni),
                   "nnz": int(X.nnz), "sha256": sha256(f), "census_release": release}
            man = pd.concat([man[man.get("compartment", pd.Series(dtype=str)) != cid] if len(man) else man,
                             pd.DataFrame([row])], ignore_index=True)
            man.to_csv(man_path, sep="\t", index=False)
            print(f"wrote {f.name}: {len(plan_c):,} cells x {len(uni)} genes, nnz {X.nnz:,}")
    stale = man[~man["compartment"].isin(cells["compartment"].unique())] if len(man) else man
    for _, m in stale.iterrows():
        if a.prune_obsolete:
            (out / m["file"]).unlink(missing_ok=True)
            print(f"pruned obsolete compartment file {m['file']} (no longer in the plan)")
        else:
            print(f"WARNING: {m['file']} is not in the plan; rerun with --prune-obsolete")
    if a.prune_obsolete and len(stale):
        man = man[man["compartment"].isin(cells["compartment"].unique())]
        man.to_csv(man_path, sep="\t", index=False)
    print(f"manifest: {man_path}")


def main() -> None:
    p = argparse.ArgumentParser()
    s = p.add_subparsers(dest="cmd", required=True)
    a = s.add_parser("plan"); a.add_argument("tiers"); a.add_argument("benchmarks")
    a.add_argument("hgnc"); a.add_argument("phase0b_dir")
    a.add_argument("--from-parquet", action="store_true",
                   help="re-tabulate the saved plan cells instead of re-querying Census obs")
    v = s.add_parser("verify"); v.add_argument("phase0b_dir"); v.add_argument("--extract-dir")
    v.add_argument("--min-cells", type=int, default=20)
    e = s.add_parser("extract"); e.add_argument("phase0b_dir"); e.add_argument("--extract-dir")
    e.add_argument("--only", nargs="*"); e.add_argument("--chunk", type=int, default=100_000)
    e.add_argument("--prune-obsolete", action="store_true",
                   help="delete extracted files of compartments no longer in the plan (after reuse)")
    args = p.parse_args()
    {"plan": plan, "verify": verify, "extract": extract}[args.cmd](args)


if __name__ == "__main__":
    main()
