#!/usr/bin/env python3
"""Build the deterministic mini test fixture under tests/fixtures/mini/.

Usage:
    python3 -I make_mini_fixture.py <out_dir> [--seed 20261125]

SYNTHETIC DATA. Gene symbols are fictional (FXG01..FXG20, FXHK1) and Ensembl-like IDs use the
fake prefix ENSFX, so no fixture value can be mistaken for biology. Every gene is engineered to
exercise one path through the pipeline; `expected.tsv` states the outcome each gene should reach
under `fixture_rules.yaml`.

The rules file uses the vocabulary, precedence and state definitions of
config/decision_contract.yaml (tests/test_decision_contract.py checks they agree); only the
FLOORS are shrunk to fixture scale (3 persons, 2 per HSC source).

Layout (formats mirror the real inputs):
  tumor_sc/<patient>/{barcodes,features}.tsv.gz, matrix.mtx.gz   10x MatrixMarket, genes x cells
  tumor_sc/cells.tsv               barcode, patient, malignant, cell_type
  tumor_bulk/tpm.tsv               gene_id, symbol, then one column per sample
  tumor_bulk/samples.tsv           sample, cohort
  normal_sc/{barcodes,features}.tsv.gz, matrix.mtx.gz             one matrix, all sources
  normal_sc/cells.tsv              barcode, source, donor, compartment, tier, role, assay
  normal_sc/feature_presence.tsv   source, gene, measured  (a stored zero where measured=False
                                   is MISSING, not undetected)
  normal_bulk/tpm.tsv, samples.tsv GTEx-like, tissue per sample
  surfaceome.tsv                   gene_id, symbol, in_surfaceome
  fixture_rules.yaml               thresholds/floors used to derive expected.tsv
  expected.tsv                     gene -> expected stage outcomes
Rerunning with the same seed reproduces every file byte for byte (gzip mtime is fixed at 0).
"""
import argparse
import gzip
import io
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

GENES = [f"FXG{i:02d}" for i in range(1, 21)] + ["FXHK1"]
GID = {g: f"ENSFX{i:011d}" for i, g in enumerate(GENES, 1)}
NOT_IN_NORMAL_SC = {"FXG04"}            # outside the normal assay's feature universe
NOT_MEASURED_BY = {("srcB", "FXG05")}   # in the matrix as zeros, but srcB never measured it
NOT_SURFACE = {"FXG09"}                 # fails the surface filter

TUMOR_PATIENTS = ["P1", "P2"]
CELLS_PER_TUMOR = {"malignant": 24, "macrophage": 4, "endothelial": 2}
NORMAL = [  # source, compartment, tier, donors
    ("srcA", "marrow_HSC", "A", ["A1", "A2", "A3"]),
    ("srcB", "marrow_HSC", "A", ["B1", "B2"]),
    ("srcC", "lung_AT2", "A", ["C1", "C2", "C3"]),
    ("srcC", "lung_club", "A", ["C1", "C2"]),          # SUPPORTING; 2 donors < floor 3 (inadequate)
    ("srcC", "heart_cardiomyocyte", "A", ["C1", "C2", "C3"]),
    ("srcC", "brain_neuron", "A", ["C1", "C2", "C3"]),
    ("srcC", "kidney_podocyte", "A", ["C1", "C2", "C3"]),
    ("srcC", "liver_hepatocyte", "A", ["C1", "C2", "C3"]),
    ("srcA", "bone_osteoblast", "B", ["A1", "A2", "A3"]),
]
CELLS_PER_DONOR_COMPARTMENT = 25

SUPPORTING = {"lung_club"}
RULES = {
    "note": "Fixture-scale floors; every state, threshold and rule otherwise as config/decision_contract.yaml.",
    "contract": "config/decision_contract.yaml",
    "detect_fraction": 0.10,        # scRNA tau: unit above_threshold if >= 10% of its cells have count >= 1
    "min_cells_per_donor": 20,
    "min_persons_required": 3,      # fixture floor for non-HSC Tier A compartments
    "hsc_rule": {"kind": "per_source", "min_persons_per_source": 2, "sources": ["srcA", "srcB"]},
    "enrichment_ratio": 2.0,        # decision_contract thresholds.tumor.enrichment_ratio.primary
    "tumor_detect_fraction": 0.10,
    # organ-level bulk half of the Tier A requirement (decision_contract bulk_normal). The
    # threshold is the real one; the donor minimum is shrunk to fixture scale (real: 20).
    "bulk_expressed_tpm": 1.0,
    "bulk_min_donors_for_clearance": 2,
    "bulk_organs_without_tissue": ["bone", "bone_marrow"],
    "feature_presence_rule": "per_gene_measuring_datasets_only",
    "supporting_compartments": sorted(SUPPORTING),
    "precedence": ["1: any Tier A positive -> flagged: a compartment (required or supporting) "
                   "positive, or a required organ's bulk above_threshold",
                   "2: any required compartment or required organ bulk insufficient_evidence -> "
                   "insufficient_evidence (names them)",
                   "3: else -> eligible_for_exploratory_ranking"],
}

# Engineered behaviour. Fractions are of cells with count > 0.
#   tumor: per patient malignant fraction; stroma: fraction in macrophage/endothelial
#   normal: {(compartment, donor): fraction}; default 0 everywhere
SPEC = {
    "FXG01": dict(tumor=[0.9, 0.9], expect="eligible_for_exploratory_ranking",
                  why="malignant-restricted, every Tier A compartment assayed and negative"),
    "FXG02": dict(tumor=[0.9, 0.9], normal={("marrow_HSC", "A2"): 0.5}, expect="flagged",
                  why="one HSC donor positive; precedence 1 - never averaged against negatives"),
    "FXG03": dict(tumor=[0.8, 0.8], normal={("lung_AT2", d): 0.6 for d in ("C1", "C2", "C3")},
                  expect="flagged", why="lung AT2 positive"),
    "FXG04": dict(tumor=[0.9, 0.9], expect="insufficient_evidence",
                  why="gene outside the normal assay universe -> coverage outside_panel"),
    "FXG05": dict(tumor=[0.9, 0.9], expect="insufficient_evidence",
                  why="srcA HSC negative_adequate; srcB never measured FXG05 (its zeros are missing) -> HSC production table: insufficient_evidence"),
    "FXG06": dict(tumor=[0.05, 0.05], stroma=0.9, expect="fails_localization",
                  why="expression is in macrophages/endothelium, not malignant cells"),
    "FXG07": dict(tumor=[0.9, 0.0], expect="eligible_for_exploratory_ranking",
                  why="prevalence 1 of 2 patients; tests prevalence reported separately from magnitude"),
    "FXG08": dict(tumor=[0.4, 0.4], expect="eligible_for_exploratory_ranking",
                  why="antigen-negative malignant fraction 0.6 in both patients"),
    "FXG09": dict(tumor=[0.9, 0.9], expect="fails_surface_filter", why="not in surfaceome"),
    "FXG10": dict(tumor=[0.02, 0.02], bulk_high=True, expect="fails_tumor_signal",
                  why="bulk high but single-cell malignant detection below threshold"),
    "FXG11": dict(tumor=[0.9, 0.9], normal={("bone_osteoblast", d): 0.7 for d in ("A1", "A2", "A3")},
                  expect="eligible_for_exploratory_ranking",
                  why="Tier B bone positive only: a penalty, never a gate"),
    "FXG12": dict(tumor=[0.9, 0.9], normal={("marrow_HSC", "B1"): 0.04},
                  expect="eligible_for_exploratory_ranking",
                  why="srcA HSC undetected, srcB detected_below_threshold: both below threshold, not a conflict"),
    "FXG13": dict(tumor=[0.9, 0.9], normal={("lung_club", "C1"): 0.5}, expect="flagged",
                  why="supporting compartment positive flags, though lung_club coverage is inadequate (2 < 3)"),
    "FXHK1": dict(tumor=[0.95, 0.95], stroma=0.95,
                  normal={(c, d): 0.9 for _, c, _, ds in NORMAL for d in ds},
                  expect="flagged", why="housekeeping-like: positive in every compartment"),
}
for g in GENES:   # background genes: low everywhere, never tumor-detected
    SPEC.setdefault(g, dict(tumor=[0.0, 0.0], expect="fails_tumor_signal",
                            why="background gene, not detected in tumor"))


def write_mtx(d: Path, genes: list, barcodes: list, mat: np.ndarray) -> None:
    """mat is genes x cells (int). Gzip with mtime=0 for byte-identical reruns."""
    d.mkdir(parents=True, exist_ok=True)

    def gz(name: str, text: str) -> None:
        with open(d / name, "wb") as fh, gzip.GzipFile(fileobj=fh, mode="wb", mtime=0) as z:
            z.write(text.encode())
    gz("barcodes.tsv.gz", "".join(f"{b}\n" for b in barcodes))
    gz("features.tsv.gz", "".join(f"{GID[g]}\t{g}\tGene Expression\n" for g in genes))
    r, c = np.nonzero(mat)
    buf = io.StringIO()
    buf.write("%%MatrixMarket matrix coordinate integer general\n%\n")
    buf.write(f"{mat.shape[0]} {mat.shape[1]} {len(r)}\n")
    for i, j in zip(r, c):
        buf.write(f"{i + 1} {j + 1} {mat[i, j]}\n")
    gz("matrix.mtx.gz", buf.getvalue())


def fill(rng, n: int, frac: float) -> np.ndarray:
    """n counts with exactly round(frac*n) nonzero entries (counts 1..5), positions random."""
    k = int(round(frac * n))
    v = np.zeros(n, dtype=int)
    if k:
        v[rng.choice(n, size=k, replace=False)] = rng.integers(1, 6, size=k)
    return v


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("out_dir")
    ap.add_argument("--seed", type=int, default=20261125)
    a = ap.parse_args()
    out = Path(a.out_dir)
    rng = np.random.default_rng(a.seed)

    # ---- tumor single-cell
    cells = []
    for pi, p in enumerate(TUMOR_PATIENTS):
        bcs, types = [], []
        for t, n in CELLS_PER_TUMOR.items():
            bcs += [f"{p}_{t}_{i:02d}" for i in range(n)]
            types += [t] * n
        types = np.array(types)
        mat = np.zeros((len(GENES), len(bcs)), dtype=int)
        for gi, g in enumerate(GENES):
            s = SPEC[g]
            mal = types == "malignant"
            mat[gi, mal] = fill(rng, mal.sum(), s["tumor"][pi])
            mat[gi, ~mal] = fill(rng, (~mal).sum(), s.get("stroma", 0.0))
        write_mtx(out / "tumor_sc" / p, GENES, bcs, mat)
        cells += [{"barcode": b, "patient": p, "malignant": t == "malignant", "cell_type": t}
                  for b, t in zip(bcs, types)]
    pd.DataFrame(cells).to_csv(out / "tumor_sc" / "cells.tsv", sep="\t", index=False)

    # ---- tumor bulk (6 samples)
    samples = [f"S{i}" for i in range(1, 7)]
    bulk = pd.DataFrame({"gene_id": [GID[g] for g in GENES], "symbol": GENES})
    for s_ in samples:
        bulk[s_] = [round(float(50 if (max(SPEC[g]["tumor"]) >= 0.4 or SPEC[g].get("bulk_high"))
                                else 0.5) * (1 + 0.1 * rng.standard_normal()), 3) for g in GENES]
    (out / "tumor_bulk").mkdir(parents=True, exist_ok=True)
    bulk.to_csv(out / "tumor_bulk" / "tpm.tsv", sep="\t", index=False)
    pd.DataFrame({"sample": samples, "cohort": "FIXBULK"}).to_csv(
        out / "tumor_bulk" / "samples.tsv", sep="\t", index=False)

    # ---- normal single-cell (one matrix; FXG04 absent from its feature universe)
    ngenes = [g for g in GENES if g not in NOT_IN_NORMAL_SC]
    bcs, meta, cols = [], [], []
    for src, comp, tier, donors in NORMAL:
        for d in donors:
            for i in range(CELLS_PER_DONOR_COMPARTMENT):
                b = f"{src}_{comp}_{d}_{i:02d}"
                bcs.append(b)
                meta.append({"barcode": b, "source": src, "donor": d, "compartment": comp,
                             "tier": tier,
                             "role": "supporting" if comp in SUPPORTING else
                                     ("penalty" if tier == "B" else "required"),
                             "assay": "scRNA"})
            col = np.zeros((len(ngenes), CELLS_PER_DONOR_COMPARTMENT), dtype=int)
            for gi, g in enumerate(ngenes):
                col[gi] = fill(rng, CELLS_PER_DONOR_COMPARTMENT,
                               SPEC[g].get("normal", {}).get((comp, d), 0.0))
            cols.append(col)
    write_mtx(out / "normal_sc", ngenes, bcs, np.hstack(cols))
    pd.DataFrame(meta).to_csv(out / "normal_sc" / "cells.tsv", sep="\t", index=False)
    srcs = sorted({src for src, *_ in NORMAL})
    pd.DataFrame([{"source": sr, "gene": g, "measured": (sr, g) not in NOT_MEASURED_BY}
                  for sr in srcs for g in ngenes]).to_csv(
        out / "normal_sc" / "feature_presence.tsv", sep="\t", index=False)

    # ---- normal bulk (GTEx-like)
    tissues = ["Lung", "Heart - Left Ventricle", "Brain - Cortex", "Kidney - Cortex", "Liver"]
    nb_samples = [f"N{t[:3].upper()}{i}" for t in tissues for i in (1, 2)]
    nb = pd.DataFrame({"gene_id": [GID[g] for g in GENES], "symbol": GENES})
    for s_ in nb_samples:
        nb[s_] = [40.0 if g == "FXHK1" or (g == "FXG03" and s_.startswith("NLUN")) else 0.2
                  for g in GENES]
    (out / "normal_bulk").mkdir(parents=True, exist_ok=True)
    nb.to_csv(out / "normal_bulk" / "tpm.tsv", sep="\t", index=False)
    pd.DataFrame({"sample": nb_samples, "tissue": [t for t in tissues for _ in (1, 2)],
                  "donor": [f"G{i}" for _ in tissues for i in (1, 2)]}).to_csv(
        out / "normal_bulk" / "samples.tsv", sep="\t", index=False)

    # ---- surfaceome, rules, expected
    pd.DataFrame({"gene_id": [GID[g] for g in GENES], "symbol": GENES,
                  "in_surfaceome": [g not in NOT_SURFACE for g in GENES]}).to_csv(
        out / "surfaceome.tsv", sep="\t", index=False)
    with open(out / "fixture_rules.yaml", "w") as fh:
        yaml.safe_dump(RULES, fh, sort_keys=False)
    pd.DataFrame([{"gene": g, "gene_id": GID[g], "expected": SPEC[g]["expect"],
                   "why": SPEC[g]["why"]} for g in GENES]).to_csv(
        out / "expected.tsv", sep="\t", index=False)
    print(f"wrote fixture to {out}: {len(GENES)} genes, {len(TUMOR_PATIENTS)} tumor patients, "
          f"{len(bcs)} normal cells")


if __name__ == "__main__":
    main()
