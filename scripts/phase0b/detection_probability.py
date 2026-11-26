#!/usr/bin/env python3
"""Sampling arithmetic for donor floors: how often does a donor panel of size n contain no
expressing donor at all?

Usage:
    python3 -I detection_probability.py <out_prefix> [--n-max 20]

WHAT THIS IS: an illustration of how sampling depth limits a "not detected in any donor" call.
It motivates reporting the donor count beside every negative, and it gives the HSC pilot bound
(9 donors) a stated cost.

WHAT THIS IS NOT: a clinical safety-risk estimate, a probability of on-target/off-tumor
toxicity, or a validated standard for how many donors are enough. No published standard fixes
the donor floor at 9, 10 or any other number. 9 vs 10 is a design parameter of this project.

Model: P(no expressing donor among n) = (1 - p)^n

Assumptions (each one can fail, and each failure is listed with its direction):
  A1  Expression is a per-PERSON trait present in a fraction p of the population (e.g. an
      allele-, age- or state-dependent program). It does NOT model a gene expressed at low level
      in every person; that case is a per-cell detection-sensitivity problem, not a sampling one.
  A2  Donors are independent draws from the population that matters (pediatric/AYA patients).
      The atlas donors are healthy volunteers aged 2-31 from one centre; GSE245108 donors are
      healthy adults 21-34. Neither is a random sample of osteosarcoma patients.
  A3  Per-donor detection is perfect: an expressing donor is always called positive. Real
      calls miss expressors when cells per donor are few or the transcript is lowly captured,
      so the true miss probability is HIGHER than (1-p)^n. Every row is a LOWER bound on misses.
  A4  p is unknown. The table is a grid over p, not an estimate of p for any gene.
  A5  The two cohorts are exchangeable for this purpose. Pooling them (n = 17) assumes the same
      p and the same detection sensitivity in both, which a per-source rule does not need.

Writes <out_prefix>_grid.tsv (n x p) and <out_prefix>_n_required.tsv (smallest n with
miss probability <= 10% / 5% / 1% for each p).
"""
import argparse
import math

import pandas as pd

P_GRID = [0.05, 0.10, 0.20, 0.30, 0.50]
TARGETS = [0.10, 0.05, 0.01]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("out_prefix")
    ap.add_argument("--n-max", type=int, default=20)
    a = ap.parse_args()
    grid = pd.DataFrame({"n_donors": range(1, a.n_max + 1)})
    for p in P_GRID:
        grid[f"p={p:.2f}"] = [(1 - p) ** n for n in grid["n_donors"]]
    grid.to_csv(f"{a.out_prefix}_grid.tsv", sep="\t", index=False, float_format="%.4f")
    req = pd.DataFrame([{"p": p, **{f"n_for_miss<={t:.2f}": math.ceil(math.log(t) / math.log(1 - p))
                                    for t in TARGETS}} for p in P_GRID])
    req.to_csv(f"{a.out_prefix}_n_required.tsv", sep="\t", index=False)
    show = grid[grid["n_donors"].isin([5, 8, 9, 10, 17, 20])]
    print("P(no expressing donor among n) — LOWER bound on misses (assumption A3):")
    print(show.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    print("\nsmallest n for a given miss probability:")
    print(req.to_string(index=False))


if __name__ == "__main__":
    main()
