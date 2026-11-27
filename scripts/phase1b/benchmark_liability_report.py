#!/usr/bin/env python3
"""Phase 1b: benchmark and control outcomes on the LIABILITY axis only.

    python3 -I benchmark_liability_report.py <repo> <out_dir>

Only one of the three evaluation axes can be scored at this checkpoint: tumor_signal and
localization need the GSE152048 processing that comes later. The two tumor axes are reported as
`pending`, NOT as passes, and the stromal-signal controls -- which are evaluated on the
localization axis -- are explicitly left unscored.

The frozen config/benchmarks.yaml supplies every expectation and label. Nothing here is tuned.
"""
import sys
from pathlib import Path

import pandas as pd


def main() -> None:
    repo = Path(sys.argv[1]).resolve()
    out = Path(sys.argv[2])
    sys.path.insert(0, str(repo / "src"))
    from scoring import contract as K
    from scoring.benchmarks import (benchmark_outcome, control_genes,
                                    liability_control_outcome)

    C = K.load()
    dec = pd.read_csv(out / "liability_candidate_decisions.tsv", sep="\t").set_index("gene")
    rows = []

    for b in C.benchmarks["benchmarks"]:
        gene = b["gene"]
        if gene not in dec.index:
            rows.append(dict(gene=gene, kind="benchmark", liability_state="absent_from_universe",
                             liability_label=None))
            continue
        d = dec.loc[gene]
        o = benchmark_outcome(C, gene=gene, liability_state=d.decision)
        ax = o.axes.get("liability_state")
        rows.append(dict(
            gene=gene, kind="benchmark", target=b.get("target"),
            liability_state=d.decision, liability_label=ax.label if ax else None,
            counts_as_recovery=o.counts_as_recovery,
            triggering=f"{d.triggering_compartments}|{d.triggering_organs}".strip("|"),
            blocking=d.blocking_compartments,
            hsc_decision=d.hsc_decision, hsc_status=d.hsc_status,
            tumor_signal_axis="pending_tumor_processing",
            localization_axis="pending_tumor_processing",
            eligible_rank="not_an_axis"))

    cg = control_genes(C)
    for gene in cg["normal_tissue_liability"]:
        d = dec.loc[gene]
        trig = tuple(str(d.triggering_compartments).split(";")) if pd.notna(
            d.triggering_compartments) else ()
        o = liability_control_outcome(C, gene=gene, gate_state=d.decision,
                                      triggering_compartments=trig)
        rows.append(dict(gene=gene, kind="control_liability", target=o.required_trigger,
                         liability_state=d.decision, liability_label=o.label,
                         counts_as_recovery=True,
                         triggering=f"{d.triggering_compartments}|{d.triggering_organs}".strip("|"),
                         blocking=d.blocking_compartments,
                         hsc_decision=d.hsc_decision, hsc_status=d.hsc_status,
                         tumor_signal_axis="n/a", localization_axis="n/a",
                         eligible_rank="not_an_axis"))
    for gene in cg["stromal_signal"]:
        d = dec.loc[gene]
        rows.append(dict(gene=gene, kind="control_stromal", target="localization axis",
                         liability_state=d.decision, liability_label="not_scored_at_this_axis",
                         counts_as_recovery=False,
                         triggering=f"{d.triggering_compartments}|{d.triggering_organs}".strip("|"),
                         blocking=d.blocking_compartments, hsc_decision=d.hsc_decision,
                         hsc_status=d.hsc_status, tumor_signal_axis="n/a",
                         localization_axis="pending_tumor_processing",
                         eligible_rank="not_an_axis"))

    df = pd.DataFrame(rows)
    df.to_csv(out / "benchmark_liability_report.tsv", sep="\t", index=False)
    print("== benchmarks, liability axis ==")
    print(df[df.kind == "benchmark"][["gene", "target", "liability_state", "liability_label",
                                      "counts_as_recovery"]].to_string(index=False))
    print("\n== normal-tissue liability controls (recovered requires the named trigger) ==")
    c = df[df.kind == "control_liability"]
    print(c[["gene", "target", "liability_state", "liability_label"]].to_string(index=False))
    print(f"\nrecovered: {int((c.liability_label == 'recovered').sum())} of {len(c)}")
    print("\n== stromal controls: NOT scored at this axis (localization pending) ==")
    print(df[df.kind == "control_stromal"][["gene", "liability_state",
                                            "liability_label"]].to_string(index=False))
    print(f"\nwrote {out / 'benchmark_liability_report.tsv'}")


if __name__ == "__main__":
    main()
