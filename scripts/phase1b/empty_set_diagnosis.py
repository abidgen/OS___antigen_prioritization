#!/usr/bin/env python3
"""Why is the exploratory candidate set empty: a strict threshold, or no signal?

DIAGNOSTIC ONLY. This script reads the frozen thresholds and reports where candidates fall
relative to them. It does not propose, tune or apply any threshold, and it writes nothing that
feeds a decision. Run:

    PYTHONPATH=src python3 -I scripts/phase1b/empty_set_diagnosis.py

Answer it produces: the tumour threshold is attainable (238 of 2,689 measured candidates clear
the moderate floor, 19 reach high_malignant), but every one of those is `flagged` by the
liability gate. Tumour abundance and normal-tissue selectivity are anti-correlated, so the
intersection is empty. That is a property of the surfaceome, not of the calibration.
"""
from pathlib import Path
import pandas as pd

IP = Path("data/interim/phase1b")
MODERATE_FLOOR = 0.10   # frozen: config/decision_contract.yaml tumor_signal.moderate
HIGH_MALIGNANT = 0.50   # frozen: config/decision_contract.yaml high_malignant_median
BINS = [-1e-9, 0.001, 0.01, 0.05, 0.10, 0.25, 0.50, 1.0]
LABELS = ["~0", "0.001-0.01", "0.01-0.05", "0.05-0.10", "0.10-0.25", "0.25-0.50", ">=0.50"]


def main() -> None:
    g = pd.read_csv(IP / "tumor_full_feature_gene_summary.tsv", sep="\t")
    dec = pd.read_csv(IP / "liability_candidate_decisions.tsv", sep="\t")
    gate = dec.set_index("gene").decision

    # MEASURED means present in the CellRanger reference. Do NOT filter on feature_status
    # with a prefix test: the status `meets_detection_threshold_in_at_least_one_patient`
    # does not start with "measured", so such a filter silently drops the genes that pass.
    m = g[g.in_cellranger_reference == True].copy()          # noqa: E712
    m["gate"] = m.gene.map(gate)

    # The gene summary carries 2,803 rows: the 2,801 surfaceome candidates PLUS the two GD2
    # synthesis-enzyme proxies, which have no gate decision because they are never ranked
    # against protein candidates. Drop them EXPLICITLY: a crosstab silently drops a NaN gate,
    # which would make the binned table sum to 2 fewer than the stated universe.
    proxies = sorted(m.loc[m.gate.isna(), "gene"])
    assert proxies == ["B4GALNT1", "ST8SIA1"], f"unexpected row without a gate decision: {proxies}"
    print(f"excluded from the candidate universe (GD2 proxies, reported separately): "
          f"{', '.join(proxies)}\n")
    m = m[m.gate.notna()].copy()

    n_unmeasured = int((g.in_cellranger_reference == False).sum())          # noqa: E712
    assert len(m) == 2687, len(m)
    assert len(m) + n_unmeasured == 2801, (len(m), n_unmeasured)

    n_mod = int((m.median_detection_fraction >= MODERATE_FLOOR).sum())
    n_high = int((m.median_detection_fraction >= HIGH_MALIGNANT).sum())
    mod = m[m.median_detection_fraction >= MODERATE_FLOOR]
    print(f"== is the frozen tumour threshold attainable? ==")
    print(f"  clear the moderate floor (>= {MODERATE_FLOOR}): {n_mod} of {len(m)} measured candidates")
    print(f"  reach high_malignant     (>= {HIGH_MALIGNANT}): {n_high}")
    print(f"  gate states among those {n_mod}: {mod.gate.value_counts().to_dict()}")
    assert (mod.gate == "flagged").all(), "a non-flagged candidate clears the floor: rerun the census"
    print("  -> attainable, but ONLY by candidates the liability gate excludes.\n")

    b = pd.cut(m.median_detection_fraction, BINS, labels=LABELS)
    t = pd.crosstab(b, m.gate)
    t["pct_eligible"] = (100 * t.get("eligible_for_exploratory_ranking", 0) / t.sum(axis=1)).round(1)
    print("== abundance vs selectivity, binned ==")
    print(t.to_string(), "\n")

    print("== the high-abundance end: why it is all flagged ==")
    print(m.nlargest(8, "median_detection_fraction")[
        ["gene", "median_detection_fraction", "tumor_signal", "gate"]].to_string(index=False))
    print("  (tetraspanins, MHC class I, integrins, syndecans: abundant everywhere)\n")

    e40 = m[m.gate == "eligible_for_exploratory_ranking"]
    print("== the gate survivors: selective because barely transcribed ==")
    print(e40.nlargest(6, "median_detection_fraction")[
        ["gene", "median_detection_fraction", "max_patient_detection_fraction",
         "tumor_signal"]].to_string(index=False), "\n")

    r = m[m.gene == "LRRC15"].iloc[0]
    print("== LRRC15: misses on heterogeneity, not magnitude ==")
    print(f"  median over {int(r.n_evaluable_patients)} patients {r.median_detection_fraction:.4f} "
          f"| best patient {r.max_patient_detection_fraction:.4f} "
          f"| patients >= {MODERATE_FLOOR}: {int(r.n_patients_meeting_threshold)}")
    pp = pd.read_csv(IP / "benchmark_investigation_per_patient.tsv", sep="\t")
    s = pp[pp.gene == "LRRC15"][["patient", "f_malignant"]].sort_values(
        "f_malignant", ascending=False)
    print(s.to_string(index=False))
    print("  The median falls between a higher and a lower group of patients, so summarising by\n"
          "  the median describes neither. With 11 patients this does NOT establish two\n"
          "  biological subgroups, and an RNA detection fraction does not establish surface\n"
          "  protein density. It is an ESTIMAND choice, not threshold strictness, and changing\n"
          "  the primary objective to a patient subset is an owner decision.")

    print("\n== is the anti-correlation mechanistic? ==")
    from scipy import stats
    d = dec.merge(m[["gene", "median_detection_fraction"]], on="gene")
    rho = stats.spearmanr(d.median_detection_fraction, d.n_triggering)
    print(f"  Spearman(tumour detection fraction, n Tier A compartments triggering) = "
          f"{rho.statistic:.3f}  p={rho.pvalue:.2e}")
    bt = d.groupby(pd.cut(d.median_detection_fraction, BINS, labels=LABELS), observed=True).agg(
        n=("gene", "size"), mean_triggering=("n_triggering", "mean"),
        pct_flagged=("decision", lambda x: 100 * (x == "flagged").mean()))
    print(bt.round(2).to_string())
    assert rho.statistic > 0.5, "the anti-correlation is no longer mechanistic: re-read the finding"
    print("""
  Tier A assays 24 compartments. A gene detected in half of osteosarcoma's malignant cells is
  detected in ~23 of them. So the tumour axis and the liability gate are not two independent
  criteria that happen to conflict: both are driven by expression BREADTH. No choice of cutoff
  separates them, because the cutoffs are reading the same underlying quantity twice.

  CAVEAT, and it is not resolved by these data: every detection fraction here depends on
  transcript abundance and sequencing depth, so part of this correlation may be shared
  DETECTABILITY rather than shared biology -- an abundant transcript is easier to detect
  everywhere, tumour and normal alike. Within-patient downsampling shows detection falling
  58-74% at the shallowest level, so the measurement floor is real. Distinguishing shared
  biology from shared detectability needs protein-level evidence on patient tissue, which no
  in-scope dataset provides. Until then the empty set is firmly established as an OUTCOME, and
  its mechanism is established only up to this ambiguity.""")

    out = IP / "empty_set_diagnosis.tsv"
    t.to_csv(out, sep="\t")
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
