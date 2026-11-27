# The exact-half prevalence boundary, and when `high_median_low_prevalence` can occur

Written 2026-11-27, outside the frozen configurations deliberately. This document records a
mathematical property of the approved tumor definitions. It changes **no rule**: the rule in
`config/decision_contract.yaml` is correct and is implemented correctly
(`src/scoring/tumor.py::tumor_signal`). What it corrects is one **rationale sentence** inside
the contract, which over-claims how often the boundary is reached. The contract is pinned by
the frozen `config/benchmarks.yaml`, so editing it would break the freeze; the discrepancy is
recorded here instead.

## The two definitions involved

- **`majority_detected`** — `thresholds.tumor.majority`: *strictly* more than half of the
  evaluable patients are `patient_detected`. Exactly half is **not** a majority.
- **`high_malignant`** vs **`high_median_low_prevalence`** — both require
  `median malignant detection fraction >= 0.50`. They differ only in `majority_detected`:
  with a majority the label is `high_malignant`; without one it is
  `high_median_low_prevalence`.

Magnitude is a function of the median; prevalence is a separate field. Neither is folded into
the other.

## The property

Let *n* be the number of evaluable patients, τ = 0.10 the per-patient detection threshold, and
*m* the median malignant detection fraction over evaluable patients.

**With *n* odd, `high_median_low_prevalence` is unreachable.**

The median is then a single patient's value, *v*⌈n/2⌉ in sorted order. If *m* ≥ 0.50 then that
patient and every patient above them — ⌈n/2⌉ patients, which for odd *n* is strictly more than
half — have a detection fraction ≥ 0.50 > τ, so they are all detected. That is a majority, so
the label is `high_malignant` by definition. No input with odd *n* can produce
`high_median_low_prevalence`.

**With *n* even, it is reachable, but only in a narrow window.**

The median is the mean of the two middle patients, (*v*ₙ/₂ + *v*ₙ/₂₊₁)/2. Exactly half detected
means the lower half sits below τ, so *v*ₙ/₂ < 0.10, and the median clears 0.50 only if
*v*ₙ/₂₊₁ > 0.90. Worked example, *n* = 10: five patients at 1.00 and five at 0.09 give a median
of 0.545 with 5 of 10 detected — `high_median_low_prevalence`. One more detected patient makes
it a majority and the label becomes `high_malignant`.

More generally, for even *n* the label requires the detected count to be exactly *n*/2 **and**
the lowest detected patient to be high enough to pull the mean of the two middle values to
0.50. A detected count below *n*/2 puts the median below τ, which lands in `low` or
`moderate`, not in a high-median label.

## Consequence for this project's cohorts

GSE152048 has 11 patients. Where all 11 are evaluable for a gene, *n* = 11 is odd and
`high_median_low_prevalence` **cannot** occur for that gene: the magnitude/prevalence
disagreement surfaces instead as `moderate` with `majority_detected: false`, which is reported
with both components and the detected/evaluable counts. The label becomes reachable only for
genes where an even number of patients is evaluable — e.g. 10 of 11, when one patient falls
below the 20-malignant-cell denominator.

So the label is not dead code, but it is a narrow case rather than a common one.

## The discrepancy being recorded

`config/decision_contract.yaml`, `tumor_terms.high_median_low_prevalence`, says of the
exact-half boundary:

> That boundary is the common case in an 11-patient cohort and is tested explicitly.

The second clause is accurate — `tests/test_engine_tumor.py` tests the boundary at both
parities. The first clause is **wrong**: with 11 evaluable patients the boundary cannot arise
at all, for the reason proved above. A precise replacement would read:

> Reachable only when the number of evaluable patients is EVEN (with an odd denominator the
> median is one patient's value, so median >= 0.50 forces a majority); the detected/evaluable
> counts are always reported beside the label.

**Not applied.** `decision_contract.yaml` is pinned by the frozen `benchmarks.yaml`, and a
wording fix is not worth re-freezing on its own initiative. It is offered for the owner to
accept, together with a re-freeze, or to leave as-is. Either way the computed outcomes are
unaffected.

## Where this is enforced

- `src/scoring/tumor.py::tumor_signal` — implements majority as `n_detected * 2 > n`.
- `tests/test_engine_tumor.py::test_exact_half_prevalence_is_not_a_majority` — the boundary at
  *n* = 10 and *n* = 11.
- `tests/test_engine_tumor.py::test_high_median_low_prevalence_is_reachable_only_with_an_even_denominator`
  — asserts the label at *n* = 10 and asserts it never appears across every detected count at
  *n* = 11.
