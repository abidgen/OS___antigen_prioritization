# Future composite scoring specification — written, deliberately not applied

Written 2026-11-28. The project requires a transparent composite score, with every component
reported alongside the total so a reader can recompute the rank under their own weights, so
the specification is set down here. **No weight in it is applied to any candidate in this
pilot.** Two preconditions are unmet: no eligibility definition has been approved, and the set
that would be ranked is empty (0 of 40 liability-eligible candidates reach `moderate` or
`high_malignant`, and 0 are `malignant_restricted` or `malignant_enriched`).

Nothing here is frozen. It is a proposal for owner review, and every number in it is a
placeholder pending that review.

---

## 1. Eligibility — a gate, evaluated before any arithmetic

The score is computed over `eligible_for_exploratory_ranking` candidates **only**. Tier A
liability never enters the weighted sum at any weight, including 1.0: a weighted term lets a
strong tumour score offset an HSC finding, which makes a hard constraint soft by construction
(the liability gate runs before ranking and is never a term inside the score; see
`config/liability_tiers.yaml` and `config/decision_contract.yaml`). The gate is already
implemented and tested (`src/scoring/gate.py`).

Three further admission requirements are **proposed, not approved**, and each needs an owner
decision because each can empty the set on its own:

| Requirement | Proposed form | Why it needs a decision |
|---|---|---|
| Tumour magnitude | `tumor_signal ∈ {moderate, high_malignant}` | At 10x depth only 19 of 2,237 genes reach `high_malignant`; requiring it alone empties the set |
| Malignant localization | `localization ∈ {malignant_restricted, malignant_enriched}` **and** the enrichment ratio ≥ 2.0× under the *least favourable* indeterminate-mesenchymal scenario | The primary-scenario ratio alone passes LRRC15 at 3.64× while the least favourable gives 1.24× |
| Extracellular accessibility | UniProt topology confirms an extracellular domain | Currently UNAVAILABLE for all 2,801 candidates — an un-ingested resource, not a biological failure, and it must not be scored as one |

A candidate failing an admission requirement is **not ranked and not scored**. It is reported
with the requirement it failed, exactly as `insufficient_evidence` is today.

---

## 2. Components — each reported beside the total, never only the total

Five components. Every one is already computed by a tested function, so the score adds no new
estimand.

| # | Component | Source | Direction |
|---|---|---|---|
| C1 | Tumour magnitude | median malignant detection fraction over evaluable patients (`tumor_signal`) | higher better |
| C2 | Tumour prevalence | fraction of evaluable patients meeting τ (`n_patients_meeting_threshold / n_evaluable`) | higher better |
| C3 | Malignant enrichment | malignant ÷ non-malignant detection fraction, at the **least favourable** scenario | higher better |
| C4 | Antigen-negative fraction | 1 − median detection fraction, the escape-risk term | lower better |
| C5 | Tier B burden | bone/osteoblast and other high-mass tissue penalty (`tier_b_component`) | lower better |

**C1 and C2 stay separate and are never blended.** A target in 30% of patients is a different
product from one in 90%, so prevalence is reported separately from magnitude; collapsing them
into one number
hides which of the two a candidate owes its rank to.

**C3 uses the least favourable scenario by default.** The non-malignant comparison group
contains no mesenchymal cells, so the primary ratio is an upper estimate. Using the optimistic
value would make the score's central claim — malignant restriction — the least robust part of
it. Both values are reported; the conservative one is what enters the sum.

Excluded from the weighted sum on purpose: Tier A state (it is the gate), rank itself
(descriptive), bulk prevalence (a separate estimand that is silent on which cell type
expresses a gene), and DepMap dependency (weak evidence in osteosarcoma; reported as a field).

---

## 3. Normalization

Within the eligible set, per component: **rank-based (percentile) normalization**, not min–max
or z-score.

- Min–max lets one outlier compress every other candidate into a narrow band.
- A z-score assumes a shape these distributions do not have — detection fractions are bounded
  in [0, 1] and heavily zero-inflated.
- Percentiles are invariant to the monotone transforms these quantities are defined up to.

Under the frozen benchmark policy (`config/benchmarks.yaml`), **percentiles are not reported
below 20 eligible candidates.** Below that
threshold the score reports ordinal ranks, the raw *n*, and the raw component values — no
percentile, because a percentile over 5 candidates invites reading noise as separation.

---

## 4. Weights — proposed, requiring approval, never assumed

| Component | Proposed weight | Argument |
|---|---|---|
| C3 malignant enrichment | 0.30 | Localization is where bulk-only analyses fail; it is a required gate, not a nice-to-have, and is the project's methodological core |
| C1 tumour magnitude | 0.25 | Antigen density drives CAR efficacy, but RNA detection is a weak proxy for it |
| C2 tumour prevalence | 0.20 | Determines whether a target is a product or a case report |
| C4 antigen-negative fraction | 0.15 | Escape risk; secondary to whether the target is there at all |
| C5 Tier B burden | 0.10 | Real liability, but Tier A already carries the disqualifying cases |

These are a design argument, not a measurement. They are recorded beside the total so a reader
can reject the weighting and recompute from the component table without rerunning anything.

**Weight sensitivity is mandatory, not optional.** Every published ranking ships with:
equal weights (0.20 each); each weight individually doubled and halved with the rest
renormalized; C3-only and C1-only orderings; and the rank range each candidate occupies across
all of them. A candidate whose rank is stable only under one weighting is reported as unstable.

---

## 5. Missing components

A missing component is **never** imputed, and never scored as zero — the same rule the gate
already enforces for expression evidence.

- A candidate missing any component is **not scored**. It appears in the output with the
  component named and an explicit `unscoreable_missing_component` state.
- Partial scoring with a reduced weight set is **not** permitted: it silently ranks candidates
  on different criteria and presents the result as one list.
- `unavailable` and `negative` stay distinct everywhere. Unavailable UniProt topology is not a
  failed topology check; `negative_inadequate` Tier B bone evidence is neither clearance nor a
  positive.

---

## 6. Ties and reporting

- Ties in the composite break on **C3, then C2, then C1**, in that order, and a residual tie is
  reported as a tie rather than ordered arbitrarily.
- The published table carries, per candidate: the five raw components, the five normalized
  components, the weights used, the total, the ordinal rank, the eligible-set size, the rank
  range under weight sensitivity, and every evidence state behind each component.
- **Two rankings are published side by side**, never one: *bone-blind* (Tier B bone excluded, so
  C5 covers only non-bone high-mass tissue) and *bone-adjusted* (C5 as specified). Organ-baseline
  liability and the osteosarcoma-specific weighting are separate arguments and a reader may
  accept one and reject the other, so organ-baseline liability and indication-specific weighting
  stay separate fields. Where the two orderings disagree, the
  disagreement is the reportable result.

---

## 7. Preconditions before this is ever run

1. Owner approval of the eligibility definition in §1, the components in §2, and the weights
   in §4.
2. A non-empty eligible set. Today it is empty, and an empty set is a finding — not a reason to
   relax §1 until something appears in it.
3. UniProt topology ingested, so extracellular accessibility is an evidence state rather than a
   blank.
4. The production scoring contract frozen, which is a separate freeze from
   `config/benchmarks.yaml` and happens at the end of Phase 1b.

Until all four hold, the pilot ships the evidence table, the coverage census, the gate
decisions and the attrition — which remain deliverable with an empty eligible set, and are what
this pilot delivers.
