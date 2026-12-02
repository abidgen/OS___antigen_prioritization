# Cross-study HSC label mapping, for the two-source production rule

**Written 2026-12-02, BEFORE any GSE245108 expression was read.** That order is the point of
this document. The two studies define "HSC" differently, so if the mapping were chosen after
seeing which definition produces which gate outcome, the definition would have been selected
against the result. Nothing here was informed by expression values, by candidate outcomes, or by
benchmark recovery. The pilot's HSC decisions are unchanged by this document; it governs the
production rule only.

This decision was deliberately deferred by `scripts/phase0b/gse245108_hsc_donors.py`, whose
header records: *"HSC = cluster label HSC-1 or HSC-2 (Zhang Level 3). This is the source's own
label; the mapping to the atlas `ann_l3 == "HSC"` label is a separate, written decision (not made
here)."*

## What the rule requires

`config/decision_contract.yaml` → `hsc.production`:

- sources `[pediatric_atlas, gse245108]`, `floor_per_source: 5`
- **both** sources must be `negative_adequate` for `cleared`; a positive in **either** flags
- every other combination is `insufficient_evidence`

The pilot ran `hsc.pilot` — one source, floor 9, every decision `cleared_provisional`. That was
the approved staged bound (`staged_accept_9_then_per_source`), not a defect.

## The mapping

| | pediatric atlas | GSE245108 (Zhang et al.) |
|---|---|---|
| Label field | `ann_l3` | Level 3 cluster label |
| Labels taken as `marrow_HSC` | `HSC` | **`HSC-1` and `HSC-2`, unioned** |
| Qualified donors | 9 (HD1–HD9) | 8 (BF21, BF32, BM27, BM32, WF26, WF32, WM22, WM34) |
| Donor ages | 2.1 – 31.3 | 21 – 34 |
| HSC cells per donor | 124 – 837 | 290 – 1,454 |
| Assay | CITE-seq (RNA + ADT) | CITE-seq (RNA + ADT) |
| Enrichment | as recorded per donor/stratum | CD34, CD271, TNC libraries |

### Decision 1 — `HSC-1` ∪ `HSC-2` maps to `marrow_HSC`

Both are HSC clusters at Zhang Level 3, and no published criterion assigns one of them to a
non-HSC identity. Unioning them is the **inclusive** choice, and the direction of that choice is
what justifies it here: more cells in the compartment means more opportunity to detect a
transcript, which makes a **positive** (and therefore a `flagged` outcome) more likely, not less.
For a safety gate the inclusive reading is the conservative one. Splitting them and requiring both
sub-clusters to clear would be stricter still but has no stated basis, and sub-cluster identity is
not comparable across studies.

### Decision 2 — the atlas label is taken as-is

`ann_l3 == "HSC"` is a single label with no sub-split, already used for every pilot HSC decision
(`scripts/phase1b/atlas_counts_export.R`, `COMPARTMENTS$marrow_HSC <- "HSC"`). It is **not**
re-derived here. Re-deriving it would change the pilot's published evidence, which is not
permitted without a documented correction.

### Decision 3 — AML libraries excluded by name, before counting

Any library or per-cell UID containing `AML` is removed before any count or expression value is
taken. This covers the four AML h5 files and the three AML GSM groups. Recorded as a rule rather
than a list so it cannot silently miss a file added later.

### Decision 4 — pooled TNC libraries contribute no donor and no expression

`TNC-1-2-*` (WM22 + WF32) and `TNC-3-4-*` (BM32 + BF32) carry two donors per library with no
per-cell donor call. They are excluded entirely: they cannot be credited to a person, and a
donor-level detection fraction cannot be computed from them. Donor-assigned TNC libraries (the
four `uid_prefix` donors) are retained.

### Decision 5 — two donor assignments are inferred, and the rule survives without them

`WM22` and `WF32` are assigned by GSM order alone (`inferred_gsm_order`); the other six rest on
the GEO `adt:` field or the per-cell UID prefix. The WM22/WF32 sex-gene check passed. Even so,
**prespecified here**: if both inferred donors were discarded, 6 qualified donors remain, which
still satisfies `floor_per_source: 5`. The two-source rule is therefore not load-bearing on an
inference. This statement is fixed now so it cannot later be adjusted to whatever the donor count
turns out to need.

> **Correction, same day, before any expression was read.** As first written this decision was
> wrong on a fact that had not been checked: the 8-donor census comes from cell *metadata*, but
> only 8 of the series' h5 matrices had been staged on 2026-11-25, and they covered **6** donors
> — `BM27` and `WF26` had no matrix on disk. On that subset, discarding the two inferred donors
> leaves **4 < 5** and the robustness claim fails. Rather than weaken the claim to fit what
> happened to be downloaded, the two missing matrices were fetched
> (`GSE245108_BM27-CD34…h5`, `GSE245108_WF26-CD34…h5`, via
> `scripts/phase0b/fetch_geo.sh`, logged in `data/raw/GSE245108/ACCESS_LOG.txt`; all 15 staged
> files verify). All 8 donors now have expression available and Decision 5 holds as written. The
> correction is recorded rather than silently applied because the ordering guarantee — mapping
> fixed before expression seen — is the whole value of this document, and a reader must be able
> to see that the repair was a download and not a change of definition.

### Decision 6 — RNA carries the GSE245108 state for almost every gene

`hsc.source_state` evaluates RNA and qualified ADT within a source. GSE245108's 132-antibody
panel maps to 237 surfaceome genes but overlaps the 40 gate survivors at **one** gene, and that
antibody is unqualified (no passing positive control). So for essentially the whole candidate set
GSE245108 contributes an **RNA** state. An ADT negative never overrides an RNA positive, and any
discordance is reported rather than resolved.

### Decision 7 — one library per donor: the CD34-enriched library, uniformly

Each donor contributes **only its CD34-enriched library** (`CD34-1..4` for the four
`geo_adt_field`/`inferred_gsm_order` donors; `<DONOR>-CD34` for the four `uid_prefix` donors).
The rule is uniform across donors, so it is not driven by which files happen to be staged.

Why: CD34 enrichment targets the HSPC compartment and carries the large majority of each donor's
HSC cells (264–1,440 per donor, against `min_cells_per_person: 20`). The donors' CD271 and TNC
libraries add 4–39 HSC cells each — below the per-person floor on their own, and mixing
enrichment protocols inside one donor unit would make the unit's detection fraction a blend of
two capture chemistries. Pooled `TNC-1-2-*` / `TNC-3-4-*` are excluded already by Decision 4.

The cost is recorded: per-donor HSC counts here are therefore slightly lower than the
all-library census in `data/interim/phase0b/gse245108_hsc_by_donor.tsv` (e.g. BF21 441 rather
than 487). Every donor still clears the floor by more than tenfold, and a smaller denominator
makes a detection fraction *noisier*, not systematically lower, so this does not bias toward
clearance.

## Limitation to carry forward, stated before the analysis

**The second source does not replicate the pediatric age match — it adds donors, not pediatric
donors.** The atlas spans ages 2.1–31.3; every GSE245108 donor is 21–34. Satisfying
`floor_per_source: 5` in both sources therefore raises the **donor count** behind an HSC call and
improves protocol diversity, but the youngest-patient coverage still rests on the atlas alone. A
two-source `cleared` outcome must not be described as age-matched clearance.

The two sources are **independent** for this purpose: GSE245108 is not an input to the pediatric
atlas's integration (that non-independence concerns GSE253355, the DISCO BM atlas, GSE128639 and
GSE189161). Agreement between the atlas and GSE245108 on HSC expression is therefore genuine
corroboration, unlike atlas-vs-GSE253355 agreement on cell identity.

## What happens next, fixed in advance

1. Extract `marrow_HSC` per-donor RNA detection fractions from GSE245108 under the mapping above.
2. Compute the GSE245108 `source_state` per gene using the existing, unmodified contract logic.
3. Feed `src/scoring/hsc.py::production_decision()` — already written and tested — with both
   source states.
4. Report how the 40 move. **The possible outcomes are `flagged`, `insufficient_evidence`, or
   `cleared`; the set of 40 can only shrink or stay the same, never grow**, because the pilot
   already cleared them on the atlas and the production table never upgrades a non-clearing
   combination. No threshold is changed at any step.
