# Does a usable pediatric growing-bone reference exist? — scoping result

**Written 2026-12-02. Metadata only: no dataset was downloaded, ingested or analysed.** This
answers the prior question behind production priority 1 — whether the reference that would close
the bone-liability gap at the site of origin exists in public data at all.

## The screen, applied in this order

Pediatric *age* is a donor attribute; growth-plate *coverage* is a sampling attribute, and the
two come apart. The pediatric marrow atlas this project already uses is age-matched and still
does not cover the site of origin. So anatomy is screened first and donor count last:

1. **Anatomical site sampled** — metaphysis or physis, or only diaphysis, epiphysis, marrow
   aspirate or articular surface?
2. **Cell populations recovered** — growth-plate chondrocytes and metaphyseal osteoblasts present
   and annotated, at counts that can carry a detection-fraction denominator?
3. **Skeletal maturity** — open physis at collection. Osteosarcoma arises at the metaphysis during
   the pubertal growth spurt, so *fetal* is a developmental-stage mismatch, not a near miss.
4. Only then: donor count, protocol compatibility, licence and access.

Searched: GEO DataSets for human series matching growth plate / epiphyseal / metaphysis /
physeal. 44 candidate series; the six most promising were screened in detail.

## Result: qualified yes — candidates exist, none fully satisfies the screen

| Series | n | (1) Anatomy | (2) Populations | (3) Maturity | Verdict |
|---|---|---|---|---|---|
| **GSE288028** | 14 | ✅ human growth plate | ⚠️ cartilage subtypes only; no metaphyseal osteoblast census | ✅ **pubertal** | **Best anatomical + maturity match.** ~4 uncultured human donors; series also contains mouse and GH-stimulated cultured samples |
| **GSE246390** | 19 | ✅ growth-plate biopsies | ❌ **bulk RNA-seq**, no cell types | ✅ children undergoing epiphysiodesis | **Complementary.** Cannot serve the cell-type half, but could serve the **organ-level bulk half for bone, which GTEx lacks entirely** |
| GSE234040 | 39 | ✅ includes growth plate | ⚠️ **prospectively sorted** hSSCs (PDPN+CD73+CD164+), not a tissue census | mixed fetal + 27–77 yo | Strong for skeletal stem-cell diversity; sorting means it is not a population census |
| GSE317069 | 47 | ⚠️ a `Metaphysis` scRNA-seq sample exists but **taxon unresolved** (series is mouse + human; naming suggests the metaphysis samples are mouse) | — | human samples are adult femoral head/neck | Human part repeats the adult-OA comparator problem. Carries **ALPL-high/low/negative sorted human cells**, directly relevant to the ALPL benchmark |
| GSE267139 | 25 | ✅ E59 fetal distal femur growth plate | ⚠️ mostly hPSC-derived in vitro | ❌ **fetal (~8 wk)** | Stage mismatch; 1 donor for the primary tissue |
| GSE209948 | 5 | ✅ growth-plate cartilage around knee | ⚠️ joint-development focus | ❌ fetal 9–18 wk | Stage mismatch |

## What this means for the production plan

**The gap is narrower than "no such data exists", and wider than "the reference is available".**

- **Criterion 3 is satisfiable.** GSE288028 and GSE246390 both sample *pubertal / open-physis*
  human growth plate. That is the first public evidence this project has that the site-of-origin
  age window is addressable at all, and it is the single most important output of this search.
- **Criterion 2 is the binding constraint.** No dataset found gives a whole-tissue single-cell
  census of the growing metaphysis carrying **both** growth-plate chondrocytes **and** metaphyseal
  osteoblasts, annotated, at donor counts comparable to the production floor of five per source.
  GSE288028 is cartilage-focused; GSE234040 is sorted; GSE246390 is bulk.
- **Two of them are complementary rather than competing.** The project's Tier A design requires an
  organ-level bulk half *and* a cell-type half, and records bone's bulk half as `absent` because
  GTEx has no bone tissue. GSE246390 is bulk growth-plate from children — it could fill that
  recorded gap even though it cannot fill the cell-type half. GSE288028 addresses the cell-type
  half for the cartilage compartment.
- **Donor counts are small.** ~4 human donors each for the two best candidates, against nine in
  the existing pediatric atlas. A reference that cannot clear a donor floor produces
  `insufficient_evidence`, not clearance — which is the correct behaviour, but it means acquiring
  these would make bone liability *assessable in part*, not *cleared*.

## Recommendation

Acquire **GSE288028** (cell-type half, cartilage compartment, pubertal) and **GSE246390**
(organ-level bulk half for bone, pubertal) as a **pair**, on the strength of criterion 3, and
record explicitly that neither supplies a metaphyseal osteoblast census. Do **not** describe the
bone gap as closed on their basis: it would move from *"bone, but not the site of origin"* to
*"the site of origin, but only its cartilage compartment, in about four donors."* That is real
progress and it is not clearance.

**Do not** acquire any of these for the *localization* estimand. An external healthy reference
cannot establish which cells in a tumour biopsy are non-malignant — resembling healthy
mesenchymal tissue is not evidence of being non-malignant, because osteosarcoma cells are
themselves mesenchymal.

## Caveats on this document

Every row above rests on **GEO series-level metadata**: title, summary, sample titles, sample
count and taxon. Sample-level anatomy, per-donor cell counts, annotation quality, licence terms
and whether a given population is actually recoverable after dissociation are **not** verified
and cannot be from metadata. Criterion 2 in particular is judged from sample titles and summary
text, which is weak evidence; confirming it requires reading each paper and, for the single-cell
sets, the deposited annotations. GSE317069's metaphysis taxon is unresolved and is recorded as
such rather than assumed. Treat this as a triage that narrows 44 series to 2, not as a
qualification decision.
