# S-channel — strength is orthogonal to correctness (as expected, by design)

**Date:** 2026-06-24 (revised). gold = 62 curated *Acidovorax* 3H11 genes.

## What the S-channel is
The quantile of `weighted_hit_count` within F0's global GTDB distribution measures
**how typical g is of the function RAST assigned it** — a strong vs weak RAST hit.
This is a **confidence/typicality** signal, **not** a correctness signal. RAST can
hit a *wrong* function *strongly* when it propagates an outdated / mis-mapped
annotation — so strength ⊥ correctness by construction.

## The "weak ⇒ wrong" test was the wrong question
| group | n | median quantile | mean |
|---|---|---|---|
| RAST right (EC matches gold) | 23 | 0.698 | 0.603 |
| RAST wrong (EC ≠ gold) | 7 | 0.751 | 0.682 |

**AUC(low-quantile ⇒ wrong) = 0.40.** This is the **expected** result: strength does
not predict correctness. The wrong calls include high-strength hits — *Aspartate
aminotransferase* q=0.92, *short-chain acyl-CoA DH* q=0.99 — i.e. **confidently wrong**
(propagated outdated annotation). The channel is reporting hit strength faithfully;
catching the error is the job of an *independent* channel, not of S.

## Correct role of S in the contest — the confidence axis
S is the `P(seq supports F0)` term: the strength of the existing annotation that
counter-evidence must overcome. Decision = **S-strength × independent contradiction**:

| | indep. channel agrees (G/N/KOFAM) | indep. channel contradicts |
|---|---|---|
| **strong S** | CONFIRM | **CONTEST — "confidently wrong"** (outdated propagation; highest value, needs strong counter-evidence) |
| **weak S** | retain, low confidence | **CONTEST — easy** (fragile annotation, low bar) + review priority |

S alone predicts nothing; crossed with an independent channel it defines the classes.
The strong-S + contradicted cell — only visible *because* S reports strength faithfully —
is exactly the propagated-outdated-annotation discovery we care about.

## Decisions (revised)
- **Keep S as the annotation-confidence axis** of the contest (the F0 likelihood / strength
  term + a review-priority signal). Do **not** treat it as a standalone error flag.
- Independent opinions come from **G (clusters)**, **KOFAM (cross-method)**, **N (neighborhood)** —
  these supply correctness evidence; S supplies confidence/strength.
- KOFAM = an independent second opinion on the function (not a "weakness detector").

## Artifact
`data/processed/sequence_evidence/target_sequence_strength.parquet` — per target protein:
`feature_id, protein_h, rast, w0, global_n, quantile, supported, weak`.
