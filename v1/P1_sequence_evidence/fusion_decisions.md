# Fusion — correlation-aware weighted decision over all channels

**Date:** 2026-06-24 · `P1_sequence_evidence/fusion.py` → `sequence_evidence/contest_decisions.parquet`
(per target protein: decision, tier, contradiction, support, per-channel genuine flags, suggested_alt).

## Uniform name-divergence guard (a)
Applied to **cluster, neighbour, and KOFAM** alike: an EC/label disagreement counts only if
the function **names also diverge** (token Jaccard < 0.34). EC mismatch alone overcounts ~2×
(RAST theSeed vs KEGG EC version/granularity).

## Correlation-aware weights (b)
| channel | role | weight |
|---|---|---|
| S (RAST strength) | confidence axis (modulator, not a vote) | — |
| **G cluster (curation)** | independent corrector | **1.0** |
| **N neighbour** | independent of sequence | **1.0** |
| KOFAM | CORRELATED with RAST (HMM) | **0.5** |
| T role-trust | prior only | 0.5 |
| N conformity-Low | weak anomaly | 0.5 |

`contradiction = Σwₖ·[genuine contradiction]`. KOFAM alone (0.5) < `TAU_CONTEST`=1.0 → cannot
flip a call; an independent channel (cluster or neighbour) can.

## Decision classes
- **NOVEL** — F0 uninformative + admissible (low-entropy) cluster anchor → propose anchor.
- **CONTEST** — `contradiction ≥ 1.0`. Tiers: `multi_agree` (≥2 independent channels agree on
  the alternative) · `multi_split` (≥2, different alternatives = reaction-fluidity) · `single`.
- **CONFIRM** — positive corroboration (`support ≥ 1.0`), no genuine contradiction.
- **WEAK** — little evidence either way (silent KOFAM / no anchor / weak-unsupported S) → review / OOD.

## Result (4,964 proteins)
| decision | n |
|---|---|
| WEAK | 2,413 (49%) |
| CONFIRM | 1,974 (40%) |
| CONTEST | 575 (single 565 · multi_split 7 · **multi_agree 3**) |
| NOVEL | 2 |

multi_agree: Uricase→allantoinase (3.5.2.5) · Acetyl-CoA hydrolase→succinyl-CoA:acetate
transferase (2.8.3.18) · phenylacetaldehyde DH→aldehyde DH (1.2.1.3).

## Validation vs 62 curated genes (agreement with a fallible channel; EC-comparable n=32)
| decision | RAST_right | RAST_wrong |
|---|---|---|
| CONFIRM | 20 | 5 |
| CONTEST | 0 | 3 |
| WEAK | 3 | 1 |

- **CONTEST 3/3 agree-with-curation as RAST-wrong** (precision; small n).
- **CONFIRM 20/25 = 80%** agree-as-RAST-right.
- **5 CONFIRM-but-curation-wrong = honest misses**: all independent channels silent or sharing
  RAST's error → nothing contested. High precision, modest recall — the right tradeoff for a
  reannotation queue, and the recall gap is the case for adding independent phenotype/GSM evidence.

## Notes
- WEAK is large (49%) because ~46% of proteins are KOFAM-silent and ~52% neighbour-unscored —
  thin-evidence proteins correctly land in WEAK, not forced into CONFIRM/CONTEST.
- Weights/thresholds are tunable constants at the top of `fusion.py`.
