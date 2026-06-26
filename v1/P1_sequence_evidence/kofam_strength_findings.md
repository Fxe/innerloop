# KOFAM strength channel + the EC-disagreement-overcounting finding

**Date:** 2026-06-24 · artifacts: `sequence_evidence/target_kofam_strength.parquet`;
`target_contest_full.parquet` augmented with `rast_q`, `kofam_quantile`, `name_sim`,
`same_function_spurious`.

## KOFAM strength (confidence axis, analog of S)
Quantile of `full_sequence_score` within each KO's GTDB distribution
(`annotation/kofam/<KO>.parquet`, all 1,936 KOs loaded). 2,672 called proteins, all
supported (N≥30). Like S, it is **confidence, not correctness** (orthogonal by design).
p10/p50/p90 = 0.17 / 0.61 / 0.93.

## Key finding — EC-disagreement OVERCOUNTS functional conflicts ~2×
Crossing RAST-S × KOFAM-strength on the 77 DISAGREE proteins put 47 in the
"strong-RAST × strong-KOFAM" cell — but inspection showed most are the **same protein with
different EC strings** (RAST theseed ECs vs KEGG ECs differ in version/granularity): FtsI=FtsI,
RuvB=RuvB, DNA topoisomerase III = topoisomerase III, DnaB = replicative DNA helicase,
RNase T1 = RNase T1. These are not disagreements.

Adding a **function-name similarity filter** (token Jaccard ≥ 0.34 ⇒ "same function, spurious
EC mismatch"):
| | DISAGREE | strong×strong |
|---|---|---|
| total | 77 | 47 |
| **spurious** (same function) | **48** | 30 |
| **genuine** (names differ) | **29** | 17 |

**Lesson (applies to every EC-based channel comparison):** an EC mismatch is *necessary but
not sufficient* for a real conflict — require functional-name divergence too. Our earlier
"69 confidently-wrong KOFAM queue" was ~2× inflated by EC-string artifacts.

## Genuine strong×strong conflicts (real functional disagreement)
GST → GSH-dependent disulfide-bond oxidoreductase · metal-transporting ATPase specificity
(Pb/Cd/Zn/Hg vs Cu vs Zn/Cd) · Acetyl-CoA hydrolase → succinyl-CoA:acetate CoA-transferase ·
NADH dehydrogenase → NADH:quinone reductase (NDH-1/NDH-2) · D-amino-acid oxidase →
D-hydroxyproline DH · long-chain acyl-CoA DH → methylsulfanyl-propanoyl-CoA DH.
(Filter is approximate — a few borderline same-enzyme pairs, e.g. RNase T1, remain.)

## Follow-ups
- Refine `kofam_contradicts` in the fusion to **genuine** disagreements only
  (`status==DISAGREE & ~same_function_spurious`); re-tally the cluster∩KOFAM∩neighbour intersection.
- Apply the same name-divergence guard to cluster-anchor and neighbour alternatives.
