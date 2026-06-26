# Sequence-channel fusion — independent contradiction of RAST

**Date:** 2026-06-24 · artifact: `data/processed/sequence_evidence/target_contest_evidence.parquet`
(per-protein multi-channel contest table). First fused output of P1.

## Independent contradiction of the RAST call
| | n |
|---|---|
| KOFAM contradicts (DISAGREE) | 77 (69 on a strong RAST hit) |
| cluster contradicts (CONTEST) | 80 |
| **both contradict (intersection)** | **10** |
| &nbsp;&nbsp;T1 — both + **agree on the alternative EC** | **5** |
| &nbsp;&nbsp;T2 — both, but **different** alternatives | 5 |
| T3 — single channel only | 137 |

## T1 — actionable reannotation queue (dual-channel convergence on the same EC)
- **Uricase (1.7.3.3) → allantoinase (3.5.2.5)** — classic purine-degradation confusion.
- **D-amino acid DH (1.4.99.6) → glycine dehydrogenase (deaminating)** — 3 paralog copies.
- **Acetyl-CoA hydrolase (3.1.2.1) → succinyl-CoA:acetate CoA-transferase**.

## T2 — reaction-fluidity / superfamily-ambiguity frontier (do NOT collapse to one F)
GST-superfamily (maleylpyruvate isomerase / maleylacetoacetate isomerase / GST),
crotonase-superfamily (enoyl-CoA hydratase → dienoyl-CoA isomerase *vs* epoxyphenylacetyl-CoA
isomerase), ACAD substrate variants. Family agreed, specific reaction genuinely ambiguous —
the `P(R|E)` case; represent as a distribution, flag for context evidence (E_N / phenotype / GSM).

## Cross-channel agreement vs curation (a fallible channel, small n)
- cluster-CONTEST ∩ curated: 5/9 EC-comparable are RAST-wrong-by-curation (~56%).
- intersection ∩ curated: only 1 gene → too small to validate; T1 rests on mechanism +
  dual-channel convergence, not the 62-gene check.

## Read
- The high-confidence **intersection is small** (the channels cover different proteins; both sparse)
  — which is the *purpose* of fusion: concentrate confidence.
- **Union (~147)** = review queue · **intersection (10)** = high-confidence core ·
  **T1 (5)** = do-now hypotheses · **T2 (5)** = flagged ambiguous.
- Weighting must stay correlation-aware: KOFAM is correlated with RAST, so a KOFAM+cluster
  agreement is stronger than a KOFAM-alone signal precisely because the cluster channel is the
  independent (curation-injecting) one.

## Next
- Bring in **E_N (neighborhood)** — the decisive context that can promote T1 to a flip and
  disambiguate T2; then phenotype/GSM.
