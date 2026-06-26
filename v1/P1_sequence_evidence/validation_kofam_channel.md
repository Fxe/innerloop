# KOFAM channel — a *correlated* second opinion (concordance, not correction)

**Date:** 2026-06-24 · KO→EC via KEGG 109.1 (`kegg/ko2ec.parquet`). Artifact:
`data/processed/sequence_evidence/target_kofam_channel.parquet`.

## Cross-method picture (4,964 target proteins)
| status | n |
|---|---|
| KOFAM_SILENT (no KO) | 2,292 (46%) |
| KOFAM_NOEC (KO, non-enzyme) | 1,358 |
| AGREE (share ≥1 EC) | 757 |
| RAST_NOEC | 421 |
| DISAGREE (both EC, disjoint) | 77 |
| AGREE_LENIENT (3-level EC) | 59 |

EC-comparable (both have EC): **893 → 91% agree (816)**, 77 disagree.
**DISAGREE + strong RAST hit (q≥0.5) = 69** → the sequence-side "confidently wrong" queue.

## Validation on the 62 curated genes (cross-channel agreement, not truth)
EC-comparable curated genes: 32.
| vs gold | n |
|---|---|
| both RAST + KOFAM match | 16 |
| RAST only | 7 |
| **KOFAM only (corrects RAST)** | **1** (L-lactate DH → cytochrome form) |
| neither | 8 |

## Conclusion — KOFAM is correlated with RAST, so weight it accordingly
RAST and KOFAM are **both HMM/profile sequence methods**; they agree 91%, *including on
shared errors* (the 8 "neither" = correlated failures). KOFAM independently corrected only
**1** gene vs **5** for the cluster channel — because the cluster channel injects the
**experimental curation** (independent of sequence profiles), while KOFAM does not.

This is `project.tex` §Correlated Evidence Sources: do **not** double-count two HMM methods.
Role of KOFAM:
- **Concordance → confidence:** RAST∩KOFAM agreement corroborates (16 curated = RAST+KOFAM+curation
  triple agreement), but **down-weighted** (partly redundant with RAST).
- **Disagreement → flag:** the 77 (69 strong) disagreements are genuine uncertainty markers.
- **Smaller reliability weight `w_k` than G** (cluster-homology-to-curation is the more
  independent discriminator).

## Next
- Overlap the 69 KOFAM "confidently-wrong" candidates with the 29 cluster CONTEST seeds —
  proteins flagged by **both** independent-ish routes are the strongest reannotation hypotheses.
- Triage the 8 "neither" (correlated error | gold wrong | promiscuity/context).
