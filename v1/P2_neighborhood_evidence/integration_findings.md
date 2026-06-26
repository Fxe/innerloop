# P2 — Neighbourhood integration (N-channel v0) into the contest

**Date:** 2026-06-24 · artifact: `data/processed/sequence_evidence/target_contest_full.parquet`
(all channels: S, G/cluster, KOFAM, T, N). Source: `acidovorax_3H11.neighborhood.tsv` (hard-label v0).

## Neighbourhood channel (independent of the target's own sequence)
Reads only neighbours' functions → two signals:
- `n_better_alt` (better_alt=YES): imputes a different function — **559**
- `n_conformity_low` (label=Low): existing annotation anomalous in context — **132**
- contradicts RAST (either): **600**

## Independent contradiction of RAST over {cluster, KOFAM, neighbour}
| channels contradicting | proteins |
|---|---|
| 0 | 4,271 |
| 1 | 717 |
| **≥2** | **20** |
| all three | 0 |
pairwise: cluster∩KOFAM 10 · cluster∩neighbour 6 · KOFAM∩neighbour 4.

Neighbourhood broadens the high-confidence set 10→20 but adds no triple-confirmed case
(channels are sparse / cover different proteins: neighbour silent ~52%, cluster needs an
anchor, KOFAM needs an EC).

## Strong vs ambiguous
- **Strong** (independent channels agree on the *replacement*): D-amino-acid DH → glycine DH
  (deaminating, 3 copies), Uricase → allantoinase, Acetyl-CoA hydrolase → succinyl-CoA:acetate
  transferase.
- **Ambiguous / reaction-fluidity (T2)**: GST-superfamily, crotonase-superfamily, acyl-CoA
  ligase/dehydrogenase substrate variants — the hard-label neighbourhood often imputes a third,
  different alternative. The soft-count refactor (see `REFACTOR_PLAN.md`) should sharpen these.

## Validation vs curated genes (agreement with a fallible channel; small n)
- any-1-channel: 9 EC-comparable, 5 agree-with-curation (~0.56)
- ≥2-channel: 1 EC-comparable, 1 agree (underpowered)
Frame as cross-channel agreement, not precision-vs-truth.

## Status
N-channel **v0 integrated**. Refactor (soft counts, calibrated `P(F|context)`, loop coupling)
deferred per `REFACTOR_PLAN.md`. Next decisive evidence: phenotype / GSM (P5).
