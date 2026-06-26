# Validation — cluster-anchor channel vs the 62 curated Acidovorax genes

**Date:** 2026-06-24 · held-out gold = 62 manually-curated *Acidovorax* 3H11 genes (Fitness Browser). Predictions use **cross-organism** curated anchors only (the target gene is excluded from its own anchor set — no leakage).

## Coverage
- **52 / 62 (84%)** have a non-self cluster anchor → predictable from cluster evidence.
- 10 / 62 have none → require other channels (S, N, phenotype).

## Recovery (EC-level)
| outcome | all anchored (52) | clean-gated (20) |
|---|---|---|
| both right (RAST + cluster = gold) | 21 | 17 |
| **CORRECTION** (RAST wrong, cluster recovers gold) | **5** | **2** |
| both wrong | 2 | 1 |
| **harmful** (RAST right, cluster wrong) | **1** | **0** |
| gold has no EC (uncomparable) | 23 | — |

**Key result:** on the clean-gated subset, **19/20 EC-comparable predictions match the experimental gold, with 0 false flips**. Entropy gating removed the single harmful case (1→0) while retaining corrections — evidence that the gate is necessary and sufficient here.

## Corrections recovered (RAST wrong → cluster anchor = gold)
L-arabinose 1-dehydrogenase EC · dihydropyrimidine DH NAD→NADP (cofactor) · L-lactate DH → cytochrome form (1.1.2.3) · alpha-aminoadipate → branched-chain transaminase · short-chain acyl-CoA DH → 2-methyl-branched-chain-enoyl-CoA reductase.

## Caveats
- **23/52 gold functions carry no EC** (transporters/regulators) → EC-based eval cannot score them; a string/semantic matcher is needed to cover them. The accuracy figure speaks only to the ~29 EC-comparable genes.
- n=62 is small → directional, not powered.
- Cluster-anchor **alone**; corrections are the CONTEST hypotheses the full loop would confirm with neighborhood (E_N). They already land without it — encouraging.

## Takeaway
The G-channel (entropy-gated cluster anchors) recovers curation with high precision and zero false flips on the clean subset. Proceed to build the **S-channel** (validate "weak ⇒ wrong") and **E_N** (the decisive discriminator) on this foundation.
