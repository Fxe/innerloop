# EC-prefix collapse + InterPro specificity — reorganizing the CONTEST queue

**Date:** 2026-06-25 · `interpro_ec_collapse.py` → `sequence_evidence/contest_collapse.parquet`.
Prototype for capturing promiscuity / substrate-ambiguity scenarios (motivated by the
`Ac3H11_1358` aminotransferase case study).

## Two complementary signals
1. **EC-prefix collapse.** For each protein, take all candidate ECs in play (RAST F0 ∪ KOFAM ∪
   cluster anchors ∪ neighbour alt) and their 3-level classes. One class ⇒ `substrate_ambiguity`
   (reaction class agreed, substrate uncertain); ≥2 classes ⇒ `reaction_class_conflict` (a real
   cross-class reannotation); no EC ⇒ `no_ec`.
2. **InterPro specificity** (from `protein_ipr_map.repr_source`). Function-specific signature
   (NCBIfam/HAMAP/PIRSF) ⇒ substrate-level evidence; generic family (Pfam) ⇒ reaction-class only +
   **promiscuity flag**. `promiscuity_prone = generic ∧ family_ec_mult ≥ 3` (distinct ECs the
   InterPro family carries across the corpus).

## Result — the 581 CONTEST queue
| collapse | n |
|---|---|
| `reaction_class_conflict` (genuine reannotation) | **66** |
| `substrate_ambiguity` (collapse → defer substrate to phenotype) | **145** |
| `no_ec` (transporters/regulators → need string match) | 370 |

Of the **211 EC-comparable** contests, **69% are substrate-ambiguity** — the genuine cross-class
reannotation queue is really **~66**, not 581.

By tier: `multi_agree` 2 reaction-conflict + 1 substrate; `multi_split` 7 + 4; `single` 57 + 140 + 370.

## InterPro corroboration
CONTEST proteins: 289 generic · 121 specific · 171 no-IPR. **70 promiscuity-prone**; **37 are both
substrate-ambiguity and promiscuity-prone** (the two independent signals agree).

## Curated validation
The curated CONTEST genes land correctly: the aminotransferase / dehydrogenase substrate-variant
cases (Ac3H11_1358 *alpha-aminoadipate→BCAA/aromatic*; *Asp-AT→aromatic*; *NAD→NADP dihydropyrimidine
DH*) are all tagged `substrate_ambiguity` + `generic` InterPro family. The genuine reannotations
(Uricase→allantoinase, Acetyl-CoA hydrolase→CoA-transferase) are `reaction_class_conflict`.

## What this enables (the "collapse")
- **Re-tier CONTEST**: `reaction_class_conflict` = act on it (reannotation hypothesis);
  `substrate_ambiguity` = collapse the belief to the **reaction class** (high confidence at EC-3),
  hold the **substrate** at high uncertainty, defer to phenotype/structure. This is the `P(R|E)`
  representation: predict the reaction class, not a fabricated single substrate.
- **InterPro channel**: specific signatures resolve canonical genes (e.g. NCBIfam "BCAA AT I" →
  Ac3H11_3369); generic-only + high family-EC-multiplicity flags the divergent ones for phenotype.

## Next
- Add `collapse` as a CONTEST sub-tier in `fusion.py`; emit `substrate_ambiguity` beliefs collapsed
  to the EC-3 reaction class with a substrate distribution.
- Promote InterPro to a first-class channel (specific = vote, generic = reaction-class + flag).
- Build the `family_ec_mult` table as a reusable promiscuity-prone-family reference.
