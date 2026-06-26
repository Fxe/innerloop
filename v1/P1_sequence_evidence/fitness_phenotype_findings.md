# RB-TnSeq fitness as a direct functional channel — and the substrate resolver

**Date:** 2026-06-25 · `fitness_phenotype.py` → `sequence_evidence/target_fitness_phenotype.parquet`.
Source: `data/fitness_browser/fit_logratios_good.tsv` (3,935 genes × 145 used conditions; gene
fitness = normalized log2 ratio, negative ⇒ gene required for that condition).

## Specific-phenotype extractor
Per gene a condition is a **specific phenotype** if `|fit| > 1` and `|fit| > p95(|fit|)+0.5`
(Fitness Browser rule minus the unavailable t-statistic). Negative = the gene is **required**
for that condition (its substrate / pathway input).
- **1,621 / 3,935 genes (41%)** have ≥1 specific phenotype.
- `fit_quality.tsv` is per-experiment QC only; `u=TRUE` (145/189) defines the used experiments,
  which `fit_logratios_good` already contains. Ignore the QC jargon.

## Result 1 — near-perfect functional readout for catabolic genes (curated validation)
For genes whose substrate is a tested growth condition, the required condition *is* the function.
Of 61 curated genes, 60 have a phenotype and the condition matches the curated substrate:
aromatic AT → Phe/Tyr; lactate DH → L-Lactate (−5.8); glucose/fructose/gluconate/glycerol
transporters → their sugar; arginase → L-Arg; serine ammonia-lyase → L-Ser; histidine-degradation
enzymes → L-His; arabinose/galactose enzymes → L-Ara/D-Gal; etc. **The fitness condition is a
direct, annotation-independent functional assay.**

## Result 2 — fitness resolves the substrate homology cannot
The substrate-ambiguity CONTEST cases (candidates share a 3-level EC class; homology/InterPro
cannot pick the substrate): **39/145 (27%)** have a fitness phenotype → resolvable. The two
aminotransferase cases resolve correctly:
- **Ac3H11_1358** (alpha-aminoadipate AT vs 2.6.1.42/2.6.1.57) → required for **L-Ile/L-Leu** ⇒ BCAA, **2.6.1.42**.
- **Ac3H11_1015** (aromatic AT case) → required for **L-Phe/L-Tyr** ⇒ aromatic, **2.6.1.57**.

This is the channel the `substrate_ambiguity` collapse defers to: homology gives the reaction
class, fitness picks the substrate.

## Caveats
- Fitness speaks only when the substrate/pathway is a tested condition (catabolism of amino
  acids / sugars / a stress). Biosynthetic, central-metabolism, and house-keeping genes show no
  specific phenotype — fitness is silent for them (the 73% of substrate-ambiguity cases without a
  phenotype).
- The signal is sometimes **pathway-level**, not substrate-level: downstream enzymes of a
  degradation pathway show the pathway's input condition (e.g. maleylacetoacetate isomerase →
  Phe/Tyr because it is in tyrosine degradation), which implies but does not equal its substrate.
- The condition→substrate link is currently read qualitatively; automating it needs a
  compound→EC/substrate map (or cofitness clustering for pathway assignment).
- **Leakage note:** the curators' reannotations and the GSM `flagged_gene_media` both derive from
  this same experiment. Fitness is the ground experiment; curation and our channel are two
  interpretations of it — agreement is meaningful but not independent of the experiment.

## Implication
RB-TnSeq fitness should be the **primary phenotype channel** (41% coverage, direct), demoting the
GSM-mediated `flagged_gene_media` (10 genes) to a secondary metabolic-consistency signal. For
catabolic genes it is close to ground truth; combined with the EC-prefix collapse it closes the
`P(R|E)` substrate question for the tractable (condition-linked) cases.

## Compound → substrate map + resolver (`fitness_substrate_resolver.py`)
Built `data/processed/fitness/condition_compounds.tsv` (condition → canonical substrate token,
with a class lexicon: "branched-chain"→{Leu,Ile,Val}, "aromatic"→{Phe,Tyr,Trp}, …) and
`sequence_evidence/substrate_resolution.parquet`. A candidate function is *resolved* when its
substrate tokens intersect the gene's required (negative-fitness) compounds.

**Map validation (curated):** the fitness compound matches the curated function's substrate in
**39/46 (85%)** of scorable curated genes. The 7 "misses" are all **pathway-level, not errors** —
fitness names the pathway's input metabolite while the enzyme acts downstream (2-methylisocitrate
dehydratase→propionate cycle; N-formylglutamate deformylase→histidine degradation; acetoacetate-CoA
ligase→leucine degradation; maleylacetoacetate isomerase→tyrosine degradation).

**Resolution of substrate_ambiguity CONTEST:** auto-resolves the clean direct-catabolic case
(Ac3H11_1358 → Leu/Ile → BCAA transaminase **2.6.1.42**, matching curation), but recall is low
(1/145): most substrate-ambiguity genes are not direct catabolism (no growth phenotype), and
name-matching is brittle.

## Next
- **EC/KO → substrate KB** (KEGG reactions) to replace name-matching → big recall gain.
- **Pathway membership** (KEGG modules or **cofitness** clustering) so downstream enzymes inherit
  their pathway's compound (turns the pathway-level signal into a substrate call).
- Wire fitness in as the substrate-resolver for `substrate_ambiguity` beliefs (primary phenotype channel).
