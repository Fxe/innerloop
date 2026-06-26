# Phenotype / GSM channel — independent recall for reannotation

**Date:** 2026-06-24 · source: `data/processed/metabolic_modeling/` (genome-scale model workup
for the target). Channel: `sequence_evidence/target_phenotype_channel.parquet`.

## Signal
The GSM workup scores, per gene×media (carbon source), which annotation **sources** make the
model reproduce the observed gene-essentiality phenotype (`flagged_gene_media.tsv`). Aggregated
per gene: `pheno_rast_wrong` = RAST is phenotype-wrong in ≥1 media and not net-right; the
right-when-RAST-wrong sources are the suggested fix. **Independent of sequence/cluster/neighbour
/KOFAM** — it tests whether the annotation's *reactions* match observed growth.

## Result
- 135 genes flagged (sources split); **10 genes RAST-phenotype-WRONG**.
- Examples: Valine-pyruvate→Aspartate aminotransferase · Phosphonate→Phosphate transporter PhnC ·
  Succinate-semialdehyde DH→Aldehyde DH B (1.2.1.16→1.2.1.22) · 2-carboxylate deaminase→DHDPS ·
  oxygen-independent coproporphyrinogen oxidase.
- **Orthogonal recall: 6 of the 10 were NOT contested by the sequence fusion** (5 CONFIRM, 1 WEAK)
  — errors the sequence channels missed (silent or shared RAST's bias). Adding the phenotype term
  moved these **6 genes → CONTEST** (575→581).

## Why this matters
The multi-channel thesis, demonstrated: independent evidence types catch different errors. The
phenotype channel directly attacks the recall gap identified in `fusion_decisions.md` (CONFIRM
misses where all sequence channels were silent/shared the error).

## Caveats (model-mediated signal — weight conservatively)
- "wrong×68" = one reaction touching 68 media, **not** 68 independent errors → use **one boolean
  vote per gene** (done; `W_PHENO=1.0`), never weighted by media count.
- "right/wrong" can reflect gapfill / model-topology artifacts, not only function errors. The
  suggested alternative is sometimes just "this source's model fit" with no clean function string.
- Coverage is inherently sparse — only metabolic genes touched by the carbon-source media panel.

## Future (the `P(R|E)` direction)
`metabolic_modeling/` also has: two models (template / all-reactions), `growth_table.json`,
`source_category_summary.csv` (per-source reaction precision/recall), `annotation_reactions_dump.tsv`
(gene→source→reaction GPR), `cherrypick_conflicts.tsv` (73k gene×media source verdicts). These feed
the reaction-level `P(R|E)` iteration and growth-vs-observed validation.
