# Inner Loop v1 — Results Report

**Date:** 2026-06-24
**Target:** *Acidovorax* sp. GW101-3H11 (LBNL Fitness Browser strain) — 4,964 proteins.
**Reference evidence:** 180-genome Acidovorax corpus · GTDB (~250M proteins) · KEGG 109.1 ·
manual curation (62 curated genes) · genome-scale model + growth phenotypes.
**Scope:** single computational loop, `P(F | g, E)`. No outer loop / AI-ALE.

---

## 1. Executive summary

v1 reannotates a target genome by treating every annotation source as **fallible evidence**
and running a per-protein **hypothesis contest** across five independent-ish channels. No
source — including the manual curation — is treated as ground truth; the output is a
self-consistent consensus with provenance.

The central, empirically-demonstrated result: **different evidence types catch different
errors.** Sequence-profile channels (RAST strength, KOFAM) share biases; cluster-homology
injects curation; neighbourhood is sequence-blind; phenotype is grounded in growth. Fusing
them with **correlation-aware weights** yields a high-precision reannotation queue, and the
phenotype channel demonstrably recovers errors the sequence channels miss.

Headline validation (62 curated genes, EC-comparable, cross-channel agreement — not truth):
- **CONTEST 3/3** agree-with-curation as RAST-wrong (precision).
- **CONFIRM 20/25 (80%)** agree-with-curation as RAST-right.
- **Phenotype channel adds 6 reannotation candidates** that the sequence fusion did not contest.

---

## 2. Method — evidence contest

For each target protein with RAST call `F0`, candidates = `{F0} ∪ {KOFAM EC, cluster anchor,
neighbour imputation, trust alternative}`. Each channel casts a **genuine contradiction** vote
(EC mismatch **and** function-name divergence), combined as a weighted score:

```
contradiction = Σ wₖ · [genuine contradiction of F0]
```

| channel | basis | independence | weight |
|---|---|---|---|
| **S** RAST strength | quantile in GTDB score dist | confidence axis (modulator) | — |
| **G** cluster anchor | homology to curated reannotations | independent (injects curation) | 1.0 |
| **N** neighbourhood | neighbours' functions | independent of sequence | 1.0 |
| **P** phenotype/GSM | model vs observed growth | independent, experimental | 1.0 |
| **KOFAM** | HMM profile EC | CORRELATED with RAST | 0.5 |
| **T** role-trust | curation confusion table | prior only | 0.5 |

`TAU_CONTEST = 1.0` → KOFAM/trust alone cannot flip a call; an independent channel must.

**Decision classes:** CONFIRM · WEAK · CONTEST (multi_agree / multi_split / single) · NOVEL.

---

## 3. Channels — what each contributes

### S — sequence strength (confidence, not correctness)
Quantile of RAST `weighted_hit_count` within its role's GTDB distribution. **Validated as the
confidence axis, orthogonal to correctness** (AUC 0.40 vs gold — *expected*: RAST hits wrong
functions strongly via outdated propagation). Used to set the bar a CONTEST must clear, never
as an error detector.

### G — cluster homology (the strongest independent corrector)
Multi-resolution mmseqs (id90/id50/id30) over corpus + target + reannotations; entropy-gated
anchor propagation (self-excluded). **84% of curated genes covered; clean-gated 19/20
EC-comparable agree with curation, 0 false flips; corrected 5 RAST errors.** Independent
because it injects the experimental curation.

### KOFAM — correlated second opinion
KO→EC via a KEGG-109.1 parser. **91% EC agreement** with RAST, but **correlated** (both HMM) —
corrected only 1/32 vs 5 for clusters, so down-weighted (0.5). Also exposed that
**EC-disagreement overcounts conflicts ~2×** (77 → 29 genuine after a name-divergence guard) —
a guard now applied to all EC-based channels.

### N — neighbourhood (sequence-blind)
Integrated the existing estimator output (conformity label + imputed alternative). 600
contradictions of RAST from genomic context alone. Refactor to soft counts is unblocked
(estimator now loads/serializes in v1) but deferred.

### P — phenotype / GSM (orthogonal recall)
Per gene×media, which annotation source makes the model reproduce observed gene-essentiality.
**10 genes RAST-phenotype-wrong; 6 were NOT contested by the sequence fusion** → moved to
CONTEST. One boolean vote per gene (model-mediated; not media-weighted).

---

## 4. Fusion results (4,964 proteins)

| decision | n | meaning |
|---|---|---|
| WEAK | 2,412 (49%) | thin evidence (KOFAM-silent ~46%, neighbour-unscored ~52%) → review / OOD |
| CONFIRM | 1,969 (40%) | positive corroboration, no genuine contradiction |
| CONTEST | 581 | reannotation candidates |
| NOVEL | 2 | uninformative RAST + clean cluster anchor |

**CONTEST tiers:** single-channel 567 · multi_split 11 (reaction-fluidity) · **multi_agree 3**.

**Strongest (multi_agree — ≥2 independent channels agree on the replacement):**
- Uricase (1.7.3.3) → allantoinase (3.5.2.5)
- Acetyl-CoA hydrolase (3.1.2.1) → succinyl-CoA:acetate CoA-transferase (2.8.3.18)
- Phenylacetaldehyde dehydrogenase → aldehyde dehydrogenase (1.2.1.3)

**multi_split = the `P(R|E)` frontier** — channels agree RAST is wrong but disagree on the
specific reaction (GST/crotonase/ACAD superfamilies): genuine substrate ambiguity, not to be
collapsed to one function.

---

## 5. Validation (62 curated genes — agreement, not truth)

| decision | RAST_right | RAST_wrong |
|---|---|---|
| CONFIRM | 20 | 5 |
| CONTEST | 0 | 3 |
| WEAK | 3 | 1 |

- **CONTEST precision 3/3**, **CONFIRM 20/25 (80%)**.
- **5 CONFIRM-misses** = all independent channels silent or sharing RAST's error → high
  precision, modest recall. The phenotype channel attacks exactly this gap (on different genes).

---

## 6. Key methodological findings

1. **Strength ⊥ correctness.** A method's hit strength is confidence, not correctness; RAST can
   be confidently wrong (propagated outdated annotation). Validate channels *before* building.
2. **No ground truth — curation is fallible evidence.** "Validation" = cross-channel agreement;
   disagreement is triaged (channel wrong | curation wrong | promiscuity), never auto-charged
   to the model.
3. **EC mismatch ≠ functional disagreement (≈2× overcount).** Require function-name divergence
   on top of EC mismatch, on every EC-based channel.
4. **Don't double-count correlated channels.** RAST and KOFAM are both HMM → correlated;
   cluster (curation) and neighbourhood and phenotype are the independent discriminators.
5. **Independent evidence types catch different errors** — proven by the phenotype channel
   recovering sequence-missed errors.

---

## 7. Limitations

- Curated validation is small (n≈32 EC-comparable) → directional, not powered.
- ~49% of proteins land in WEAK (sparse evidence) — recall-limited by channel coverage.
- Neighbourhood is the hard-label v0 (soft-count refactor deferred).
- Phenotype is model-mediated and sparse (metabolic genes only).
- Calibration is rank/agreement-based, not yet a calibrated posterior (per-function calibration
  is infeasible — curation reaches ~8% of features).

---

## 8. Next steps

- **Reaction-level `P(R|E)`** from the GSM assets (`annotation_reactions_dump`,
  `source_category_summary`, `cherrypick_conflicts`) — the `inner_loop.MD` direction; resolves
  the multi_split frontier.
- **Neighbourhood soft-count refactor** (estimator now loadable/serializable in v1).
- **Tune weights/thresholds** via curated cross-validation.
- **Belief store** — persist decisions with provenance; align with API `POST /belief/start`.
- **EM loop coupling** — feed `P_{t+1}` back into the corpus statistics.

## Artifacts
`sequence_evidence/contest_decisions.parquet` (final decisions) · `target_contest_full.parquet`
(all channels) · per-channel parquets · `P1_sequence_evidence/*.md` (per-channel findings) ·
`fusion.py` (tunable weights at top).
