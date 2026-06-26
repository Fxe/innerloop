# NeighborhoodEstimator — Model Quality & Statistical Synthesis
**Corpus:** `estimator_acido.pkl` · 180 genomes · R1 min-support = 2 · R2 min-support = 5

---

## 1. Corpus Coverage

| Metric | Value |
|---|---|
| Distinct center functions observed | 4,730 |
| Qualify for **R1 tier** (≥ 2 genomes) | 4,234 (89.5 %) |
| Qualify for **R2 tier** (≥ 5 genomes) | 2,606 (55.1 %) |
| Fall to **unseen** (< 2 genomes) | 496 (10.5 %) |
| Distinct R1 triples stored | 33,069 |
| Distinct R2 marginal (x,y) pairs | 19,810 |
| Distinct R2 conditional contexts | 25,789 |

Coverage is solid for a 180-genome corpus.  More than half of known functions
reach the stronger R2 tier, and almost nine-tenths have at least minimal R1
support.  The 10.5 % unseen tail is expected — it consists of rare or
lineage-specific functions that appear in fewer than 2 genomes.

---

## 2. Support Distribution — Skewed but Biologically Expected

```
R1 center-support percentiles  (out of 180 genomes)
  p10:   1      p25:   4      p50:  22
  p75:  92      p90: 161      p99: 175
```

The distribution is strongly bimodal:

- **Left tail (rare):** many functions are present in only 1–4 genomes. These
  are accessory or lineage-specific genes; their probability estimates are
  high-variance and should be interpreted with caution.
- **Right peak (core):** a large block of functions is found in 140–180 genomes.
  These are conserved metabolic/structural genes where estimates are stable.

Only **2.8 %** of individual triples are supported by ≥ 50 % of the corpus
(≥ 90 genomes).  The model is sparse by design: most windows are rare events.
This is normal for a cross-genome neighbourhood model but means that R1/R2
probabilities for most windows are small fractions and the log-P distribution
will be left-skewed.

### Concern
`min_support_r1 = 2` is permissive.  Functions with support 2–4 contribute
probability estimates with wide confidence intervals.  Any z-score derived from
such a center should be treated as indicative rather than definitive.

---

## 3. Genome Representation — Well-Balanced

```
Genomes contributing center functions:  180
Min / Mean ± SD / Max:  695 / 1,372 ± 218 / 1,720
Coefficient of variation:  0.159
```

A CV of 0.16 is excellent (threshold for concern is ≈ 0.6).  No genome
dominates the probability estimates.  There is no detectable bias from
over-represented strains.

---

## 4. Neighborhood Diversity

```
Median distinct (up, down) pairs per center: 3
Perfectly invariant centers (1 neighborhood): 1,374 / 4,730  (29 %)
Highly variable centers (> 20 neighborhoods): 117 / 4,730   (2.5 %)
```

The typical function occurs in 3 distinct genomic contexts.  29 % of functions
are perfectly invariant — they always appear flanked by exactly the same pair of
genes.  This high fraction of invariant functions reflects tightly conserved
operons (biosynthesis clusters, ribosome, CRISPR arrays) which are the most
informative inputs for conformity scoring.

---

## 5. Neighborhood Entropy

```
Mean H(up,down | center):    1.113 bits
Median H(up,down | center):  0.979 bits
H = 0  (perfectly conserved): 882 qualified centers  (20.8 %)
H > 3  (highly variable):     186 qualified centers   (4.4 %)
```

The distribution is concentrated near 0–2 bits.  This confirms that most
annotated functions carry genuine positional signal and are not genomic noise.

### Most conserved (H ≈ 0)
Functions with zero entropy — always in the same flanking context — include
biosynthesis pathway members (PQQ, corrin/B12 precorrin, PABA synthesis),
a ribosomal protein (SSU S3p, support = 156), and CRISPR system components.
These are canonical operon-embedded genes; H ≈ 0 is a validation that the
estimator captures real biology.

### Most variable (high H)
| Function | H (bits) | Support |
|---|---|---|
| `none` | 11.12 | 180 |
| `hypothetical protein` | 10.79 | 180 |
| Mobile element protein | 7.25 | 154 |
| BUG/TctC periplasmic protein | 7.22 | 180 |
| Methyl-accepting chemotaxis sensor | 6.27 | 172 |
| Transposase | 5.77 | 92 |
| Integrase | 5.26 | 94 |

**`none` and `hypothetical protein`** appearing at the top with full corpus
support (180 genomes) and maximum entropy is an annotation artifact.  These
labels aggregate all un-annotated genes — they have no meaningful positional
identity.  As centers they will always produce an uninformative flat posterior.
**Recommendation:** filter these two labels out before using the scorer, or
treat any window with center = `none` / `hypothetical protein` as `unseen`
regardless of tier.

Mobile elements, transposases, and integrases are legitimately variable
(they insert at many chromosomal locations).  High entropy here is biologically
correct and expected.

Highly-sampled metabolic generalists (Acyl-CoA dehydrogenase, long-chain fatty
acid ligase, LysR/AraC regulators) appear at high H because their function is
broad and they are recruited into diverse operon contexts across strains.

---

## 6. Null Model (ConformityScorer)

```
Global null  mean log P  = −2.5912
Global null  std          =  1.8307
Windows used for fitting  = 66,096
Per-center nulls fitted   = 2,588  (61.1 % of qualified centers)
Median per-center std     = 1.327
Centers with std < 0.5    = 303  (very tight null)
```

### Gaussian approximation
The global null is a Gaussian fitted to all 66 k in-corpus log-probabilities.
The observed mean and fitted mean are identical by construction (method-of-moments
fitting), confirming no bookkeeping errors.

The Q-Q plot (Section 9 of the notebook) will show whether the Gaussian is a
good approximation.  Based on the support distribution analysis (bimodal corpus,
sparse windows), the log-P distribution is expected to have a **left heavy tail**
(many near-zero-probability windows push log P toward the floor at −20).
The Gaussian fit therefore underestimates tail probability at the anomalous end,
making z-scores for very anomalous windows *conservative* — which is the safer
direction for flagging.

### Per-center null coverage
61.1 % of qualified centers have their own per-center null (requiring ≥ 5
in-corpus samples).  For the remaining 38.9 %, z-scores fall back to the
global null.  The global null has higher variance (1.83 bits) than most
per-center nulls (median 1.33 bits), so the fallback yields slightly
wider confidence intervals — again conservative.

303 centers have per-center std < 0.5 bits (very tight).  These are highly
conserved functions whose in-corpus log-P is nearly constant.  Applying the
global std floor (`max(std, 0.1 × global_std) = 0.183`) as coded in the scorer
prevents division-by-zero and artificially inflated z-scores for these functions.

---

## 7. Summary Assessment

### What the model does well
- **Genome balance** is excellent (CV 0.16); probability estimates are not
  dominated by any single genome.
- **Tier coverage** is good: 55 % of functions get R2 joint estimates, 89 %
  get at least R1.
- **Biological signal is real**: conserved operon genes have H ≈ 0, mobile
  elements have H ≈ 5–7 — exactly what microbial genomics predicts.
- **Null model is self-consistent**: 66 k windows give a stable global null;
  per-center nulls cover the majority of well-supported functions.

### Limitations and caveats

| Issue | Severity | Recommendation |
|---|---|---|
| `min_support_r1 = 2` admits noisy estimates for rare functions | Medium | Consider raising to 5 for high-confidence applications |
| `none` / `hypothetical protein` as valid centers | High | Filter these labels before scoring; they carry no positional signal |
| 2.8 % of triples cover ≥ 50 % of corpus; model is sparse | Low–Medium | Expected; flag low-support predictions in output metadata |
| Global null Gaussian likely under-fits left tail | Low | Acceptable for detecting anomalies; conservative by design |
| 38.9 % of functions fall back to global null for z-scores | Low | Document in any downstream reporting |
| Corpus is likely Acidobacteria-specific ("acido") | Medium | Model should not be applied to distantly related taxa without re-training |

### Overall verdict
The model is **statistically sound** for its intended use case — scoring
gene neighbourhood conformity within a phylogenetically coherent corpus.
The probability estimates are well-grounded in genome counts, the corpus is
balanced, and the biological signals recovered (operon conservation, mobile
element variability) are consistent with prior knowledge.  The main practical
risk is treating low-support (2–4 genome) estimates as reliable; adding a
minimum-support filter or calibrated confidence flag to `score_genome` output
would make the model production-ready.
