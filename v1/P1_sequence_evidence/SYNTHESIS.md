# P1 — Sequence Evidence: Synthesis & Conclusions

**Date:** 2026-06-24 · target = *Acidovorax* sp. GW101-3H11 (LBNL Fitness Browser strain).
This is the canonical state-of-P1 note; it ties together `evidence_strategy_analysis.md`,
`validation_cluster_anchor.md`, `validation_sequence_strength.md`, and the cluster-evidence
outputs. Formal version: `methodology.tex`.

---

## 0. Governing principle — no ground truth, only calibrated evidence

Per `project.tex`, the loop infers `P(F | g, E)` jointly from **all** evidence; **no source
is truth** — not RAST, not the clusters, **not the manual curation**. The Fitness Browser
reannotations are a **strong but fallible** channel (phenotype-grounded `E_P`: high prior
reliability, but condition-specificity, polar/redundancy effects, curator error, and genuine
**enzyme promiscuity/moonlighting**). Consequences that govern all of P1:

- "Validation against curation" = **cross-channel agreement**, not conformity. Agreement
  raises confidence in **both** channels.
- Disagreement is triaged three ways — *channel wrong* | *curation wrong* | *context-dependent
  (promiscuity)* — never auto-charged to the model.
- Every channel carries a calibrated **reliability weight `w_k`** (curation included, finite).
- Disagreement among strong channels = the **discovery frontier**, not noise.

---

## 1. Scope & assets

Single target proteome (4,964 features) scored against reference evidence:
- **180-genome Acidovorax corpus** (`corpus.parquet`) + **GTDB** per-function score distributions
  (`annotation/rast/<sha>.parquet`, ~250M proteins).
- **Multi-resolution protein clusters** (id90/id50/id30) over corpus + target + reannotations.
- **Curation**: `annotation_benchmark2.tsv` (Fitness Browser, 41 organisms, 62 for Acidovorax)
  and the derived trust/confusion table `manual_mapping_pairs_priority.tsv`.

---

## 2. The evidence-contest framework

For target protein `g` with RAST call `F0`, form a candidate set
`𝓕(g) = {F0} ∪ {trust-table alt, cluster anchor, cluster majority}` and run a per-protein
**hypothesis contest**: `LLR(F1:F0|g) = Σ_k w_k · llr_k(g)` over channels. Output **decision
classes** CONFIRM / WEAK / CONTEST / NOVEL. This generates and prioritises hypotheses;
**flipping a confident call requires an independent channel** (G/KOFAM/N), never one source alone.

---

## 3. Channel findings (the core conclusions)

### S — sequence strength (the *confidence* axis)
- **Definition:** quantile of `g`'s `weighted_hit_count` within `F0`'s GTDB distribution → a
  strong vs weak RAST hit.
- **Conclusion:** measures **typicality/confidence**, **orthogonal to correctness by construction**.
  The "weak ⇒ wrong" test gave **AUC 0.40** — the *expected* result: RAST can hit a wrong
  function *strongly* (outdated propagation; *Asp aminotransferase* q=0.92, *acyl-CoA DH* q=0.99
  are wrong yet strong). S is **not** an error oracle.
- **Role:** the `P(seq|F0)` strength term; sets the bar a CONTEST must clear. Crossed with an
  independent channel it yields the decision matrix (§4).

### G — cluster homology (a *correctness* discriminator)
- **Definition:** multi-resolution mmseqs (id90/id50/id30); for `g`, the tightest level with a
  non-self curated anchor; gate on cluster function entropy `H(C)` and anchor EC-consistency.
- **Re-design:** the original `min-seq-id 0.0` clustering was superfamily-level (47% of members
  in mixed clusters); the ladder fixes it (**id90 92.8% pure**).
- **Conclusion (cross-channel agreement w/ curation):** 84% of the 62 curated genes have a
  cross-organism anchor; clean-gated **19/20 EC-comparable agree, 0 contradictions**; recovers
  ~5 cases RAST rates strong. Independently **re-discovers the trust-table problem roles**
  (Enoyl-CoA hydratase, 3-ketoacyl-CoA thiolase, NADP malic enzyme, …) — mutual corroboration.
  Entropy gating removed the one harmful case (1→0).

### T — role trust (a *prior*)
- Confusion table → untrusted roles + directed alternative + corpus-relevance priority.
  **Prior only** — lowers confidence in `F0`, cannot flip a call alone.

### S × G complementarity (the key structural result)
4 of the 5 errors G corrected carry **high** S-quantiles (0.70–0.99). **S says "strong"; the
independent channel catches the error.** This is why the architecture stacks channels:
**S = confidence, {G, KOFAM, N, P} = independent opinions on correctness.**

---

## 4. Decision matrix — S-strength × independent contradiction

| | independent channel agrees | independent channel contradicts |
|---|---|---|
| **strong S hit** | CONFIRM | **CONTEST — "confidently wrong"** (propagated outdated annotation; highest value, needs strong counter-evidence) |
| **weak S hit** | retain (low confidence) | **CONTEST — easy** (fragile annotation, low bar) + review priority |

The top-right cell is the prize, and it is only visible *because* S reports strength faithfully.

---

## 5. Calibration reality
Curation reaches ~8% of features and ~21% of corpus ECs (median 2 labels/EC) → **no per-function
calibration**. Calibrate **pooled per method** + **family purity** + **conformal/abstention** for
the tail. Leakage guard: self-excluded anchors; eval organisms held out of any fitting.

---

## 6. Status & next
- **Built & analysed:** corpus + target ingest; uninformative labels; per-function GTDB
  distributions; multi-resolution clustering + entropy `H(C)`; curated-anchor join (124 clean
  candidates: 93 CONFIRM / 29 CONTEST / 2 NOVEL); S-channel + its (correct) interpretation; trust table.
- **Next:** **KOFAM** as an independent opinion channel (not a weakness detector), validated by
  cross-channel agreement on the 62 genes; then **fusion** (weighted consensus over all channels,
  reliability `w_k` estimated, disagreement surfaced as the discovery queue); then **E_N** (neighborhood)
  as the decisive discriminator for CONTEST, and later **E_P/GSM** (RB-TnSeq, genome-scale model).
