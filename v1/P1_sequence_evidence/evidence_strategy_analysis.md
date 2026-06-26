# P1 — Sequence Evidence: Asset Evaluation, Evidence-Score Strategy, and Clustering Plan

**Date:** 2026-06-24
**Target:** *Acidovorax* sp. GW101-3H11 (the LBNL Fitness Browser strain — gives curated reannotations + RB-TnSeq phenotype arrays, the latter reserved for a future phenotype/GSM evidence channel).
**Scope:** evaluate the current data assets, propose how to turn them into an evidence score for `P(F | g, E)`, flag the ideas that are not yet scientifically defensible, and replace the clustering strategy.

---

## 0. Evidence philosophy — no ground truth, only calibrated evidence

Per `project.tex`, the loop infers `P(F | g, E)` jointly from **all** evidence; **no
single source is truth.** The manual curation (Fitness Browser / RB-TnSeq reannotations)
is a **strong but fallible** channel — effectively a phenotype-grounded source (`E_P`):
high prior reliability, but real failure modes (fitness condition-specificity, polar /
redundancy effects, curator error, and genuine **enzyme promiscuity/moonlighting** where
one sequence does several reactions — the `P(R|E)` case). Therefore:

- "Validation against curation" = **cross-channel agreement** with a strong channel, not
  conformity to truth. High agreement raises confidence in **both** channels.
- A channel disagreeing with curation is triaged **three ways**, never auto-blamed on the
  model: *the channel is wrong* | *the curation is wrong* | *the protein is context-dependent
  (promiscuity/moonlighting)*.
- Every channel (RAST, KOFAM, cluster, curation, neighborhood, GSM, co-occurrence) carries
  a calibrated **reliability weight `w_i`**; the posterior is their self-consistent consensus,
  refined by the loop (functions *and* evidence models are latent — project.tex EM).
- **Disagreement among strong channels is the discovery frontier** (and the active-learning
  target), not noise to be minimized toward any one source.

## 1. Assets (read-back)

| Asset | What it is |
|---|---|
| `data/processed/annotation/target_genome_annotation.tsv` | Target proteome: 4,964 features, 2,559 distinct RAST roles, each with `weighted_hit_count` / `hit_count`. |
| `data/processed/annotation/rast/<sha256>.parquet` (2,531 files) | Per RAST role, the **global GTDB score distribution** (`protein_h, hit_count, weighted_hit_count`) over ~250M proteins / ~1B features. Enables placing a target call's score within its role's population → quantile-based "weak" flag. |
| `data/processed/protein_cluster/acido_clade_w_reannotation_set/` | mmseqs `easy-cluster --min-seq-id 0.0 --cov-mode 0 -c 0.80` over 180 Acidovorax genomes + target + reannotation seqs. 456,814 members → 56,995 clusters (33,647 singletons). |

The three intended uses: (A) RAST quality quantiles → flag weak annotations; (B) clusters → suggest novel function when a reannotation lands in an uninformative cluster; (C) contest strong annotations that curation challenges.

---

## 2. Scientific critique — legit vs. not-yet-legit

### 2.1 Clustering parameterization is the biggest problem (use B)
At `--min-seq-id 0.0`, clusters are **superfamilies, not orthologous groups**. Measured on the existing clustering (members joined to RAST function over corpus + target):

- Multi-member clusters: **69.3% function-pure, 30.7% mixed**.
- **46.9% of labeled members live inside *mixed* clusters.**
- The large clusters mix exactly the distinctions we need to resolve:
  - 1,256 members across *Long-chain-fatty-acid-CoA ligase / 3-methylmercaptopropionyl-CoA ligase / acetoacetyl-CoA synthetase*.
  - 1,206 members across 25 dehydrogenase roles (*Aldehyde DH / succinate-semialdehyde DH / 2,5-dioxovalerate DH*).
  - 1,753 members collapsing 14 LysR-family regulator specificities.

**Verdict:** "fish for novel function when a reannotation lands in an uninformative cluster" is legitimate **only for low-entropy clusters**. In mixed clusters it propagates substrate-specific labels across non-orthologs — re-introducing the promiscuity/"reaction-fluidity" blur we are trying to resolve. → re-cluster (Section 4) and/or **gate propagation on within-cluster function entropy**.

### 2.2 Within-function quantile is an uncertainty signal, not a correctness verdict (use A)
The quantile of `weighted_hit_count` is computed over **positives only** (proteins already called F). It is therefore **not `P(correct)`** and cannot by itself detect misannotation — a low quantile can be a genuinely divergent true ortholog, a fragment, or a partial gene.
**Verdict:** legit as a **feature**; not legit as a conclusion until the "weak ⇒ wrong" monotonicity is validated on the curated genes, and small-N roles are guarded (a quantile over ~30 GTDB proteins is noise).

### 2.3 RAST-only sequence evidence is circular with use C
The "strength" being trusted (`weighted_hit_count`) is a **RAST-internal k-mer heuristic**, and the systematic errors curation catches (e.g. *Enoyl-CoA hydratase 4.2.1.17*, confidently wrong) score **high**. RAST cannot flag its own confident biases.
**Verdict:** add an **independent method (KOFAM**, whose score distributions we already have) as the cross-method disagreement signal. Within-RAST quantile ≠ a misannotation detector for confident errors.

### 2.4 "Contest a strong call" from role-trust alone is a prior, not evidence (use C)
Untrusted roles are "sometimes right, sometimes a variant." Contesting every strong call wearing an untrusted role overturns the correct ones too.
**Verdict:** a flip must be **earned by protein-specific counter-evidence** (neighborhood, cluster anchor, phenotype). Role-trust only lowers the prior.

### 2.5 Leakage / circularity
The target **is** the Fitness Browser strain and the cluster set **includes** the manual sequences. If curation both *drives* hypotheses and *validates* them, metrics are inflated.
**Verdict:** hold the 62 curated 3H11 genes out as evaluation gold; never fit thresholds on them.

### 2.6 Inherent limit of identity-based clustering
Even tighter clustering will **not** cleanly separate EC-level specificity — close paralogs with different substrates (aspartate vs aromatic aminotransferase) are 40–50% identical. Clustering gives **family/ortholog grouping**, not substrate resolution.
**Verdict:** use clusters as a **family prior**; defer specific-reaction discrimination to context evidence (neighborhood, co-occurrence) and the per-function score distributions.

### What is genuinely good
Per-function quantile normalization is the right way to tame an uncalibrated score (turns it into a rank). The trust table is a sound systematic-bias prior, complementary to score. Choosing the Fitness Browser strain as target is excellent eval design (real experimental gold).

---

## 3. Proposed evidence-score strategy

Do **not** claim a calibrated posterior yet. Frame it as a **per-protein hypothesis contest** with independent, separately-validated channels combined as a weighted log-likelihood-ratio.

For target protein `g` with RAST call `F0`, candidate set = `{F0} ∪ {alternatives}`, where alternatives come from (i) the confusion-table directed alternative for `F0`, (ii) `g`'s cluster curated-anchor function, (iii) cluster majority.

| Channel | Source | Direction | Guard |
|---|---|---|---|
| **S — sequence strength** | quantile of `w0` in F0's GTDB dist; **+ KOFAM** quantile | supports F0 when high; cross-method disagreement = strong weakness | min global-N; needs KOFAM for independence |
| **G — family / cluster** | cluster function entropy `H(C)`, profile `P(F\|C)`, curated anchor | supports cluster-consensus / anchor function | **trust only when `H(C)` low**; else family-level only |
| **T — role trust** | confusion table (`manual_mapping_pairs_priority`) | shifts prior toward directed alternative when F0 untrusted | prior only — cannot flip a call alone |
| **N, P — context / phenotype** *(later)* | neighborhood + co-occurrence (corpus, P2/P3); RB-TnSeq / GSM | the independent discriminator that *earns* a contest | — |

$$\text{LLR}(F_1\!:\!F_0 \mid g) = \sum_k w_k\,\text{llr}_k(g),\qquad k\in\{S,G,T,(N,P)\}$$

**Decision classes** (map the score; validate the mapping on held-out curated genes):
- **CONFIRM** — high S, trusted role, cluster-consistent.
- **WEAK** — low S, no credible alternative → *uncertainty* flag (not an error claim); queue for more evidence.
- **CONTEST / REANNOTATE** — an alternative wins LLR **with independent support** (cluster anchor or neighborhood — not trust alone) → directed reannotation hypothesis.
- **NOVEL** — F0 uninformative but **low-entropy** cluster with a curated anchor → propose the anchor function, confidence ∝ cluster purity.

**What S+G+T can and cannot do:** they *generate and prioritize* hypotheses; **flipping a confident call requires the independent channel** (N now from the corpus, P later from RB-TnSeq/GSM).

**Validation protocol:** the 62 curated 3H11 genes = held-out gold. Report (a) does CONTEST recover known corrections, (b) does WEAK enrich for curated disagreements, (c) per-channel reliability calibrated on curation — curated genes excluded from any threshold fitting.

---

## 4. New mmseqs clustering strategy

**Current (replace):**
```bash
mmseqs easy-cluster --threads 40 --min-seq-id 0.0 --cov-mode 0 -c 0.80 master.faa out tmp
```
Single superfamily-level clustering → 47% of members in functionally mixed clusters; unsafe for label transfer.

**Proposed: multi-resolution clustering.** Run the same input at three identity levels and keep all three membership tables. Each protein's evidence then uses the **tightest cluster that still contains a labeled/curated anchor**, and the evidence weight scales with level tightness × inverse cluster entropy.

```bash
IN=master.faa ; T=40 ; COV="-c 0.8 --cov-mode 0"

# L0 — NEAR-IDENTICAL  (ortholog, high-confidence transfer)
mmseqs easy-cluster --threads $T --min-seq-id 0.90 $COV $IN out_id90 tmp90

# L1 — ORTHOLOG GROUP  (primary level for function transfer)
mmseqs easy-cluster --threads $T --min-seq-id 0.50 $COV $IN out_id50 tmp50

# L2 — FAMILY  (weak / family-level; high sensitivity to catch remote homologs)
mmseqs easy-cluster --threads $T --min-seq-id 0.30 $COV -s 7.5 $IN out_id30 tmp30
```

**Rationale / parameter notes:**
- `--cov-mode 0 -c 0.8` (bidirectional 80%) is kept on purpose: it requires **both** sequences to align over 80% of their length, so multi-domain **fusion** RAST roles ("X / Y") are *not* merged with single-domain homologs — a feature, not a bug.
- Three levels give a resolution ladder: **0.90 ≈ orthologs** (strong transfer), **0.50 ≈ ortholog groups** (moderate), **0.30 ≈ family** (family prior only). The old `0.0` run can be retained, relabeled **"superfamily,"** purely as a coarse family signal — it must never drive specific-function transfer.
- `-s 7.5` only at the 0.30 level (remote-homology recall matters there; at high identity it's wasted compute).
- Cluster mode = default set-cover; `easy-cluster` (cascaded) over `easy-linclust` since 456k sequences is small and recall matters.
- **Honesty caveat (2.6):** even L0 will not resolve all EC-level specificity. Clusters are the **family prior**; substrate/reaction calls are decided by S + context, not by membership.

**Provenance:** `master.faa` headers are bare `protein_h` (no tags). Maintain a side table `protein_h → {is_target, is_reannotation, genome_id}` so cluster membership can be joined to curated anchors and target proteins without re-parsing FASTA.

**Operational add-on:** after each run, compute per-cluster **function entropy** `H(C)` from corpus+target RAST labels and store it with the membership table. `H(C)` is the gate for use B (NOVEL) and a feature for channel G.

---

## 5. Next steps
1. Re-cluster with the multi-resolution plan; persist membership + `H(C)` per level.
2. Build the **S-channel** and first **validate "weak ⇒ wrong"** on the 62 curated genes before building on it.
3. Add **KOFAM** as the independent sequence method (cross-method disagreement).
4. Join curated anchors to clusters → count clean **NOVEL / CONTEST** candidates (entropy-gated).
5. Bring in **N (neighborhood)** from P2 as the discriminator that legitimizes CONTEST.
