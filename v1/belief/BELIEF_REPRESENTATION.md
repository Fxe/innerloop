# Belief representation — Option B (subjective-logic opinion)

**Date:** 2026-06-24 · status: **adopted for v1**. Option C (AGM belief-state) kept as a
future alternative (last section).

## Why an opinion, not a posterior
A single probability cannot separate the two epistemic states the contest produces:
`P(F0)=0.5` could mean *conflicting evidence* (CONTEST) or *no evidence* (WEAK). Subjective
logic (Jøsang) / Dempster–Shafer make **uncertainty a first-class mass**, so CONFIRM /
CONTEST / WEAK fall out as regions of one object.

## The object — a binomial opinion about the current call `F0`
For protein `g` with RAST call `F0`, a belief is
\[
  \omega_g = (b,\ d,\ u,\ a),\qquad b+d+u=1,
\]
- **b** belief mass — evidence that `F0` is correct,
- **d** disbelief mass — evidence that `F0` is wrong (→ an alternative),
- **u** uncertainty mass — absence of evidence,
- **a** base rate — prior that a RAST call is right (corpus-derived; default 0.5).

Projected probability (for ranking): `P(F0 correct) = b + a·u`.

### Evidence → opinion (the bridge)
Each channel contributes pseudo-counts via its reliability weight `w_k` (Section "weights" of
`fusion.py`):
- **support** `r = Σ w_k·[channel k corroborates F0]` (cluster CONFIRM, KOFAM AGREE, neighbour High, strong S),
- **contradiction** `s = Σ w_k·[channel k genuinely contradicts F0]` (cluster/neighbour/phenotype/KOFAM-genuine/trust),

then with non-informative prior weight `W=2`:
\[
  b=\frac{r}{r+s+W},\quad d=\frac{s}{r+s+W},\quad u=\frac{W}{r+s+W}.
\]
More channels speaking ⇒ lower `u`. A protein where most channels are silent stays high-`u`.

### Decision = region of the opinion
| region | decision |
|---|---|
| `b` dominant | **CONFIRM** |
| `d` dominant (≥ b and ≥ τ) | **CONTEST** — F0 likely wrong; leading alternative carries the disbelief mass |
| `u` dominant | **WEAK** — insufficient evidence / OOD |
| F0 uninformative + admissible anchor | **NOVEL** |

The decision classes from `fusion.py` are exactly the argmax regions; the opinion is the richer,
continuous object underneath them.

### Multinomial extension (when ready)
Distribute `d` across the alternative candidates proportional to their channel support →
`ω_g = (b_{F0}, b_{F1}, …, u, {a_F})`, a Dirichlet/multinomial opinion. v1 keeps the binomial
form about `F0` plus a pointer to the leading alternative.

## The belief record (schema)
```
Belief {
  protein_h, feature_id, genome
  unit            : "function"            # later "reaction" (P(R|E))
  current (F0)    : RAST role
  opinion         : { b, d, u, base_rate, projected }
  leading_alt     : { function, ec, supporting_channels }   # carrier of disbelief mass
  decision        : CONFIRM | CONTEST | WEAK | NOVEL
  contest_tier    : multi_agree | multi_split | single | null
  evidence_chain  : [ { channel, vote: corroborate|contradict, target, weight, detail } ]  # provenance
  has_manual_reannotation : bool          # curated gene present
  manual_function : str | null            # the curated reannotation, if any
  priority_tier, priority_score
  version, revised_from, created_at
}
```
`evidence_chain` is the provenance: every mass in the opinion traces to named channels — the
no-ground-truth audit trail.

## Priority (case-by-case; manual-reannotation FIRST)
Primary key = **has_manual_reannotation** (the 62 curated genes — highest value: gold to compare
against + the cases we most want to resolve). Within that, and then across the rest:
1. manual reannotation present
2. CONTEST · multi_agree (strongest reannotation hypotheses)
3. CONTEST with phenotype support (orthogonal evidence)
4. CONTEST · multi_split (reaction-fluidity / promiscuity)
5. CONTEST · single
6. NOVEL
7. WEAK (high-u review candidates)
8. CONFIRM
Ranked within tier by disbelief `d` (contradiction confidence), then `1-u` (evidence mass).

---

## Option C (future) — AGM belief-state with revision

A richer model to implement and test once the loop iterates over asynchronous evidence.

- **Belief set** `K` = accepted propositions about a protein (e.g. "g has function F0"), not a
  scalar — a deductively-closed set with an **epistemic entrenchment** ordering (which beliefs
  we relinquish first).
- **Operators:** expansion `K+α`, revision `K*α` (accommodate α, possibly retracting conflicts),
  contraction `K−α`. Captures *retraction with memory* that probability lacks.
- **Parallel revision (Delgrande & Jin)** `K⊗{α,β,…}` for **concurrent, possibly conflicting**
  evidence (multiple channels / asynchronous AI-ALE readouts) without the AGM "drowning" problem;
  the KSEED *weighted parallel revision* extends this with per-observation confidence — the seam
  where Option B's `w_k` re-enters.
- **Branching** belief trajectories for equiplausible alternatives (the multi_split frontier),
  with **provenance/versioning** (git-like) — the KSEED "Belief State KB" design.

**When to upgrade B→C:** when beliefs must be *revised and retracted with memory* across loop
iterations and asynchronous evidence, and when branching trajectories must coexist. Until then,
Option B's opinion + evidence_chain + version field is the lightweight subset; the
`evidence_chain` and `revised_from` fields are forward-compatible with C.
