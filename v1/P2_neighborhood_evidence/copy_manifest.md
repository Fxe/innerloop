# P2 — files to bring from `output_staging/scripts`

Source: `/scratch/fliu/data/vault/output_staging/scripts/`
Target: `v1/P2_neighborhood_evidence/`

Key finding: the **target's neighborhood evidence is already computed** — integrate it now;
re-run with soft counts later.

## Tier 1 — the N-channel itself (needed NOW, ready to integrate)
| file | role |
|---|---|
| `acidovorax_3H11.neighborhood.tsv` | ★ target N-channel: conformity label + z-scores + imputed `alt_function`/`alt_posterior` + `better_alt` (552 YES). Drop straight into the contest. |

## Tier 2 — code (to re-run / refactor with SOFT counts — the plan's clean re-impl)
| file | role |
|---|---|
| `estimate_neighborhood.py` | scoring driver (`--gff/--ec --chain --estimator`, promiscuity gates) |
| `modelseed_vault/gnet/genome_net.py` | window reconstruction + `NeighborhoodEstimator` |
| `modelseed_vault/gnet/conformity.py` | z-score conformity scorer |
| `modelseed_vault/gnet/imputation.py` | Bayesian inversion → `P(F\|context)` (`FunctionImputer`) |
| `modelseed_vault/gnet/feature_chain.py` | adjacency / chain handling |
| `modelseed_vault/gnet/taxa_classifier.py` | taxonomy (also feeds E_T) |
_gnet files live in the installed package (`.venv/.../site-packages/modelseed_vault/gnet/`); vendor them so we can modify (soft counts) without touching the package._

## Tier 3 — trained model (re-score without retraining) — LARGE
| file | size | note |
|---|---|---|
| `estimator_acido_filter.pkl` | 58 MB | filtered (uninformative excluded) — **preferred** |
| `estimator_acido.pkl` | 60 MB | unfiltered — optional |
_Recommend **symlink**, not copy, given size (and they're regenerable)._

## Tier 4 — data builders (regenerate inputs / score other genomes)
`make_genome_data.py` · `make_neighborhood_bed.py` · `build_feature_protein_h.py` · `fetch_genome.py`

## Tier 5 — reference docs
`methodology.tex` (neighborhood methodology) · `analysis_synthesis.md` (corpus coverage + the hard-label / uninformative caveats)

## Inputs — only if re-running the target (confirm hash)
- target chain JSON (`ADJACENT_TO` edges) — likely `ff35da65….chain.json` (2.8 MB)
- target ec/gff JSON — likely `fa077383….json` (926 KB)
_(These produced the existing `acidovorax_3H11.neighborhood.tsv`; confirm the hash maps to 3H11.)_

## Do NOT copy
- `annotation.parquet`, `feature_protein_h.parquet`, `protein_ipr_map.parquet` — already referenced from output_staging in v1.
- `safpred_*` (sequence/embedding, not neighborhood) · `test.out`, `fetch_all_genomes.out` (logs) · `__pycache__`.
