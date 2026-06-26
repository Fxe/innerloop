# P2 — Neighborhood estimator refactor plan (DEFERRED)

Meanwhile we **integrate the existing hard-label output** (`acidovorax_3H11.neighborhood.tsv`)
as the N-channel v0. This plan is the later clean re-implementation.

## Goal
A clean, soft-count neighborhood estimator living in v1, exposing a calibrated
`P(F | context)` per feature as the N-channel, decoupled from the installed
`modelseed_vault` package, and pluggable into the self-consistency loop.

## Current state (what exists)
- Code: `modelseed_vault.gnet` — `genome_net` (windows + `NeighborhoodEstimator`),
  `conformity` (z-scores), `imputation` (`FunctionImputer` → `P(F|context)`),
  `feature_chain`, `taxa_classifier`. Driver: `estimate_neighborhood.py`.
- Model: `estimator_acido_filter.pkl` (uninformative-filtered, trained on 180 corpus genomes).
- Output: `acidovorax_3H11.neighborhood.tsv` (5,017 features; conformity label + imputed
  `alt_function`/`alt_posterior` + gated `better_alt`). **Hard-label v0.**

## Package wiring — DONE (2026-06-24)
The full package was copied to `inner_loop/modelseed-vault-api/` (editable git repo
`github.com/Fxe/modelseed-vault-api`, branch `master`). Wired into v1:
`uv add networkx` + `uv pip install --no-deps -e ../modelseed-vault-api`. `gnet` imports
work (self-contained: networkx only). **No vendoring needed.**
- **Fix already applied (to commit/push):** made `modelseed_vault/__init__.py` lazy
  (`__getattr__`) so importing `gnet` no longer pulls the Neo4j client / `neo4j` dep;
  `from modelseed_vault import ModelSEEDAnnotationClient` still works.
- **Reproducibility gap:** the `-e --no-deps` install is in the venv but NOT in
  `pyproject.toml`/lock → a fresh `uv sync` won't recreate it. Decide tracking later
  (`[tool.uv.sources]` path, trim the package `install_requires`, or a setup note).

## Issues to fix in the refactor
1. **Hard → soft counts.** The estimator uses argmax RAST labels for neighbors. Per Debate 4
   and `analysis_synthesis.md`, use **expected counts** under the current `P_t(F|g)` so
   uncertainty propagates and the self-confirmation pathology is avoided.
2. ~~Decouple from `modelseed_vault`~~ — **done** (editable install above).
3. ~~Add proper serialization to `NeighborhoodEstimator`~~ — **DONE (2026-06-24, to push).**
   Added `to_dict`/`from_dict`/`save`/`load` to `NeighborhoodEstimator` in the editable
   `gnet` (tuple keys → tab-joined strings, genome sets → sorted lists). Verified: loads the
   trained estimator (180 genomes, 22,985 r2 contexts), queries are sane (TRAP DctM→DctQ
   P=0.92), round-trips losslessly. `estimate_neighborhood.py::_load_estimator` now uses it
   (legacy `io.py` dependency removed).
4. **Emit a distribution, not just the best alt.** The contest needs the full
   `P(F | context)` (the N-channel likelihood) + a calibrated LLR, not only `alt_function`.
5. **Align uninformative filtering** with `data/processed/uninformative_labels.json`.
6. **Loop coupling.** Re-estimate the corpus neighborhood model from `P_t`, re-score the
   target, feed `P_{t+1}` — the EM step.

## Steps (later)
1. Vendor `gnet` (or add the dep); get `estimate_neighborhood.py` running in v1 venv.
2. Refactor `NeighborhoodEstimator`/`FunctionImputer` to accept soft per-protein function
   distributions (expected counts).
3. Rebuild the estimator on the 180-genome corpus with soft counts.
4. Re-score the target → `P(F|context)` distribution per feature.
5. Calibrate the neighborhood LLR; integrate with a reliability weight (independent of S/KOFAM).

## Inputs still needed (for the re-run)
`gnet` modules (or `modelseed_vault` install) · builders (`make_genome_data.py`,
`make_neighborhood_bed.py`, `build_feature_protein_h.py`, `fetch_genome.py`) ·
target chain + ec JSON · corpus chains.

## Status
**DEFERRED.** N-channel v0 (hard-label) integrated now via `integrate_neighborhood.py`.
