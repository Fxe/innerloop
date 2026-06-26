# P0 — Scaffold & corpus ingest

Builds the unified corpus table that every v1 evidence layer reads from.

## Run
```bash
uv run python P0_scaffold_corpus_ingest/ingest.py
```

## Inputs
- `output_staging/scripts/{feature_protein_h,annotation,protein_ipr_map}.parquet`
- `data/genome_table.json` (180 Acidovorax genomes, GTDB taxonomy)

## Outputs → `data/processed/`
| File | Grain | Notes |
|---|---|---|
| `corpus.parquet` | one row / feature (797,366) | genome, feature, `protein_h`, `function` (RAST role = **F**), IPR `architecture`, parsed GTDB ranks (domain…species), `is_informative` |
| `function_vocab.parquet` | one row / distinct F (5,645) | `n_features`, `n_genomes`, `n_proteins`, `is_informative` |
| `uninformative_labels.json` | 94 labels | the derived uninformative set, for review |

## Corpus stats (verified)
- 180 genomes · 797,366 features · 100% have a RAST label · 100% taxonomy · 84.4% IPR architecture.
- **74.7% informative**, 25.3% uninformative — dominated by `hypothetical protein` (108.8k) + `none` (89.4k).

## Uninformative-label rule (`is_uninformative` in `ingest.py`)
A RAST role is uninformative if it reduces to hypothetical / unknown / bare "protein"
after stripping a `FIG\d+:` accession prefix and stacked generic adjectives
(conserved/putative/probable/predicted/possible/hypothetical/uncharacterized/unknown).
Labels with any real descriptor (a domain, EC number, substrate, pathway hint) stay
**informative** — e.g. *"Hypothetical protein with Rieske (2Fe-2S) region"*,
*"Optional hypothetical component of the B12 transporter BtuN"* are kept.

**Reviewable judgment calls** (in `_CANON`): `Membrane protein` and
`conserved domain protein` are currently treated as uninformative (localization /
domain-only, no catalytic identity). Edit `_CANON` / `_RESIDUAL_OK` to adjust.

## Not yet done (rest of P0 checklist)
- `inner_loop`-style package layout (kept flat under `v1/` for now).
- `F → EC/KO` crosswalk view (needs the EC mapping; ties into P1 MS-Vault pull).
