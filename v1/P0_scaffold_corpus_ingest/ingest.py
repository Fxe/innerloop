#!/usr/bin/env python3
"""
P0 — Corpus ingestion for the Inner Loop v1 (P(F|g,E)) pipeline.

Joins the three source parquets + the genome table into one feature-grain
corpus table, parses GTDB taxonomy, and flags uninformative RAST labels.

Inputs  (from output_staging):
  feature_protein_h.parquet   genome_id, feature_id, protein_h
  annotation.parquet          protein_h, annotation_rast   (1 row / protein_h)
  protein_ipr_map.parquet     protein_h, repr_ipr, ..., architecture
  data/genome_table.json      genome_id, uuid, kberld_id, taxonomy (GTDB string)

Outputs (data/processed/):
  corpus.parquet              one row per feature, all evidence-substrate columns
  function_vocab.parquet      distinct F (RAST role) + support counts + is_informative
  uninformative_labels.json   the derived uninformative-label set (for review)

Run:  uv run python P0_scaffold_corpus_ingest/ingest.py
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import polars as pl

# ── paths ────────────────────────────────────────────────────────────────────
SRC = Path("/home/fliu/scratch/data/vault/output_staging/scripts")
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent                       # v1/
DATA = ROOT / "data"
OUT = DATA / "processed"

GTDB_RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]

# ── uninformative-label rule ─────────────────────────────────────────────────
# A RAST role is "uninformative" if it carries no functional identity: it
# reduces to hypothetical / unknown / bare "protein" after stripping a FIG
# accession prefix and generic adjectives. Labels with any real descriptor
# (a domain, an EC number, a substrate, a pathway hint) are kept INFORMATIVE,
# even if the word "hypothetical" appears (e.g. "hypothetical transporter PduT
# for various metalloporphyrins", "... / hypothetical domain (EC 4.99.1.3)").
#
# Conservative by design — see analysis_synthesis.md and the gnet estimator's
# UNINFORMATIVE set ({none, hypothetical protein, hypothetical protein,conserved}).
_CANON = {
    "none", "", "n/a", "na", "unknown", "unknown function", "unknown protein",
    "hypothetical", "hypothetical protein", "hypothetical proteins",
    "conserved hypothetical protein", "hypothetical protein, conserved",
    "putative protein", "predicted protein", "uncharacterized protein",
    "uncharacterised protein", "protein of unknown function",
    "putative uncharacterized protein", "conserved protein", "membrane protein",
    "conserved domain protein", "conserved hypothetical",
}
_FIG_PREFIX = re.compile(r"^fig\d+\s*:?\s*", re.IGNORECASE)
_ADJ = re.compile(
    r"^(conserved|putative|probable|predicted|possible|hypothetical|"
    r"uncharacteri[sz]ed|unknown)\s+"
)
_RESIDUAL_OK = {"", "protein", "proteins", "gene", "domain", "domain protein",
                "family protein", "none"}


def is_uninformative(label: str | None) -> bool:
    if label is None:
        return True
    s = label.strip().lower()
    if s in _CANON:
        return True
    s = _FIG_PREFIX.sub("", s).strip()
    if s in _CANON:
        return True
    prev = None
    while prev != s:                      # peel stacked leading adjectives
        prev = s
        s = _ADJ.sub("", s).strip()
    return s in _RESIDUAL_OK


# ── taxonomy parsing ─────────────────────────────────────────────────────────
def parse_gtdb(tax: str) -> dict[str, str | None]:
    """'d__Bacteria;p__...;s__Acidovorax facilis' -> {domain:..., species:...}."""
    out: dict[str, str | None] = {r: None for r in GTDB_RANKS}
    prefix = {"d": "domain", "p": "phylum", "c": "class", "o": "order",
              "f": "family", "g": "genus", "s": "species"}
    for part in (tax or "").split(";"):
        part = part.strip()
        if "__" in part:
            tag, _, val = part.partition("__")
            rank = prefix.get(tag)
            if rank:
                out[rank] = val or None
    return out


# ── ingest ───────────────────────────────────────────────────────────────────
def build_genome_frame() -> pl.DataFrame:
    rows = json.loads((DATA / "genome_table.json").read_text())
    recs = []
    for r in rows:
        rec = {
            "genome_id": r["genome_id"],
            "genome_uuid": r.get("genome_uuid"),
            "genome_kberld_id": r.get("genome_kberld_id"),
            "genome_contigs": r.get("genome_contigs"),
            "genome_features": r.get("genome_features"),
            "genome_taxonomy": r.get("genome_taxonomy"),
        }
        rec.update(parse_gtdb(r.get("genome_taxonomy", "")))
        recs.append(rec)
    return pl.DataFrame(recs)


def strip_protein_prefix(col: str) -> pl.Expr:
    # local parquets are bare sha256; MS-Vault uses 'ProteinSequence/<sha>'.
    # Strip defensively so the same loader works against either source.
    return pl.col(col).str.replace(r"^ProteinSequence/", "")


def build_corpus() -> tuple[pl.DataFrame, pl.DataFrame]:
    fph = pl.scan_parquet(SRC / "feature_protein_h.parquet").with_columns(
        strip_protein_prefix("protein_h")
    )
    ann = pl.scan_parquet(SRC / "annotation.parquet").with_columns(
        strip_protein_prefix("protein_h")
    ).rename({"annotation_rast": "function"})
    ipr = pl.scan_parquet(SRC / "protein_ipr_map.parquet").with_columns(
        strip_protein_prefix("protein_h")
    )
    genomes = build_genome_frame().lazy()

    corpus = (
        fph
        .join(ann, on="protein_h", how="left")
        .join(ipr, on="protein_h", how="left")
        .join(genomes, on="genome_id", how="left")
        .collect()
    )

    # classify each distinct label once (only a few thousand), then join the
    # flag back natively — avoids a per-row Python map over ~800k features.
    labels = corpus["function"].drop_nulls().unique().to_list()
    uninf_set = {f for f in labels if is_uninformative(f)}

    corpus = corpus.with_columns(
        (pl.col("function").is_not_null() & ~pl.col("function").is_in(uninf_set))
        .alias("is_informative")
    )

    # function vocabulary with support
    vocab = (
        corpus.filter(pl.col("function").is_not_null())
        .group_by("function")
        .agg(
            pl.len().alias("n_features"),
            pl.col("genome_id").n_unique().alias("n_genomes"),
            pl.col("protein_h").n_unique().alias("n_proteins"),
        )
        .with_columns(
            (~pl.col("function").is_in(uninf_set)).alias("is_informative")
        )
        .sort("n_features", descending=True)
    )
    return corpus, vocab


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    corpus, vocab = build_corpus()

    corpus.write_parquet(OUT / "corpus.parquet")
    vocab.write_parquet(OUT / "function_vocab.parquet")
    uninf = vocab.filter(~pl.col("is_informative"))["function"].sort().to_list()
    (OUT / "uninformative_labels.json").write_text(json.dumps(uninf, indent=1))

    # ── smoke report ─────────────────────────────────────────────────────────
    n_feat = corpus.height
    n_gen = corpus["genome_id"].n_unique()
    n_ann = corpus.filter(pl.col("function").is_not_null()).height
    n_inf = corpus.filter(pl.col("is_informative")).height
    n_ipr = corpus.filter(pl.col("architecture").is_not_null()).height
    n_tax = corpus.filter(pl.col("genus").is_not_null()).height
    print("── P0 corpus ingest ───────────────────────────────")
    print(f"features            {n_feat:>9,}")
    print(f"genomes             {n_gen:>9,}  (expect 180)")
    print(f"with RAST function  {n_ann:>9,}  ({n_ann/n_feat:6.1%})")
    print(f"  informative       {n_inf:>9,}  ({n_inf/n_feat:6.1%})")
    print(f"  uninformative     {n_ann-n_inf:>9,}  ({(n_ann-n_inf)/n_feat:6.1%})")
    print(f"with IPR arch       {n_ipr:>9,}  ({n_ipr/n_feat:6.1%})")
    print(f"with taxonomy       {n_tax:>9,}  ({n_tax/n_feat:6.1%})")
    print(f"distinct functions  {vocab.height:>9,}  "
          f"({vocab.filter(pl.col('is_informative')).height:,} informative)")
    print(f"uninformative labels {len(uninf):>8,}  -> uninformative_labels.json")
    print(f"\nwrote: {OUT/'corpus.parquet'}")
    print(f"       {OUT/'function_vocab.parquet'}")
    print(f"       {OUT/'uninformative_labels.json'}")
    print("\nsample uninformative labels:")
    for f in uninf[:15]:
        print("   ", f)


if __name__ == "__main__":
    main()
