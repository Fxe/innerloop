#!/usr/bin/env python3
"""
KOFAM strength quantile — the confidence axis for the KOFAM channel (analog of S for RAST).

For each target protein with KOFAM call K and full_sequence_score w, compute the quantile
of w within K's global GTDB score distribution (annotation/kofam/<K>.parquet). As with S,
this is a CONFIDENCE/typicality measure (orthogonal to correctness), NOT an error detector.

Its value: crossed with RAST's S on the DISAGREE proteins, it distinguishes
  strong-RAST × strong-KOFAM  (genuine conflict: promiscuity / systematic error)
  strong × weak / weak × strong (one method's call is marginal)

Run:  uv run python P1_sequence_evidence/kofam_strength.py
"""
from __future__ import annotations
from pathlib import Path
import numpy as np
import polars as pl

ROOT = Path("/home/fliu/vault/inner_loop/v1")
PROC = ROOT / "data/processed"
KOFAM = PROC / "annotation/kofam"
SE = PROC / "sequence_evidence"
MIN_SUPPORT = 30
WEAK_Q = 0.10


def build():
    t = (pl.read_csv(PROC / "annotation/target_genome_annotation_kofam.tsv", separator="\t",
                     infer_schema_length=5000)
         .with_columns(pl.col("full_sequence_score").cast(pl.Float64, strict=False).alias("w"))
         .filter(pl.col("kegg_ko").is_not_null() & (pl.col("kegg_ko") != ""))
         .select("feature_id", "protein_h", "kegg_ko", "w"))
    rows = []
    for ko, sub in t.group_by("kegg_ko"):
        ko = ko[0]
        p = KOFAM / f"{ko}.parquet"
        if not p.exists():
            rows.append(sub.with_columns(kofam_global_n=pl.lit(0), kofam_quantile=pl.lit(None, dtype=pl.Float64)))
            continue
        dist = np.sort(pl.read_parquet(p, columns=["full_sequence_score"])["full_sequence_score"].to_numpy())
        q = np.searchsorted(dist, sub["w"].to_numpy(), side="right") / dist.size
        rows.append(sub.with_columns(kofam_global_n=pl.lit(dist.size), kofam_quantile=pl.Series("kofam_quantile", q)))
    return pl.concat(rows).with_columns(
        (pl.col("kofam_global_n") >= MIN_SUPPORT).alias("kofam_supported"),
        pl.col("kegg_ko").alias("kofam_ko"))


def main():
    s = build().rename({"w": "kofam_score"})
    s.write_parquet(SE / "target_kofam_strength.parquet")
    print(f"KOFAM strength built for {s.height:,} called proteins → target_kofam_strength.parquet")
    print(f"  supported (N≥{MIN_SUPPORT}): {s['kofam_supported'].sum():,} | "
          f"quantile p10={s['kofam_quantile'].quantile(.1):.2f} p50={s['kofam_quantile'].quantile(.5):.2f} "
          f"p90={s['kofam_quantile'].quantile(.9):.2f}")

    # cross RAST-S × KOFAM-strength on the DISAGREE proteins
    contest = pl.read_parquet(SE / "target_contest_full.parquet")
    rs = pl.read_parquet(SE / "target_sequence_strength.parquet").select(
        "protein_h", pl.col("quantile").alias("rast_q"), pl.col("supported").alias("rast_sup"))
    df = (contest.join(s.select("protein_h", "kofam_quantile", "kofam_supported"), on="protein_h", how="left")
                 .join(rs, on="protein_h", how="left"))
    dis = df.filter(pl.col("status") == "DISAGREE")
    print(f"\n── RAST-strength × KOFAM-strength on {dis.height} DISAGREE proteins ──")
    both = dis.filter(pl.col("rast_sup") & pl.col("kofam_supported"))
    def cell(r):
        rs_strong = r["rast_q"] >= 0.5; kf_strong = r["kofam_quantile"] >= 0.5
        return ("strong-RAST × strong-KOFAM" if rs_strong and kf_strong else
                "strong-RAST × weak-KOFAM" if rs_strong else
                "weak-RAST × strong-KOFAM" if kf_strong else "weak × weak")
    both = both.with_columns(pl.struct(["rast_q", "kofam_quantile"]).map_elements(cell, return_dtype=pl.Utf8).alias("conflict_cell"))
    for d in both.group_by("conflict_cell").len().sort("len", descending=True).to_dicts():
        print(f"  {d['len']:>3}  {d['conflict_cell']}")
    df.write_parquet(SE / "target_contest_full.parquet")  # augment with both confidence axes
    print("\naugmented target_contest_full.parquet with rast_q + kofam_quantile")
    print("\nstrong×strong disagreements (genuine conflicts — both methods confident, different EC):")
    with pl.Config(fmt_str_lengths=34, tbl_rows=15, tbl_cols=-1, tbl_width_chars=200):
        print(both.filter(pl.col("conflict_cell") == "strong-RAST × strong-KOFAM")
              .select("rast_q", "kofam_quantile", "rast", "ko_name").sort("kofam_quantile", descending=True).head(15))


if __name__ == "__main__":
    main()
