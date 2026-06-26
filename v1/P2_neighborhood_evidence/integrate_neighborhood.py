#!/usr/bin/env python3
"""
Integrate the (hard-label v0) neighborhood evidence into the multi-channel contest.

The neighborhood channel is INDEPENDENT of the target protein's own sequence (it reads
only the functions of neighbouring genes), so it is the decisive discriminator the
sequence channels (S, KOFAM) and even the cluster channel cannot be.

Two N-signals per feature:
  n_conformity_low   : existing RAST annotation fits its neighbourhood poorly (label=Low)
  n_better_alt       : neighbourhood imputes a *different* function (better_alt=YES) -> alt_function

Fuse with S / G(cluster) / KOFAM / T and recount independent contradiction of RAST.

Run:  uv run python P2_neighborhood_evidence/integrate_neighborhood.py
"""
from __future__ import annotations
import re, hashlib
from pathlib import Path
import polars as pl

ROOT = Path("/home/fliu/vault/inner_loop/v1")
PROC = ROOT / "data/processed"
SE = PROC / "sequence_evidence"
NB = PROC / "neighborhood/acidovorax_3H11.neighborhood.tsv"
EC = re.compile(r"(\d+\.\d+\.\d+\.\d+|\d+\.\d+\.\d+\.-)")
ecs = lambda s: set(EC.findall(s or ""))
ecs_list = lambda L: set().union(*[ecs(x) for x in L]) if L else set()


def main():
    contest = pl.read_parquet(SE / "target_contest_evidence.parquet").with_columns(
        pl.col("feature_id").str.replace("^acidovorax_3H11:", "").alias("fid"))
    nb = (pl.read_csv(NB, separator="\t", infer_schema_length=6000)
          .select(pl.col("feature_id").alias("fid"), pl.col("label").alias("n_label"),
                  pl.col("alt_function").alias("n_alt"), "alt_posterior", "better_alt"))

    df = contest.join(nb, on="fid", how="left").with_columns(
        (pl.col("n_label") == "Low").alias("n_conformity_low"),
        (pl.col("better_alt") == "YES").alias("n_better_alt"),
        pl.col("n_alt").map_elements(lambda s: sorted(ecs(s)), return_dtype=pl.List(pl.Utf8)).alias("n_alt_ec"))

    # neighbourhood contradicts the RAST call when it confidently imputes a different function
    df = df.with_columns(
        (pl.col("n_better_alt") | pl.col("n_conformity_low")).fill_null(False).alias("neighbor_contradicts"))

    # independent contradiction count over the three non-S channels
    df = df.with_columns(
        (pl.col("cluster_contradicts").cast(pl.Int8).fill_null(0)
         + pl.col("kofam_contradicts").cast(pl.Int8).fill_null(0)
         + pl.col("neighbor_contradicts").cast(pl.Int8).fill_null(0)).alias("n_channels_contradict"))
    df.write_parquet(SE / "target_contest_full.parquet")

    print("── neighbourhood channel (independent of sequence) ──")
    print(f"better_alt=YES (imputes different fn): {df['n_better_alt'].sum()}")
    print(f"conformity Low (annotation anomalous): {df['n_conformity_low'].sum()}")
    print(f"neighbour contradicts RAST (either):   {df['neighbor_contradicts'].sum()}")

    print("\n── how many independent channels contradict RAST {cluster, kofam, neighbour} ──")
    for d in df.group_by("n_channels_contradict").len().sort("n_channels_contradict").to_dicts():
        print(f"  {d['n_channels_contradict']} channel(s): {d['len']:>4}")
    multi = df.filter(pl.col("n_channels_contradict") >= 2)
    print(f"\n≥2 independent channels contradict: {multi.height}")

    # pairwise overlaps
    g = lambda col: set(df.filter(pl.col(col))["fid"].to_list())
    cl, kf, nb_ = g("cluster_contradicts"), g("kofam_contradicts"), g("neighbor_contradicts")
    print(f"  cluster∩neighbour: {len(cl & nb_)} | kofam∩neighbour: {len(kf & nb_)} | "
          f"cluster∩kofam: {len(cl & kf)} | all three: {len(cl & kf & nb_)}")

    print("\n── ≥2-channel reannotation candidates (RAST vs independent evidence) ──")
    with pl.Config(fmt_str_lengths=30, tbl_rows=25, tbl_cols=-1, tbl_width_chars=230):
        print(multi.select("n_channels_contradict", "rast", "ko_name", "n_alt", "anchor_functions")
              .sort("n_channels_contradict", descending=True).head(25))

    # ── validation vs the 62 curated genes ──
    bench = pl.read_csv(ROOT / "data/annotation_benchmark2.tsv", separator="\t", infer_schema_length=3000)
    h = lambda x: hashlib.sha256(x.encode()).hexdigest() if x else None
    acid = (bench.filter(pl.col("orgId") == "acidovorax_3H11")
            .with_columns(pl.col("aaseq").map_elements(h, return_dtype=pl.Utf8).alias("protein_h"))
            .select("protein_h", pl.col("reannotation").alias("curated")))
    v = acid.join(df, on="protein_h", how="inner").with_columns(
        pl.col("curated").map_elements(lambda s: bool(ecs(s)), return_dtype=pl.Boolean).alias("gold_ec"))
    def rast_wrong(r):
        g_ = ecs(r["curated"])
        return None if not g_ else (not bool(g_ & set(r["rast_ec"])))
    v = v.with_columns(pl.struct(["curated", "rast_ec"]).map_elements(rast_wrong, return_dtype=pl.Boolean).alias("rast_wrong"))
    print("\n── validation: precision of contradiction flags vs curated gold (EC-comparable) ──")
    for name, sub in [("neighbour-only", v.filter("neighbor_contradicts")),
                      ("any 1 channel", v.filter(pl.col("n_channels_contradict") >= 1)),
                      ("≥2 channels", v.filter(pl.col("n_channels_contradict") >= 2))]:
        cmp = sub.filter(pl.col("rast_wrong").is_not_null())
        w = cmp.filter("rast_wrong").height
        print(f"  {name:16} curated∩flag={sub.height:>2}  EC-comp={cmp.height:>2}  "
              f"RAST-wrong={w}" + (f"  precision={w/cmp.height:.2f}" if cmp.height else ""))


if __name__ == "__main__":
    main()
