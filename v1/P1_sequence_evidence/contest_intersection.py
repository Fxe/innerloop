#!/usr/bin/env python3
"""
Fuse the independent sequence channels into one per-protein contest table and find
the strongest reannotation hypotheses: proteins where RAST is contradicted by BOTH
the KOFAM channel and the cluster-anchor channel.

Strength tiers:
  T1  RAST contradicted by KOFAM AND cluster, and the two AGREE on the alternative EC
  T2  RAST contradicted by both, but they suggest different alternatives
  T3  RAST contradicted by one independent channel only

Output → sequence_evidence/target_contest_evidence.parquet
Run:  uv run python P1_sequence_evidence/contest_intersection.py
"""
from __future__ import annotations
import re, hashlib
from pathlib import Path
import polars as pl

ROOT = Path("/home/fliu/vault/inner_loop/v1")
PROC = ROOT / "data/processed"
SE = PROC / "sequence_evidence"
EC = re.compile(r"(\d+\.\d+\.\d+\.\d+|\d+\.\d+\.\d+\.-)")
ecs = lambda s: set(EC.findall(s or ""))
ecs_list = lambda L: set().union(*[ecs(x) for x in L]) if L else set()


def main():
    kof = pl.read_parquet(SE / "target_kofam_channel.parquet").select(
        "protein_id" if False else "protein_h", "feature_id", "rast", "rast_ec",
        "status", "ko_name", "kofam_ec")
    s = pl.read_parquet(SE / "target_sequence_strength.parquet").select(
        "protein_h", "quantile", "supported")
    clu = pl.read_parquet(PROC / "cluster_evidence/target_anchor_candidates.parquet").select(
        "protein_h", "seed_class", "anchor_functions", "clean", "level", "H_bits")

    df = (kof.join(s, on="protein_h", how="left")
             .join(clu, on="protein_h", how="left"))

    df = df.with_columns(
        (pl.col("status") == "DISAGREE").alias("kofam_contradicts"),
        (pl.col("seed_class") == "CONTEST").alias("cluster_contradicts"),
        (pl.col("supported") & (pl.col("quantile") >= 0.5)).fill_null(False).alias("rast_strong"),
    )

    # do KOFAM's EC and the cluster anchor's EC point to the SAME alternative?
    def agree_alt(r):
        if not (r["kofam_contradicts"] and r["cluster_contradicts"]):
            return None
        return bool(ecs_list(r["kofam_ec"]) & ecs_list(r["anchor_functions"]))
    df = df.with_columns(
        pl.struct(["kofam_contradicts", "cluster_contradicts", "kofam_ec", "anchor_functions"])
          .map_elements(agree_alt, return_dtype=pl.Boolean).alias("alts_agree"))

    def tier(r):
        both = r["kofam_contradicts"] and r["cluster_contradicts"]
        if both and r["alts_agree"]:   return "T1_both_agree_alt"
        if both:                       return "T2_both_diff_alt"
        if r["kofam_contradicts"] or r["cluster_contradicts"]: return "T3_single_channel"
        return None
    df = df.with_columns(
        pl.struct(["kofam_contradicts", "cluster_contradicts", "alts_agree"])
          .map_elements(tier, return_dtype=pl.Utf8).alias("contest_tier"))
    df.write_parquet(SE / "target_contest_evidence.parquet")

    print("── independent-channel contradiction of RAST ──")
    print(f"KOFAM contradicts (DISAGREE):       {df['kofam_contradicts'].sum()}")
    print(f"  ...with strong RAST hit:          {(df['kofam_contradicts'] & df['rast_strong']).sum()}")
    print(f"cluster contradicts (CONTEST):      {df['cluster_contradicts'].sum()}")
    print(f"\nINTERSECTION (both contradict RAST): {(df['kofam_contradicts'] & df['cluster_contradicts']).sum()}")
    for d in df.filter(pl.col("contest_tier").is_not_null()).group_by("contest_tier").len().sort("contest_tier").to_dicts():
        print(f"  {d['len']:>3}  {d['contest_tier']}")

    both = df.filter(pl.col("kofam_contradicts") & pl.col("cluster_contradicts"))
    print("\n── double-flagged proteins (RAST vs KOFAM & cluster) ──")
    with pl.Config(fmt_str_lengths=34, tbl_rows=30, tbl_cols=-1, tbl_width_chars=220):
        print(both.select("contest_tier", "rast", "ko_name", "anchor_functions").sort("contest_tier"))

    # validation vs the 62 curated genes: does the double flag find real RAST errors?
    bench = pl.read_csv(ROOT / "data/annotation_benchmark2.tsv", separator="\t", infer_schema_length=3000)
    h = lambda x: hashlib.sha256(x.encode()).hexdigest() if x else None
    acid = (bench.filter(pl.col("orgId") == "acidovorax_3H11")
            .with_columns(pl.col("aaseq").map_elements(h, return_dtype=pl.Utf8).alias("protein_h"))
            .select("protein_h", pl.col("reannotation").alias("curated")))
    v = acid.join(df, on="protein_h", how="inner").with_columns(
        pl.col("curated").map_elements(lambda s: bool(ecs(s)), return_dtype=pl.Boolean).alias("gold_has_ec"))
    def gold_cmp(r):
        g = ecs(r["curated"])
        if not g: return "gold_no_ec"
        return "RAST_wrong (gold≠rast)" if not (g & set(r["rast_ec"])) else "RAST_right"
    v = v.with_columns(pl.struct(["curated", "rast_ec"]).map_elements(gold_cmp, return_dtype=pl.Utf8).alias("gold"))
    print("\n── validation: are flagged proteins really RAST errors (per curated gold)? ──")
    for flag, sub in [("KOFAM-contradict", v.filter("kofam_contradicts")),
                      ("cluster-CONTEST", v.filter("cluster_contradicts")),
                      ("BOTH (intersection)", v.filter(pl.col("kofam_contradicts") & pl.col("cluster_contradicts")))]:
        cmp = sub.filter(pl.col("gold") != "gold_no_ec")
        wrong = cmp.filter(pl.col("gold").str.starts_with("RAST_wrong")).height
        print(f"  {flag:22} curated∩flag={sub.height:>2}  EC-comparable={cmp.height:>2}  "
              f"RAST-wrong={wrong}  (precision {wrong}/{cmp.height})" if cmp.height else
              f"  {flag:22} curated∩flag={sub.height:>2}  EC-comparable=0")


if __name__ == "__main__":
    main()
