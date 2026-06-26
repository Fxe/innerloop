#!/usr/bin/env python3
"""
KOFAM channel — an independent second opinion on the target genome's function calls.

Per target protein: compare KOFAM's EC (kegg_ko -> ko2ec) against RAST's EC (F0).
  AGREE      both have EC, share >=1 EC
  DISAGREE   both have EC, disjoint            <- the independent-contradiction signal
  KOFAM_SILENT   no KO call
  KOFAM_NOEC     KO present but non-enzyme (no EC to compare)
  RAST_NOEC      RAST has no EC
  NO_EC          neither has an EC

Validation = cross-channel AGREEMENT on the 62 curated genes (curation is a strong but
fallible channel; we do not treat it as truth). We also cross KOFAM with the S-channel
(RAST strength) to expose the "confidently wrong" cell.

Run:  uv run python P1_sequence_evidence/kofam_channel.py
"""
from __future__ import annotations
import re, hashlib
from pathlib import Path
import polars as pl

ROOT = Path("/home/fliu/vault/inner_loop/v1")
PROC = ROOT / "data/processed"
OUT = PROC / "sequence_evidence"
EC = re.compile(r"(\d+\.\d+\.\d+\.\d+|\d+\.\d+\.\d+\.-)")
def rast_ecs(s): return set(EC.findall(s or ""))
def lenient(ecs): return {".".join(e.split(".")[:3]) for e in ecs}   # 3-level sub-subclass


def build():
    rast = (pl.read_csv(PROC / "annotation/target_genome_annotation.tsv", separator="\t",
                        infer_schema_length=5000)
            .select("feature_id", "protein_h", pl.col("annotation_rast").alias("rast")))
    kof = (pl.read_csv(PROC / "annotation/target_genome_annotation_kofam.tsv", separator="\t",
                       infer_schema_length=5000)
           .select("feature_id", "kegg_ko", "full_sequence_score", "full_sequence_evalue"))
    ko2ec = pl.read_parquet(PROC / "kegg/ko2ec.parquet").select("kegg_ko", "ko_name", "ec_list")

    df = (rast.join(kof, on="feature_id", how="left")
              .with_columns(pl.when(pl.col("kegg_ko") == "").then(None).otherwise(pl.col("kegg_ko")).alias("kegg_ko"))
              .join(ko2ec, on="kegg_ko", how="left"))

    df = df.with_columns(
        pl.col("rast").map_elements(lambda s: sorted(rast_ecs(s)), return_dtype=pl.List(pl.Utf8)).alias("rast_ec"),
        pl.col("ec_list").fill_null([]).alias("kofam_ec"))

    def status(r):
        re_, ke = set(r["rast_ec"]), set(r["kofam_ec"])
        if r["kegg_ko"] is None:                return "KOFAM_SILENT"
        if not ke:                              return "KOFAM_NOEC"
        if not re_:                             return "RAST_NOEC"
        if re_ & ke:                            return "AGREE"
        if lenient(re_) & lenient(ke):          return "AGREE_LENIENT"
        return "DISAGREE"
    df = df.with_columns(
        pl.struct(["rast_ec", "kofam_ec", "kegg_ko"]).map_elements(status, return_dtype=pl.Utf8).alias("status"))
    return df


def main():
    OUT.mkdir(exist_ok=True)
    df = build()
    df.write_parquet(OUT / "target_kofam_channel.parquet")
    print(f"KOFAM channel built for {df.height:,} target proteins → target_kofam_channel.parquet\n")
    print("status distribution:")
    for d in df.group_by("status").len().sort("len", descending=True).to_dicts():
        print(f"  {d['len']:>5}  {d['status']}")
    comparable = df.filter(pl.col("status").is_in(["AGREE", "AGREE_LENIENT", "DISAGREE"]))
    ag = comparable.filter(pl.col("status") != "DISAGREE").height
    print(f"\nEC-comparable (both have EC): {comparable.height:,} | "
          f"agree {ag:,} ({ag/comparable.height:.0%}) | disagree {comparable.height-ag:,}")

    # cross with S-channel strength: the "confidently wrong" cell
    s = pl.read_parquet(OUT / "target_sequence_strength.parquet").select("protein_h", "quantile", "supported")
    x = df.join(s, on="protein_h", how="left").filter(pl.col("status") == "DISAGREE")
    strong = x.filter(pl.col("supported") & (pl.col("quantile") >= 0.5)).height
    print(f"\nDISAGREE + strong RAST hit (q≥0.5) = 'confidently-wrong' candidates: {strong}")

    # ── validation: cross-channel agreement on the 62 curated genes ──
    bench = pl.read_csv(ROOT / "data/annotation_benchmark2.tsv", separator="\t", infer_schema_length=3000)
    h = lambda s: hashlib.sha256(s.encode()).hexdigest() if s else None
    acid = (bench.filter(pl.col("orgId") == "acidovorax_3H11")
            .with_columns(pl.col("aaseq").map_elements(h, return_dtype=pl.Utf8).alias("protein_h"))
            .select("protein_h", pl.col("reannotation").alias("curated")))
    j = acid.join(df, on="protein_h", how="left").with_columns(
        pl.col("curated").map_elements(lambda s: sorted(rast_ecs(s)), return_dtype=pl.List(pl.Utf8)).alias("gold_ec"))

    def who_matches(r):
        g = set(r["gold_ec"])
        if not g: return "gold_no_ec"
        re_, ke = set(r["rast_ec"]), set(r["kofam_ec"])
        rm, km = bool(g & re_), bool(g & ke)
        return {(True, True): "both_match", (True, False): "rast_only",
                (False, True): "KOFAM_only (corrects RAST)", (False, False): "neither"}[(rm, km)]
    j = j.with_columns(pl.struct(["gold_ec", "rast_ec", "kofam_ec"]).map_elements(who_matches, return_dtype=pl.Utf8).alias("vs_gold"))
    print("\n── validation on 62 curated genes: which channel matches gold ──")
    cmp = j.filter(pl.col("vs_gold") != "gold_no_ec")
    for d in j.group_by("vs_gold").len().sort("len", descending=True).to_dicts():
        print(f"  {d['len']:>3}  {d['vs_gold']}")
    print(f"\n  (EC-comparable curated genes: {cmp.height})")
    print("\n  cases where KOFAM matches gold but RAST does not (independent correction):")
    with pl.Config(fmt_str_lengths=40, tbl_rows=15, tbl_cols=-1, tbl_width_chars=200):
        print(j.filter(pl.col("vs_gold").str.starts_with("KOFAM_only"))
                .select("status", "rast", "ko_name", "curated"))


if __name__ == "__main__":
    main()
