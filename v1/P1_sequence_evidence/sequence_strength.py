#!/usr/bin/env python3
"""
S-channel — sequence-strength evidence for the target genome.

For each target protein with RAST call F0 and weighted_hit_count w0, compute the
QUANTILE of w0 within F0's global GTDB score distribution (annotation/rast/<sha>.parquet).
Low quantile = the protein is a weak example of the function RAST assigned it.

Then VALIDATE "weak => wrong" on the 62 curated Acidovorax genes (the strength
quantile is an uncertainty signal over positives only; it must be shown to enrich
for RAST errors before it is trusted as evidence).

Run:  uv run python P1_sequence_evidence/sequence_strength.py
"""
from __future__ import annotations
import hashlib, re
from pathlib import Path
import numpy as np
import polars as pl

ROOT = Path("/home/fliu/vault/inner_loop/v1")
PROC = ROOT / "data/processed"
RAST = PROC / "annotation/rast"
OUT = PROC / "sequence_evidence"
MIN_SUPPORT = 30          # below this global-N the quantile is unreliable
WEAK_Q = 0.10             # quantile threshold for the "weak" flag
sha = lambda s: hashlib.sha256(s.encode()).hexdigest()
ec = re.compile(r"(\d+\.\d+\.\d+\.\d+)")
ecs = lambda s: set(ec.findall(s or ""))


def build_strength() -> pl.DataFrame:
    tgt = (pl.read_csv(PROC / "annotation/target_genome_annotation.tsv", separator="\t",
                       infer_schema_length=5000)
           .with_columns(pl.col("tannotation_rast_weighted_hit_count").cast(pl.Float64, strict=False).alias("w0"))
           .select("feature_id", "protein_h", pl.col("annotation_rast").alias("rast"), "w0"))

    rows = []
    for fn, sub in tgt.group_by("rast"):
        fn = fn[0]
        p = RAST / f"{sha(fn)}.parquet"
        if not p.exists():
            rows.append(sub.with_columns(global_n=pl.lit(0), quantile=pl.lit(None, dtype=pl.Float64)))
            continue
        dist = np.sort(pl.read_parquet(p, columns=["weighted_hit_count"])["weighted_hit_count"].to_numpy())
        n = dist.size
        q = np.searchsorted(dist, sub["w0"].to_numpy(), side="right") / n
        rows.append(sub.with_columns(global_n=pl.lit(n), quantile=pl.Series("quantile", q)))

    s = pl.concat(rows).with_columns(
        (pl.col("global_n") >= MIN_SUPPORT).alias("supported"),
        (pl.col("quantile").is_not_null() & (pl.col("quantile") < WEAK_Q)
         & (pl.col("global_n") >= MIN_SUPPORT)).alias("weak"))
    return s


def validate(s: pl.DataFrame):
    # 62 curated Acidovorax genes: protein_h -> gold function
    bench = pl.read_csv(ROOT / "data/annotation_benchmark2.tsv", separator="\t", infer_schema_length=3000)
    h = lambda x: hashlib.sha256(x.encode()).hexdigest() if x else None
    acid = (bench.filter(pl.col("orgId") == "acidovorax_3H11")
            .with_columns(pl.col("aaseq").map_elements(h, return_dtype=pl.Utf8).alias("protein_h"))
            .select("protein_h", pl.col("reannotation").alias("curated")))
    j = acid.join(s, on="protein_h", how="left")

    def cmp(r):
        g, rast = ecs(r["curated"]), ecs(r["rast"] or "")
        if not g or not rast:
            return "no_ec"
        return "rast_right" if (g & rast) else "rast_wrong"
    j = j.with_columns(pl.struct(["curated", "rast"]).map_elements(cmp, return_dtype=pl.Utf8).alias("rast_status"))

    cmpbl = j.filter((pl.col("rast_status") != "no_ec") & pl.col("supported"))
    print("── S-channel validation on curated Acidovorax genes ──")
    print(f"curated genes: {acid.height} | with supported quantile: {j.filter('supported').height} "
          f"| EC-comparable & supported: {cmpbl.height}")
    for st in ["rast_right", "rast_wrong"]:
        d = cmpbl.filter(pl.col("rast_status") == st)["quantile"]
        if d.len():
            print(f"  {st:11} n={d.len():>2}  median q={d.median():.3f}  "
                  f"mean q={d.mean():.3f}  frac weak(<{WEAK_Q})={(d<WEAK_Q).mean():.2f}")
    # does low quantile rank wrong above right? (AUC of (1-quantile) predicting wrong)
    right = cmpbl.filter(pl.col("rast_status") == "rast_right")["quantile"].to_numpy()
    wrong = cmpbl.filter(pl.col("rast_status") == "rast_wrong")["quantile"].to_numpy()
    if right.size and wrong.size:
        auc = sum((wr < ri) + 0.5 * (wr == ri) for wr in wrong for ri in right) / (right.size * wrong.size)
        print(f"  AUC(low-quantile ⇒ rast_wrong) = {auc:.3f}   (0.5 = no signal, 1.0 = perfect)")
    print("\n  rast_wrong genes (quantile, should be low):")
    with pl.Config(fmt_str_lengths=40, tbl_rows=20, tbl_cols=-1, tbl_width_chars=200):
        print(cmpbl.filter(pl.col("rast_status") == "rast_wrong")
                .select("quantile", "global_n", "rast", "curated").sort("quantile"))
    return j


def main():
    OUT.mkdir(exist_ok=True)
    s = build_strength()
    s.write_parquet(OUT / "target_sequence_strength.parquet")
    tot = s.height
    print(f"S-channel built for {tot:,} target proteins → target_sequence_strength.parquet")
    print(f"  supported (global_n≥{MIN_SUPPORT}): {s['supported'].sum():,} "
          f"| weak flag: {s['weak'].sum():,} | no distribution: {(s['global_n']==0).sum():,}")
    print(f"  quantile percentiles: p10={s['quantile'].quantile(.1):.2f} "
          f"p50={s['quantile'].quantile(.5):.2f} p90={s['quantile'].quantile(.9):.2f}\n")
    validate(s)


if __name__ == "__main__":
    main()
