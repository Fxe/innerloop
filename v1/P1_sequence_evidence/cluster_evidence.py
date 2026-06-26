#!/usr/bin/env python3
"""
Per-cluster function entropy H(C) + curated-anchor join, for the multi-resolution
clustering (id90 / id50 / id30).  Produces the G-channel substrate:

  cluster_entropy_id{90,50,30}.parquet   per-cluster: members, H(C), purity, anchor
  target_anchor_candidates.parquet       per target protein: tightest anchored level,
                                          anchor function(s), and a seed decision class

Anchors = curated reannotation sequences inside a cluster, EXCLUDING the target
protein itself (no self-evidence / leakage).  See evidence_strategy_analysis.md §3-4.

Run:  uv run python P1_sequence_evidence/cluster_evidence.py
"""
from __future__ import annotations
import hashlib, re, json
from pathlib import Path
import polars as pl

ROOT = Path("/home/fliu/vault/inner_loop/v1")
PROC = ROOT / "data/processed"
CLUST = PROC / "protein_cluster/acido_clade_w_reannotation_set"
SRC = Path("/home/fliu/scratch/data/vault/output_staging/scripts")
OUT = PROC / "cluster_evidence"
LEVELS = [("id90", "out_id90_cluster.tsv"), ("id50", "out_id50_cluster.tsv"),
          ("id30", "out_id30_cluster.tsv")]
EC = re.compile(r"(\d+\.\d+\.\d+\.\d+)")
ec1 = lambda s: (EC.findall(s or "") or [None])[0]


def load_maps():
    # protein_h -> RAST function  (corpus + target)
    ann = pl.read_parquet(SRC / "annotation.parquet").rename({"annotation_rast": "function"}).select("protein_h", "function")
    tgt = pl.read_csv(PROC / "annotation/target_genome_annotation.tsv", separator="\t", infer_schema_length=5000)
    tgt_map = tgt.select("protein_h", pl.col("annotation_rast").alias("function"))
    amap = pl.concat([ann, tgt_map]).unique("protein_h")
    uninf = set(json.loads((PROC / "uninformative_labels.json").read_text()))
    # protein_h -> curated reannotation function  (sha256(aaseq))
    bench = pl.read_csv(ROOT / "data/annotation_benchmark2.tsv", separator="\t", infer_schema_length=3000)
    h = lambda s: hashlib.sha256(s.encode()).hexdigest() if s else None
    cur = (bench.with_columns(pl.col("aaseq").map_elements(h, return_dtype=pl.Utf8).alias("protein_h"))
           .filter(pl.col("protein_h").is_not_null())
           .select("protein_h", pl.col("reannotation").alias("curated_function"))
           .unique("protein_h"))
    target_h = set(tgt["protein_h"].to_list())
    return amap, uninf, cur, tgt, target_h


def cluster_entropy(clu: pl.DataFrame, amap, uninf, cur) -> pl.DataFrame:
    m = clu.join(amap, left_on="member", right_on="protein_h", how="left").with_columns(
        pl.col("function").is_not_null().alias("labeled"),
        (pl.col("function").is_not_null() & ~pl.col("function").is_in(uninf)).alias("inf"))
    tot = m.group_by("rep").agg(
        pl.len().alias("n_members"),
        pl.col("labeled").sum().alias("n_labeled"),
        pl.col("inf").sum().alias("n_informative"))
    # entropy over informative function distribution
    fc = m.filter("inf").group_by("rep", "function").len()
    ent = (fc.group_by("rep").agg(
                pl.col("len").sum().alias("N"),
                (pl.col("len") * pl.col("len").log(2)).sum().alias("sclog"),
                pl.col("len").max().alias("maxc"),
                pl.col("function").sort_by("len", descending=True).first().alias("top_function"),
                pl.col("function").n_unique().alias("n_distinct_func"))
             .with_columns(
                (pl.col("N").log(2) - pl.col("sclog") / pl.col("N")).round(3).alias("H_bits"),
                (pl.col("maxc") / pl.col("N")).round(3).alias("purity"))
             .select("rep", "n_distinct_func", "top_function", "H_bits", "purity"))
    # curated anchors per cluster
    anc = (clu.join(cur, left_on="member", right_on="protein_h", how="inner")
              .group_by("rep").agg(
                  pl.col("curated_function").alias("anchor_functions"),
                  pl.len().alias("n_anchors")))
    return (tot.join(ent, on="rep", how="left").join(anc, on="rep", how="left")
               .with_columns(
                   pl.col("n_anchors").fill_null(0),
                   ((pl.col("n_labeled") - pl.col("n_informative")) / pl.col("n_labeled"))
                       .round(3).alias("frac_uninformative")))


def target_candidates(level_membs: dict, ent_by_level: dict, amap, uninf, cur, tgt, target_h):
    """For each target protein, the tightest level whose cluster has a non-self anchor,
    with the cluster's entropy/purity attached so seeds can be gated."""
    tgt_rast = tgt.select("protein_h", "feature_id", pl.col("annotation_rast").alias("rast"))
    rows = []
    for lvl, clu in level_membs.items():
        m2r = clu.select("member", "rep")
        cur_in = (clu.join(cur, left_on="member", right_on="protein_h", how="inner")
                     .select("rep", pl.col("member").alias("anchor_h"), "curated_function"))
        t = (tgt_rast.join(m2r, left_on="protein_h", right_on="member", how="inner")
                     .join(cur_in, on="rep", how="inner")
                     .filter(pl.col("protein_h") != pl.col("anchor_h")))   # exclude self
        if t.height:
            g = t.group_by("protein_h", "feature_id", "rast", "rep").agg(
                pl.col("curated_function").unique().alias("anchor_functions"))
            # attach this level's cluster entropy/purity
            g = (g.join(ent_by_level[lvl].select("rep", "H_bits", "purity", "n_informative"),
                        on="rep", how="left")
                  .with_columns(pl.lit(lvl).alias("level")))
            rows.append(g)
    if not rows:
        return pl.DataFrame()
    allc = pl.concat(rows)
    order = {"id90": 0, "id50": 1, "id30": 2}
    allc = (allc.with_columns(pl.col("level").replace_strict(order).alias("_o"))
                .sort("_o").unique("protein_h", keep="first").drop("_o"))

    # seed class from RAST F0 vs anchor functions
    def seed(rast, anchors, uninf=uninf):
        if rast in uninf or rast is None:
            return "NOVEL"
        r_ec = ec1(rast)
        a_ecs = {ec1(a) for a in anchors if ec1(a)}
        if r_ec and a_ecs:
            return "CONFIRM" if r_ec in a_ecs else "CONTEST"
        # no EC to compare -> string identity check
        return "CONFIRM" if rast in set(anchors) else "REVIEW"
    allc = allc.with_columns(
        pl.struct(["rast", "anchor_functions"])
          .map_elements(lambda r: seed(r["rast"], r["anchor_functions"]), return_dtype=pl.Utf8)
          .alias("seed_class"))
    # anchor consensus: do all anchors agree on one EC? + entropy gate
    def anchor_consistent(anchors):
        ecs = {ec1(a) for a in anchors if ec1(a)}
        return len(ecs) <= 1
    allc = allc.with_columns(
        pl.col("anchor_functions").map_elements(anchor_consistent, return_dtype=pl.Boolean).alias("anchor_ec_consistent"),
        (pl.col("H_bits").fill_null(99) <= 0.5).alias("low_entropy"))
    # a candidate is "clean" when the cluster is coherent and anchors agree
    allc = allc.with_columns(
        (pl.col("seed_class").is_in(["CONTEST", "NOVEL", "CONFIRM"])
         & pl.col("low_entropy") & pl.col("anchor_ec_consistent")).alias("clean"))
    return allc


def main():
    OUT.mkdir(exist_ok=True)
    amap, uninf, cur, tgt, target_h = load_maps()
    level_membs = {lvl: pl.read_csv(CLUST / f, separator="\t", has_header=False,
                                    new_columns=["rep", "member"]) for lvl, f in LEVELS}

    print("── per-cluster entropy ──")
    ent_by_level = {}
    for lvl in ["id90", "id50", "id30"]:
        ce = cluster_entropy(level_membs[lvl], amap, uninf, cur)
        ce.write_parquet(OUT / f"cluster_entropy_{lvl}.parquet")
        ent_by_level[lvl] = ce
        multi = ce.filter(pl.col("n_informative") >= 2)
        pure = (multi["H_bits"] == 0).mean() if multi.height else 0
        anc = (ce["n_anchors"] > 0).sum()
        print(f"{lvl}: {ce.height:>7,} clusters | H=0 among multi: {pure:5.1%} "
              f"| mean H {multi['H_bits'].mean():.2f} | clusters w/ curated anchor: {anc:,}")

    print("\n── target candidates (tightest non-self anchored level, entropy-gated) ──")
    tc = target_candidates(level_membs, ent_by_level, amap, uninf, cur, tgt, target_h)
    if tc.height:
        tc.write_parquet(OUT / "target_anchor_candidates.parquet")
        print(f"target proteins with a curated anchor: {tc.height} / {tgt.height}")
        print("by level:", tc.group_by("level").len().sort("level").to_dicts())
        print("by seed class:", tc.group_by("seed_class").len().sort("len", descending=True).to_dicts())
        clean = tc.filter("clean")
        print(f"\nCLEAN (low-entropy cluster + EC-consistent anchors): {clean.height}")
        print("  clean by seed class:",
              clean.group_by("seed_class").len().sort("len", descending=True).to_dicts())
        print("\nclean CONTEST seeds (actionable reannotation hypotheses):")
        with pl.Config(fmt_str_lengths=44, tbl_rows=12, tbl_cols=-1, tbl_width_chars=210):
            print(clean.filter(pl.col("seed_class") == "CONTEST")
                    .select("level", "H_bits", "rast", "anchor_functions").head(12))
        print("\nclean NOVEL seeds (uninformative RAST → curated function):")
        with pl.Config(fmt_str_lengths=44, tbl_rows=8, tbl_cols=-1, tbl_width_chars=210):
            print(clean.filter(pl.col("seed_class") == "NOVEL")
                    .select("level", "H_bits", "rast", "anchor_functions").head(8))
    else:
        print("no target proteins share a cluster with a non-self curated anchor")


if __name__ == "__main__":
    main()
