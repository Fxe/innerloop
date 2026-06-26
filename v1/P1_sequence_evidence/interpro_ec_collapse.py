#!/usr/bin/env python3
"""
Prototype: EC-prefix collapse + InterPro specificity, to reorganize the CONTEST queue into
  - substrate_ambiguity : candidate ECs share a 3-level reaction class (e.g. all 2.6.1.x)
                          -> homology gives the reaction CLASS; substrate deferred to phenotype
  - reaction_class_conflict : candidates span different reaction classes -> a real reannotation
and to flag promiscuity-prone proteins (generic InterPro family + high family-EC multiplicity).

Run:  uv run python P1_sequence_evidence/interpro_ec_collapse.py
"""
from __future__ import annotations
import re, hashlib
from pathlib import Path
import polars as pl

ROOT = Path("/home/fliu/vault/inner_loop/v1")
PROC = ROOT / "data/processed"
SE = PROC / "sequence_evidence"
SRC = Path("/home/fliu/scratch/data/vault/output_staging/scripts")
EC = re.compile(r"(\d+\.\d+\.\d+\.\d+)")               # complete ECs only (drop '-')
ecs = lambda s: set(EC.findall(s or ""))
ecs_l = lambda L: set().union(*[ecs(x) for x in L]) if L else set()
ec3 = lambda e: ".".join(e.split(".")[:3])
SPECIFIC = {"NCBIfam", "HAMAP", "PIRSF"}              # function-specific signature sources
FAM_MULT_PROMISC = 3                                   # >=3 distinct ECs in a family => promiscuity-prone


def main():
    dec = pl.read_parquet(SE / "contest_decisions.parquet")
    kof = pl.read_parquet(SE / "target_kofam_channel.parquet").select(
        "protein_h", "rast_ec", "kofam_ec").unique("protein_h", keep="first")
    clu = pl.read_parquet(PROC / "cluster_evidence/target_anchor_candidates.parquet").select(
        "protein_h", "anchor_functions").unique("protein_h", keep="first")
    nb = (pl.read_csv(PROC / "neighborhood/acidovorax_3H11.neighborhood.tsv", separator="\t", infer_schema_length=6000)
          .select(pl.col("feature_id").alias("fid"), pl.col("alt_function").alias("n_alt"), "better_alt")
          .unique("fid", keep="first"))
    ipr = pl.read_parquet(SRC / "protein_ipr_map.parquet").select(
        "protein_h", "repr_ipr", "repr_source", "repr_ipr_name")

    # family-EC multiplicity: distinct complete ECs per InterPro family across the corpus
    corpus = pl.read_parquet(PROC / "corpus.parquet").select("protein_h", "function")
    fam = (corpus.join(ipr.select("protein_h", "repr_ipr"), on="protein_h", how="inner")
                 .with_columns(pl.col("function").map_elements(lambda s: sorted(ecs(s)), return_dtype=pl.List(pl.Utf8)).alias("ec"))
                 .explode("ec").drop_nulls("ec")
                 .group_by("repr_ipr").agg(pl.col("ec").n_unique().alias("family_ec_mult")))

    df = (dec.join(kof, on="protein_h", how="left").join(clu, on="protein_h", how="left")
             .join(nb, on="fid", how="left").join(ipr, on="protein_h", how="left")
             .join(fam, on="repr_ipr", how="left"))

    def row(r):
        cand = set(r["rast_ec"] or []) | set(r["kofam_ec"] or []) | ecs_l(r["anchor_functions"]) | ecs(r["n_alt"])
        cls = {ec3(e) for e in cand}
        collapse = ("no_ec" if not cls else "substrate_ambiguity" if len(cls) == 1 else "reaction_class_conflict")
        spec = ("specific" if r["repr_source"] in SPECIFIC else "generic" if r["repr_source"] == "Pfam" else "none")
        promisc = (spec == "generic") and ((r["family_ec_mult"] or 0) >= FAM_MULT_PROMISC)
        return {"candidate_ec": sorted(cand), "reaction_classes": sorted(cls), "n_reaction_class": len(cls),
                "collapse": collapse, "ipr_name": r["repr_ipr_name"],
                "ipr_specificity": spec, "promiscuity_prone": promisc}
    extra = pl.DataFrame([row(r) for r in df.iter_rows(named=True)])
    df = pl.concat([df, extra], how="horizontal")
    df.write_parquet(SE / "contest_collapse.parquet")

    contest = df.filter(pl.col("decision") == "CONTEST")
    print(f"CONTEST proteins: {contest.height}")
    print("\n── EC-prefix collapse of CONTEST ──")
    for d in contest.group_by("collapse").len().sort("len", descending=True).to_dicts():
        print(f"  {d['len']:>3}  {d['collapse']}")
    print("\n── reorganized by tier × collapse ──")
    piv = contest.group_by("tier", "collapse").len().sort(["tier", "len"], descending=[False, True])
    for d in piv.to_dicts():
        print(f"  {d['tier'] or 'single':22} {d['collapse']:24} {d['len']}")

    print("\n── InterPro specificity of CONTEST proteins ──")
    for d in contest.group_by("ipr_specificity").len().sort("len", descending=True).to_dicts():
        print(f"  {d['len']:>3}  {d['ipr_specificity']}")
    print(f"  promiscuity-prone (generic family + EC-mult≥{FAM_MULT_PROMISC}): {contest['promiscuity_prone'].sum()}")
    print(f"  substrate_ambiguity ∩ promiscuity-prone: "
          f"{contest.filter((pl.col('collapse')=='substrate_ambiguity') & pl.col('promiscuity_prone')).height}")

    # validation against curated genes
    bench = pl.read_csv(ROOT / "data/annotation_benchmark2.tsv", separator="\t", infer_schema_length=3000)
    h = lambda x: hashlib.sha256(x.encode()).hexdigest() if x else None
    man = (bench.filter(pl.col("orgId") == "acidovorax_3H11")
           .with_columns(pl.col("aaseq").map_elements(h, return_dtype=pl.Utf8).alias("protein_h"))
           .select("protein_h", pl.col("reannotation").alias("manual")))
    cm = man.join(contest, on="protein_h", how="inner")
    print(f"\n── curated CONTEST genes ({cm.height}) reorganized ──")
    with pl.Config(fmt_str_lengths=30, tbl_rows=30, tbl_cols=-1, tbl_width_chars=210):
        print(cm.select("collapse", "ipr_specificity", "rast", "suggested_alt", "manual", "ipr_name").sort("collapse"))


if __name__ == "__main__":
    main()
