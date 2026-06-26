#!/usr/bin/env python3
"""
Build belief records (subjective-logic opinions) for ALL target features, integrating:
  - multi-label RAST roles (symbol-aware parse)         -> rast_roles / multifunctional
  - EC-prefix collapse + InterPro specificity           -> substrate_ambiguity vs reaction_conflict
  - RB-TnSeq fitness phenotype                           -> required conditions
  - PARTIAL-AGREEMENT detection (multi-label aware)      -> a CONTEST may be a refinement, not a flip

opinion: b=support/(r+s+W), d=contradiction/(r+s+W), u=W/(r+s+W), W=2; decision = region.
Priority: manual-reannotation cases first.

Run:  uv run python belief/build_beliefs.py
"""
from __future__ import annotations
import re, hashlib
from pathlib import Path
import polars as pl

ROOT = Path("/home/fliu/vault/inner_loop/v1")
PROC = ROOT / "data/processed"
SE = PROC / "sequence_evidence"
OUT = ROOT / "belief"
W = 2.0; BASE_RATE = 0.5
EC = re.compile(r"(\d+\.\d+\.\d+\.\d+|\d+\.\d+\.\d+\.-)")
ecs = lambda s: set(EC.findall(s or ""))
ecs_l = lambda L: set().union(*[ecs(x) for x in L]) if L else set()
AMINO = set("alanine arginine asparagine aspartate cysteine glutamate glutamine glycine histidine "
            "isoleucine leucine lysine methionine phenylalanine proline serine threonine tryptophan "
            "tyrosine valine".split())
SUGAR = set("glucose fructose galactose mannose arabinose xylose ribose sucrose maltose mannitol "
            "sorbitol gluconate lactate pyruvate acetate succinate glycerol citrate fumarate malate "
            "propionate rhamnose fucose".split())
VOCAB = AMINO | SUGAR
CLASS = {"branched-chain": {"leucine", "isoleucine", "valine"},
         "aromatic": {"phenylalanine", "tyrosine", "tryptophan"}}
def sub_tok(fn):
    f = (fn or "").lower(); t = set()
    for c, m in CLASS.items():
        if c in f: t |= m
    return t | {w for w in VOCAB if w in f}

DECISION_TIER = {("CONTEST", "CONTEST_multi_agree"): 1, ("CONTEST", "CONTEST_multi_split"): 3,
                 ("CONTEST", "CONTEST_single"): 4, ("NOVEL", None): 5, ("WEAK", None): 6, ("CONFIRM", None): 7}


def main():
    d = pl.read_parquet(SE / "contest_decisions.parquet")
    # opinion
    d = d.with_columns(
        (pl.col("support") / (pl.col("support") + pl.col("contradiction") + W)).round(3).alias("b"),
        (pl.col("contradiction") / (pl.col("support") + pl.col("contradiction") + W)).round(3).alias("d"),
        (W / (pl.col("support") + pl.col("contradiction") + W)).round(3).alias("u"),
    )
    # joins: multi-label RAST, collapse/InterPro, fitness, channel alt names
    rr = pl.read_parquet(SE / "target_rast_roles.parquet").select(
        "protein_h", "rast_relation", "rast_n_roles", "rast_multifunctional", "rast_role_functions", "rast_role_ecs")
    col = pl.read_parquet(SE / "contest_collapse.parquet").select(
        "protein_h", "collapse", "ipr_specificity", "promiscuity_prone").unique("protein_h")
    fitp = pl.read_parquet(SE / "target_fitness_phenotype.parquet").select("fid", "required", "n_specific")
    kof = pl.read_parquet(SE / "target_kofam_channel.parquet").select("protein_h", "ko_name").unique("protein_h")
    clu = pl.read_parquet(PROC / "cluster_evidence/target_anchor_candidates.parquet").select(
        "protein_h", "anchor_functions").unique("protein_h")
    nb = (pl.read_csv(PROC / "neighborhood/acidovorax_3H11.neighborhood.tsv", separator="\t", infer_schema_length=6000)
          .select(pl.col("feature_id").alias("fid"), pl.col("alt_function").alias("n_alt")).unique("fid"))

    d = (d.join(rr, on="protein_h", how="left")
           .join(col, on="protein_h", how="left")
           .join(fitp, on="fid", how="left")
           .join(kof, on="protein_h", how="left").join(clu, on="protein_h", how="left").join(nb, on="fid", how="left"))

    # manual gold
    bench = pl.read_csv(ROOT / "data/annotation_benchmark2.tsv", separator="\t", infer_schema_length=3000)
    h = lambda x: hashlib.sha256(x.encode()).hexdigest() if x else None
    man = (bench.filter(pl.col("orgId") == "acidovorax_3H11")
           .with_columns(pl.col("aaseq").map_elements(h, return_dtype=pl.Utf8).alias("protein_h"))
           .select("protein_h", pl.col("reannotation").alias("manual_function")))
    d = d.join(man, on="protein_h", how="left").with_columns(pl.col("manual_function").is_not_null().alias("has_manual"))

    rows = []
    for r in d.iter_rows(named=True):
        # partial-agreement: does the contradicting alternative overlap one of RAST's roles?
        partial = None
        if r["decision"] == "CONTEST":
            alt_funcs = []
            if r["kofam_g"] and r["ko_name"]: alt_funcs.append(r["ko_name"])
            if r["cluster_g"] and r["anchor_functions"]: alt_funcs += list(r["anchor_functions"])
            if r["neighbour_g"] and r["n_alt"]: alt_funcs.append(r["n_alt"])
            rast_ec = set(r["rast_role_ecs"] or []); alt_ec = ecs(r["suggested_alt"]) | ecs_l(alt_funcs)
            rast_sub = set().union(*[sub_tok(f) for f in (r["rast_role_functions"] or [])]) if r["rast_role_functions"] else set()
            alt_sub = set().union(*[sub_tok(f) for f in alt_funcs]) if alt_funcs else set()
            overlap = bool(alt_ec & rast_ec) or bool(rast_sub & alt_sub)
            partial = "partial_refinement" if overlap else "full_contradiction"

        chain = []
        if r["cluster_g"]: chain.append("cluster:contradict(1.0)")
        if r["neighbour_g"]: chain.append("neighbour:contradict(1.0)")
        if r["pheno_bad"]: chain.append("phenotype:contradict(1.0)")
        if r["kofam_g"]: chain.append("kofam:contradict(0.5)")
        if r["trust_bad"]: chain.append("trust:contradict(0.5)")

        rows.append({
            "protein_h": r["protein_h"], "fid": r["fid"], "current_F0": r["rast"],
            "decision": r["decision"], "tier": r["tier"], "b": r["b"], "d": r["d"], "u": r["u"],
            "projected": round(r["b"] + BASE_RATE * r["u"], 3),
            "rast_relation": r["rast_relation"], "rast_n_roles": r["rast_n_roles"],
            "rast_multifunctional": r["rast_multifunctional"], "rast_role_ecs": r["rast_role_ecs"],
            "collapse": r["collapse"], "ipr_specificity": r["ipr_specificity"], "promiscuity_prone": r["promiscuity_prone"],
            "partial_agreement": partial, "suggested_alt": r["suggested_alt"],
            "fitness_required": ";".join(r["required"]) if r["required"] else None,
            "fitness_n_specific": r["n_specific"],
            "has_manual": r["has_manual"], "manual_function": r["manual_function"],
            "evidence_chain": "; ".join(chain) or "(no genuine contradiction)",
            "decision_tier": DECISION_TIER.get((r["decision"], r["tier"]), DECISION_TIER.get((r["decision"], None), 9)),
        })
    b = pl.DataFrame(rows).unique("fid", keep="first").with_columns((~pl.col("has_manual")).cast(pl.Int8).alias("_m"))
    b = b.sort(["_m", "decision_tier", "d", "b"], descending=[False, False, True, True]) \
         .with_row_index("priority_rank", offset=1).drop("_m")
    b.write_parquet(OUT / "beliefs.parquet")
    (b.filter("has_manual")
       .with_columns(pl.col("rast_role_ecs").list.join(";"))
       .write_csv(OUT / "beliefs_manual_cases.tsv", separator="\t"))

    print(f"beliefs: {b.height:,} → belief/beliefs.parquet")
    print("decisions:", {x['decision']: x['len'] for x in b.group_by('decision').len().to_dicts()})
    print(f"multifunctional RAST: {b['rast_multifunctional'].sum()}")
    contest = b.filter(pl.col("decision") == "CONTEST")
    print(f"\nCONTEST = {contest.height}; partial-agreement breakdown:")
    for x in contest.group_by("partial_agreement").len().sort("len", descending=True).to_dicts():
        print(f"  {x['len']:>3}  {x['partial_agreement']}")
    print("collapse:", {x['collapse']: x['len'] for x in contest.group_by('collapse').len().to_dicts()})
    print("\nCONTEST that are PARTIAL refinements (overlap a RAST role) — sample:")
    with pl.Config(fmt_str_lengths=40, tbl_rows=12, tbl_cols=-1, tbl_width_chars=200):
        print(contest.filter(pl.col("partial_agreement") == "partial_refinement")
              .select("current_F0", "suggested_alt", "collapse", "rast_multifunctional").head(12))


if __name__ == "__main__":
    main()
