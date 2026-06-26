#!/usr/bin/env python3
"""
Resolve the substrate of `substrate_ambiguity` genes by matching their RB-TnSeq required
conditions against the substrate tokens of the candidate functions in play.

Pipeline:
  1. normalise each growth-condition compound -> canonical substrate token(s)
  2. extract substrate tokens from each candidate function name (expanding class terms,
     e.g. "branched-chain amino acid" -> {leucine, isoleucine, valine})
  3. a candidate is RESOLVED if its substrate tokens intersect the gene's required compounds

Outputs:
  data/processed/fitness/condition_compounds.tsv   (the compound reference)
  sequence_evidence/substrate_resolution.parquet   (per gene: resolved candidate / EC / evidence)
Run:  uv run python P1_sequence_evidence/fitness_substrate_resolver.py
"""
from __future__ import annotations
import re, hashlib
from pathlib import Path
import polars as pl

ROOT = Path("/home/fliu/vault/inner_loop/v1")
PROC = ROOT / "data/processed"
SE = PROC / "sequence_evidence"
EC = re.compile(r"(\d+\.\d+\.\d+\.\d+)")
ecs = lambda s: set(EC.findall(s or ""))

AMINO = {"alanine","arginine","asparagine","aspartate","cysteine","glutamate","glutamine",
         "glycine","histidine","isoleucine","leucine","lysine","methionine","phenylalanine",
         "proline","serine","threonine","tryptophan","tyrosine","valine"}
SUGAR_ACID = {"glucose","fructose","galactose","mannose","arabinose","xylose","ribose","sucrose",
              "maltose","mannitol","sorbitol","gluconate","lactate","pyruvate","acetate",
              "succinate","glycerol","citrate","fumarate","malate","propionate","xylonate",
              "arabonate","galactonate","rhamnose","fucose","trehalose","glucuronate","galacturonate"}
VOCAB = AMINO | SUGAR_ACID
SYN = {"gluconic acid":"gluconate","aspartic":"aspartate","glutamic":"glutamate",
       "d-gluconic acid":"gluconate","2-oxoglutarate":"glutamate","oxoglutarate":"glutamate"}
CLASS = {  # class term in a function name -> the substrates it covers
    "branched-chain amino acid":{"leucine","isoleucine","valine"},
    "branched-chain":{"leucine","isoleucine","valine"},
    "aromatic amino acid":{"phenylalanine","tyrosine","tryptophan"},
    "aromatic-amino-acid":{"phenylalanine","tyrosine","tryptophan"},
    "aromatic":{"phenylalanine","tyrosine","tryptophan"},
    "sulfur amino acid":{"methionine","cysteine"},
}


def norm_compound(c: str) -> set[str]:
    s = c.lower().strip()
    s = re.sub(r"\s*\([nc]\)\s*$", "", s)                       # drop (N)/(C)
    s = re.sub(r"\b[\d.]+\s*(mm|mg/ml|m|%)\b", "", s)           # drop concentrations
    s = re.sub(r"^[dl](,[dl])?-", "", s)                       # drop D-/L-/D,L-
    s = SYN.get(s.strip(), s.strip())
    toks = {w for w in VOCAB if w in s}                         # any vocab token present
    return toks


def substrate_tokens(fn: str) -> set[str]:
    f = (fn or "").lower()
    f = re.sub(r"^[dl](,[dl])?-", "", f)
    toks = set()
    for cls, members in CLASS.items():
        if cls in f:
            toks |= members
    toks |= {w for w in VOCAB if w in f}
    return toks


def main():
    OUTF = PROC / "fitness"; OUTF.mkdir(exist_ok=True)
    # ── compound reference ──
    fb = pl.read_csv(ROOT / "data/fitness_browser/fit_logratios_good.tsv", separator="\t", infer_schema_length=4000)
    conds = [c for c in fb.columns if c not in ("locusId","sysName","desc","comb")]
    ref = []
    for c in conds:
        body = re.sub(r"^set\S+\s+", "", c).strip()
        typ = "N" if body.endswith("(N)") else "C" if body.endswith("(C)") else "stress"
        ref.append({"condition": c, "compound": re.sub(r"\s*\([NC]\)$","",body), "type": typ,
                    "substrate_tokens": ";".join(sorted(norm_compound(body)))})
    pl.DataFrame(ref).write_csv(OUTF / "condition_compounds.tsv", separator="\t")

    # ── candidate functions per gene (from all channels) ──
    kof = pl.read_parquet(SE / "target_kofam_channel.parquet").select(
        "protein_h", "fid_dummy" if False else "feature_id", "rast", "ko_name", "rast_ec", "kofam_ec").unique("protein_h")
    clu = pl.read_parquet(PROC / "cluster_evidence/target_anchor_candidates.parquet").select(
        "protein_h", "anchor_functions").unique("protein_h")
    nb = (pl.read_csv(PROC / "neighborhood/acidovorax_3H11.neighborhood.tsv", separator="\t", infer_schema_length=6000)
          .select(pl.col("feature_id").alias("fid"), pl.col("alt_function").alias("n_alt")).unique("fid"))
    phen = pl.read_parquet(SE / "target_fitness_phenotype.parquet").select("fid", "required")  # required compounds list
    col = pl.read_parquet(SE / "contest_collapse.parquet").filter(
        (pl.col("decision")=="CONTEST") & (pl.col("collapse")=="substrate_ambiguity"))

    df = (col.join(kof, on="protein_h", how="left")
             .with_columns(pl.col("feature_id").str.replace("^acidovorax_3H11:","").alias("fid"))
             .join(clu, on="protein_h", how="left")
             .join(nb, on="fid", how="left")
             .join(phen, on="fid", how="left"))

    rows = []
    for r in df.iter_rows(named=True):
        req = {t for cpd in (r["required"] or []) for t in norm_compound(cpd)}   # required substrate tokens
        cands = []
        for nm in [r["rast"], r["ko_name"], r["n_alt"], *(r["anchor_functions"] or [])]:
            if nm:
                cands.append((nm, substrate_tokens(nm), ecs(nm)))
        matches = [(nm, st & req, ec) for nm, st, ec in cands if st & req]
        resolved = bool(matches and req)
        best = max(matches, key=lambda m: len(m[1]), default=None)
        rows.append({
            "fid": r["fid"], "rast": r["rast"], "suggested_alt": r["suggested_alt"],
            "required_compounds": ";".join(sorted(req)) or None,
            "resolved": resolved,
            "resolved_substrate": ";".join(sorted(best[1])) if best else None,
            "resolved_function": best[0] if best else None,
            "resolved_ec": ";".join(sorted(best[2])) if best and best[2] else None,
        })
    out = pl.DataFrame(rows)
    out.write_parquet(SE / "substrate_resolution.parquet")

    n = out.height; withphen = out.filter(pl.col("required_compounds").is_not_null()).height
    res = out.filter("resolved").height
    print(f"substrate_ambiguity cases: {n} | with fitness compounds: {withphen} | RESOLVED: {res}")
    print("\nresolved cases (candidate picked by the experiment):")
    with pl.Config(fmt_str_lengths=34, tbl_rows=40, tbl_cols=-1, tbl_width_chars=220):
        print(out.filter("resolved").select("fid","rast","required_compounds","resolved_function","resolved_ec"))

    # curated check
    bench = pl.read_csv(ROOT/"data/annotation_benchmark2.tsv", separator="\t", infer_schema_length=3000)
    h = lambda x: hashlib.sha256(x.encode()).hexdigest() if x else None
    man = bench.filter(pl.col("orgId")=="acidovorax_3H11").select(pl.col("locusId").alias("fid"), pl.col("reannotation").alias("manual"))
    cm = man.join(out.filter("resolved"), on="fid", how="inner")
    if cm.height:
        print("\ncurated substrate-ambiguity genes resolved by fitness (resolved fn vs curated):")
        with pl.Config(fmt_str_lengths=40, tbl_rows=20, tbl_cols=-1, tbl_width_chars=210):
            print(cm.select("fid","resolved_function","resolved_ec","manual"))

    # ── broad validation of the compound->substrate MAP: does the fitness compound match the
    #    CURATED function's substrate, across ALL curated genes with a phenotype? ──
    phenF = pl.read_parquet(SE / "target_fitness_phenotype.parquet").select("fid","required")
    cur = man.join(phenF, on="fid", how="inner")
    n_match = n_cmp = 0; misses = []
    for r in cur.iter_rows(named=True):
        req = {t for c in (r["required"] or []) for t in norm_compound(c)}
        cur_tok = substrate_tokens(r["manual"])
        if cur_tok and req:                     # only scorable when both name a substrate
            n_cmp += 1
            if cur_tok & req: n_match += 1
            else: misses.append((r["fid"], sorted(cur_tok), sorted(req)))
    print(f"\n── compound→substrate MAP validation (curated fn substrate vs fitness compound) ──")
    print(f"  scorable curated genes (curated fn names a substrate & has fitness compound): {n_cmp}")
    print(f"  fitness compound MATCHES curated substrate: {n_match}/{n_cmp}")
    for fid, ct, rq in misses[:6]:
        print(f"    miss {fid}: curated≈{ct} vs fitness≈{rq}")


if __name__ == "__main__":
    main()
