#!/usr/bin/env python3
"""
Specific-phenotype extractor from RB-TnSeq gene fitness, and a test of whether fitness
resolves the substrate of the `substrate_ambiguity` CONTEST cases (which homology/InterPro cannot).

Per gene we apply (an approximation of) the Fitness Browser specific-phenotype rule:
  a condition is a SPECIFIC phenotype if  |fit| > 1  AND  |fit| > p95(|fit| over the gene's
  conditions) + 0.5.  (We lack the t-statistic, so the |t|>5 clause is dropped.)
Negative fit = the gene is REQUIRED for that condition (its substrate / pathway input).

Run:  uv run python P1_sequence_evidence/fitness_phenotype.py
"""
from __future__ import annotations
import re, hashlib
from pathlib import Path
import numpy as np
import polars as pl

ROOT = Path("/home/fliu/vault/inner_loop/v1")
PROC = ROOT / "data/processed"
SE = PROC / "sequence_evidence"
FB = ROOT / "data/fitness_browser/fit_logratios_good.tsv"
META = ["locusId", "sysName", "desc", "comb"]


def parse_cond(c: str):
    body = re.sub(r"^set\S+\s+", "", c).strip()
    if body.endswith("(N)"): return body[:-3].strip(), "N"
    if body.endswith("(C)"): return body[:-3].strip(), "C"
    return body, "stress"


def build():
    fit = pl.read_csv(FB, separator="\t", infer_schema_length=4000)
    conds = [c for c in fit.columns if c not in META]
    parsed = [parse_cond(c) for c in conds]
    M = fit.select(conds).to_numpy().astype(float)            # genes x conditions (NaN where missing)
    loci = fit["locusId"].to_list()

    rows = []
    for i, locus in enumerate(loci):
        v = M[i]; af = np.abs(v)
        if np.all(np.isnan(af)):
            rows.append({"fid": locus, "n_specific": 0, "phenotypes": [], "required": []}); continue
        p95 = np.nanpercentile(af, 95)
        thr = max(1.0, p95 + 0.5)
        idx = np.where(af > thr)[0]
        idx = idx[np.argsort(-af[idx])]                       # strongest first
        phen, req = [], []
        for j in idx:
            cpd, typ = parsed[j]
            tag = f"{cpd} ({typ}): {v[j]:+.2f}"
            phen.append(tag)
            if v[j] < 0:                                       # required for this condition
                req.append({"compound": cpd, "type": typ, "fit": round(float(v[j]), 2)})
        rows.append({"fid": locus, "n_specific": len(idx), "phenotypes": phen,
                     "required": [r["compound"] for r in req],
                     "required_detail": "; ".join(p for p in phen if p.split(":")[1].strip().startswith("-"))[:200]})
    return pl.DataFrame(rows)


def main():
    ph = build()
    ph.write_parquet(SE / "target_fitness_phenotype.parquet")
    has = ph.filter(pl.col("n_specific") > 0)
    print(f"genes with fitness: {ph.height} | with >=1 specific phenotype: {has.height} "
          f"({has.height/ph.height:.0%})")

    # ── apply to the substrate_ambiguity CONTEST cases ──
    col = pl.read_parquet(SE / "contest_collapse.parquet").filter(
        (pl.col("decision") == "CONTEST") & (pl.col("collapse") == "substrate_ambiguity")).with_columns(
        pl.col("fid").str.replace("^acidovorax_3H11:", "").alias("fid2"))
    j = col.join(ph, left_on="fid2", right_on="fid", how="left")
    with_phen = j.filter(pl.col("n_specific") > 0)
    print(f"\n── substrate_ambiguity CONTEST cases: {j.height} | with a fitness phenotype: {with_phen.height} "
          f"({with_phen.height/j.height:.0%}) → fitness can speak to the substrate ──")
    with pl.Config(fmt_str_lengths=34, tbl_rows=20, tbl_cols=-1, tbl_width_chars=220):
        print(with_phen.select("rast", "suggested_alt", "required_detail").head(20))

    # ── curated validation: does the required condition match the curated substrate? ──
    bench = pl.read_csv(ROOT / "data/annotation_benchmark2.tsv", separator="\t", infer_schema_length=3000)
    h = lambda x: hashlib.sha256(x.encode()).hexdigest() if x else None
    man = bench.filter(pl.col("orgId") == "acidovorax_3H11").select(
        pl.col("locusId").alias("fid"), pl.col("reannotation").alias("manual"))
    cm = man.join(ph, on="fid", how="inner").filter(pl.col("n_specific") > 0)
    print(f"\n── curated genes with a fitness phenotype ({cm.height}/61): curated fn vs required condition ──")
    with pl.Config(fmt_str_lengths=40, tbl_rows=40, tbl_cols=-1, tbl_width_chars=210):
        print(cm.select("fid", "manual", "required_detail").sort("fid"))


if __name__ == "__main__":
    main()
