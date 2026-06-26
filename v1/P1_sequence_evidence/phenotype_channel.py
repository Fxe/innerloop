#!/usr/bin/env python3
"""
Phenotype / GSM channel — an independent verdict on annotation correctness grounded in
the genome-scale model + observed growth phenotypes (RB-TnSeq-derived gene×media essentiality).

For each gene×media (carbon source), the GSM workup records which annotation SOURCES predict
the gene-essentiality outcome right vs wrong vs the experimental phenotype
(`metabolic_modeling/flagged_gene_media.tsv`). We aggregate per gene:
  pheno_rast_wrong : RAST is phenotype-wrong in >=1 media and not net-right
  pheno_alt_source : which source(s) are right when RAST is wrong (the suggested fix)

This is independent of sequence / cluster / neighbour — it tests whether the annotation's
reactions reproduce the observed metabolic phenotype.

Run:  uv run python P1_sequence_evidence/phenotype_channel.py
"""
from __future__ import annotations
from collections import Counter
from pathlib import Path
import polars as pl

ROOT = Path("/home/fliu/vault/inner_loop/v1")
PROC = ROOT / "data/processed"
MM = PROC / "metabolic_modeling"
SE = PROC / "sequence_evidence"
RAST = {"RAST_theseed_org_vault", "RAST_berdl"}


def build():
    fg = pl.read_csv(MM / "flagged_gene_media.tsv", separator="\t", infer_schema_length=5000)
    rows = []
    for gene, sub in fg.group_by("gene"):
        gene = gene[0]
        n_wrong = n_right = 0
        alt = Counter()
        for r in sub.iter_rows(named=True):
            w = set((r["wrong_only"] or "").split(";"))
            rt = set((r["right_only"] or "").split(";"))
            if w & RAST:
                n_wrong += 1
                for s in rt:
                    if s and s not in RAST:
                        alt[s] += 1
            if rt & RAST:
                n_right += 1
        rows.append({
            "fid": gene, "pheno_n_wrong": n_wrong, "pheno_n_right": n_right,
            "pheno_rast_wrong": n_wrong > 0 and n_wrong >= n_right,
            "pheno_alt_source": ";".join(s for s, _ in alt.most_common(3)) or None,
        })
    return pl.DataFrame(rows)


def main():
    ph = build()
    ph.write_parquet(SE / "target_phenotype_channel.parquet")
    flagged = ph.filter(pl.col("pheno_rast_wrong"))
    print(f"phenotype channel: {ph.height} flagged genes | RAST phenotype-WRONG: {flagged.height}\n")

    # gene descriptions (RAST vs the winning source) for the flagged genes
    dump = pl.read_csv(MM / "acidovorax_3H11_annotation_reactions_dump.tsv", separator="\t", infer_schema_length=8000)
    print("── RAST phenotype-wrong genes: RAST desc vs phenotype-right source ──")
    for r in flagged.sort("pheno_n_wrong", descending=True).iter_rows(named=True):
        g = r["fid"]
        rast_desc = dump.filter((pl.col("gene") == g) & pl.col("source").is_in(list(RAST)))["description"].head(1).to_list()
        alt_src = (r["pheno_alt_source"] or "").split(";")[0]
        alt_desc = dump.filter((pl.col("gene") == g) & (pl.col("source") == alt_src))["description"].head(1).to_list()
        print(f"  {g}: RAST={rast_desc[0] if rast_desc else '?'!r}")
        print(f"        →[{alt_src}] {alt_desc[0] if alt_desc else '?'!r}  (wrong×{r['pheno_n_wrong']}, right×{r['pheno_n_right']})")

    # overlap with the sequence-fusion decisions — does phenotype catch CONFIRM-misses?
    dec = pl.read_parquet(SE / "contest_decisions.parquet").select("fid", "decision", "tier")
    j = flagged.join(dec, on="fid", how="left")
    print("\n── what the SEQUENCE fusion decided for the phenotype-wrong genes ──")
    for d in j.group_by("decision").len().sort("len", descending=True).to_dicts():
        print(f"  {d['len']:>2}  {d['decision']}")
    miss = j.filter(pl.col("decision").is_in(["CONFIRM", "WEAK"]))
    print(f"\n  phenotype catches {miss.height} genes the sequence channels did NOT contest "
          f"(CONFIRM/WEAK) → orthogonal recall: {miss['fid'].to_list()}")


if __name__ == "__main__":
    main()
