#!/usr/bin/env python3
"""
Apply the symbol-aware RAST parser to ALL target features -> the multi-label RAST representation.
Output: sequence_evidence/target_rast_roles.parquet
Run:  uv run python P1_sequence_evidence/build_rast_roles.py
"""
from __future__ import annotations
import sys
from pathlib import Path
import polars as pl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from rast_annotation import parse_rast_annotation  # noqa: E402

ROOT = Path("/home/fliu/vault/inner_loop/v1")
PROC = ROOT / "data/processed"


def main():
    tgt = pl.read_csv(PROC / "annotation/target_genome_annotation.tsv", separator="\t", infer_schema_length=5000)
    rows = []
    for r in tgt.iter_rows(named=True):
        a = parse_rast_annotation(r["annotation_rast"] or "")
        rows.append({
            "feature_id": r["feature_id"],
            "protein_h": r["protein_h"],
            "rast": r["annotation_rast"],
            "rast_relation": a.relation,                       # AND / OR / SINGLE
            "rast_n_roles": len(a.roles),
            "rast_multifunctional": len(a.roles) > 1,
            "rast_role_functions": [ro.function for ro in a.roles],
            "rast_role_ecs": sorted(a.ec_set()),
            "rast_subtypes": [ro.subtype for ro in a.roles if ro.subtype],
            "rast_has_comment": a.comment is not None,
        })
    out = pl.DataFrame(rows)
    out.write_parquet(PROC / "sequence_evidence/target_rast_roles.parquet")
    print(f"RAST roles for {out.height:,} features -> target_rast_roles.parquet")
    print("relation distribution:", {d["rast_relation"]: d["len"]
          for d in out.group_by("rast_relation").len().sort("len", descending=True).to_dicts()})
    print(f"multifunctional (>1 role): {out['rast_multifunctional'].sum()} "
          f"| with subtype(=>): {out.filter(pl.col('rast_subtypes').list.len()>0).height} "
          f"| with comment: {out['rast_has_comment'].sum()}")
    print("\nmultifunctional examples:")
    with pl.Config(fmt_str_lengths=70, tbl_rows=6, tbl_cols=-1, tbl_width_chars=200):
        print(out.filter(pl.col("rast_multifunctional")).select("rast_relation", "rast_role_functions", "rast_role_ecs").head(6))


if __name__ == "__main__":
    main()
