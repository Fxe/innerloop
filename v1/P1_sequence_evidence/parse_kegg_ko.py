#!/usr/bin/env python3
"""
Parse the KEGG KO flat-files (v109.1) into a KO → {function, EC} table.

For each K*.txt the header carries:
  ENTRY   K00001                      KO
  NAME    alcohol dehydrogenase [EC:1.1.1.1]
We extract the KO id, the clean function name (EC stripped), and the EC list
([EC:2.5.1.54 5.4.99.5] -> ["2.5.1.54","5.4.99.5"]; "-" placeholders kept).

Output → data/processed/kegg/ko2ec.{parquet,tsv}
Run:  uv run python P1_sequence_evidence/parse_kegg_ko.py
"""
from __future__ import annotations
import re, subprocess
from pathlib import Path
import polars as pl

KO_DIR = Path("/scratch/fliu/data/biodb/kegg/109.1/ko")
OUT = Path("/home/fliu/vault/inner_loop/v1/data/processed/kegg")
EC_BRACKET = re.compile(r"\[EC:([^\]]+)\]")
# grep line: /path/K02696.txt:NAME        photosystem I subunit VIII
LINE = re.compile(r"/(K\d+)\.txt:NAME\s+(.*)$")


def grep_names() -> list[tuple[str, str]]:
    """One fast pass over all KO files: (ko_id from filename, NAME content)."""
    out = subprocess.run(["grep", "-RH", "^NAME ", str(KO_DIR)],
                         capture_output=True, text=True).stdout
    rows = []
    for line in out.splitlines():
        m = LINE.search(line)
        if m:
            rows.append((m.group(1), m.group(2).strip()))
    return rows


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for ko, name in grep_names():
        m = EC_BRACKET.search(name)
        ecs = m.group(1).split() if m else []
        clean = EC_BRACKET.sub("", name).strip()
        rows.append({
            "kegg_ko": ko,
            "ko_name": clean,
            "ec_list": ecs,
            "ec_primary": ecs[0] if ecs else None,
            "n_ec": len(ecs),
            "is_enzyme": len(ecs) > 0,
        })
    df = pl.DataFrame(rows)
    df.write_parquet(OUT / "ko2ec.parquet")
    df.drop("ec_list").write_csv(OUT / "ko2ec.tsv", separator="\t")

    n = df.height
    enz = df["is_enzyme"].sum()
    complete = df.filter(pl.col("ec_primary").is_not_null()
                         & ~pl.col("ec_primary").str.contains(r"-")).height
    print(f"parsed KOs: {n:,}")
    print(f"  enzymatic (≥1 EC): {enz:,} ({enz/n:.0%})  | non-enzyme: {n-enz:,}")
    print(f"  with a COMPLETE primary EC (no '-'): {complete:,}")
    print(f"  multi-EC KOs: {(df['n_ec']>1).sum():,}")
    print(f"\nwrote {OUT/'ko2ec.parquet'} and ko2ec.tsv")
    print(df.filter(pl.col("is_enzyme")).head(4).select("kegg_ko","ko_name","ec_list").to_dicts())

    # coverage against the target genome's KOFAM calls
    tgt = pl.read_csv("/home/fliu/vault/inner_loop/v1/data/processed/annotation/"
                      "target_genome_annotation_kofam.tsv", separator="\t", infer_schema_length=5000)
    called = tgt.filter(pl.col("kegg_ko").is_not_null() & (pl.col("kegg_ko") != ""))
    kos = called.select("kegg_ko").unique()
    mapped = kos.join(df, on="kegg_ko", how="left")
    print(f"\ntarget KOFAM coverage:")
    print(f"  distinct target KOs: {kos.height:,}")
    print(f"  found in KEGG table: {mapped.filter(pl.col('ko_name').is_not_null()).height:,}")
    print(f"  with an EC:          {mapped.filter(pl.col('is_enzyme')).height:,} "
          f"({mapped['is_enzyme'].fill_null(False).mean():.0%} of target KOs)")


if __name__ == "__main__":
    main()
