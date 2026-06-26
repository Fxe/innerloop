#!/usr/bin/env python3
"""
Generate a per-feature EVIDENCE DAG (JSON) reconstructing the full chain of reasoning
that leads to the belief/decision, for review and v1 evaluation.

Node types : source | transform | channel | fusion | decision
Edge kinds : derives | corroborate | contradict | confidence | undercut | silent
The DAG is faithful to fusion.py: support/contradiction components are recomputed from the
raw channel fields and sum to the stored totals.

Output     : belief/evidence_dags/<feature>.json (one per feature) + catalog.tsv
Scope      : manual-curated features by default; pass `all` to do the whole genome.
Run        : uv run python belief/build_evidence_dags.py [all]
"""
from __future__ import annotations
import sys, re, json, hashlib
from pathlib import Path
import polars as pl

ROOT = Path("/home/fliu/vault/inner_loop/v1")
PROC = ROOT / "data/processed"
SE = PROC / "sequence_evidence"
OUT = ROOT / "data/processed/evidence_dag"
W = 2.0; BASE_RATE = 0.5; STRONG_Q = 0.5; SIM = 0.34
EC = re.compile(r"(\d+\.\d+\.\d+\.\d+|\d+\.\d+\.\d+\.-)")
ecs = lambda s: sorted(set(EC.findall(s or "")))
STOP = set("protein putative probable family domain subunit chain ec and of the type system related".split())
toks = lambda s: {w for w in re.findall(r"[a-z0-9]+", (s or "").lower()) if len(w) > 2 and w not in STOP}
def jacc(a, b):
    ta, tb = toks(a), toks(b)
    return round(len(ta & tb) / len(ta | tb), 2) if (ta | tb) else 0.0


def load():
    dec = pl.read_parquet(SE / "contest_decisions.parquet")
    kof = pl.read_parquet(SE / "target_kofam_channel.parquet").select(
        "protein_h", "rast_ec", "status", "ko_name", "kofam_ec").unique("protein_h", keep="first")
    s = pl.read_parquet(SE / "target_sequence_strength.parquet").select(
        "protein_h", pl.col("quantile").alias("s_q"), pl.col("supported").alias("s_sup"),
        pl.col("global_n").alias("s_n"), pl.col("w0"))
    kq = pl.read_parquet(SE / "target_kofam_strength.parquet").select(
        "protein_h", "kofam_quantile", "kofam_ko", "kofam_score").unique("protein_h", keep="first")
    clu = pl.read_parquet(PROC / "cluster_evidence/target_anchor_candidates.parquet").select(
        "protein_h", "seed_class", "anchor_functions", "H_bits", "level").unique("protein_h", keep="first")
    nb = (pl.read_csv(PROC / "neighborhood/acidovorax_3H11.neighborhood.tsv", separator="\t", infer_schema_length=6000)
          .select(pl.col("feature_id").alias("fid"), pl.col("label").alias("n_label"),
                  pl.col("alt_function").alias("n_alt"), "alt_posterior", "better_alt").unique("fid", keep="first"))
    ph = pl.read_parquet(SE / "target_phenotype_channel.parquet").select(
        "fid", "pheno_rast_wrong", "pheno_alt_source", "pheno_n_wrong")
    bench = pl.read_csv(ROOT / "data/annotation_benchmark2.tsv", separator="\t", infer_schema_length=3000)
    h = lambda x: hashlib.sha256(x.encode()).hexdigest() if x else None
    man = (bench.filter(pl.col("orgId") == "acidovorax_3H11")
           .with_columns(pl.col("aaseq").map_elements(h, return_dtype=pl.Utf8).alias("protein_h"))
           .select("protein_h", pl.col("reannotation").alias("manual_function")))
    prio = pl.read_csv(ROOT / "data/manual_mapping_pairs_priority.tsv", separator="\t", infer_schema_length=2000)
    untrusted = dict(zip(prio.filter(pl.col("needs_equivalent_role"))["rast"].to_list(),
                         prio.filter(pl.col("needs_equivalent_role"))["man_ec"].to_list()))
    df = (dec.join(kof, on="protein_h", how="left").join(s, on="protein_h", how="left")
             .join(kq, on="protein_h", how="left").join(clu, on="protein_h", how="left")
             .join(nb, on="fid", how="left").join(ph, on="fid", how="left")
             .join(man, on="protein_h", how="left"))
    return df, untrusted


def build_dag(r: dict, untrusted: dict) -> dict:
    nodes, edges = [], []
    def N(nid, ntype, **kw): nodes.append({"id": nid, "type": ntype, **kw}); return nid
    def E(f, t, kind, **kw): edges.append({"from": f, "to": t, "kind": kind, **kw})

    rast = r["rast"]; rast_ec = r["rast_ec"] or []
    N("src.rast", "source", label="RAST annotation", value=rast)
    N("xf.rast_ec", "transform", op="ec_extract", inputs=["src.rast"], output=rast_ec)
    E("src.rast", "xf.rast_ec", "derives")

    support_terms, contra_terms = [], []  # (channel_node, weight)

    # ── S — confidence axis ──
    if r["s_sup"]:
        N("src.whc", "source", label="RAST weighted_hit_count", value=r["w0"])
        N("xf.s_q", "transform", op="gtdb_quantile", inputs=["src.whc"], ref="GTDB_dist[F0]",
          output=round(r["s_q"], 3), params={"global_n": r["s_n"]})
        strong = r["s_q"] >= STRONG_Q
        N("chan.S", "channel", channel="S", role="confidence", value="strong" if strong else "weak")
        E("src.whc", "xf.s_q", "derives"); E("xf.s_q", "chan.S", "derives")
        E("chan.S", "fusion", "confidence")
        if strong:
            support_terms.append(("chan.S", 0.5))

    # ── KOFAM ──
    if r["kofam_ko"] is not None:
        N("src.kofam", "source", label="KOFAM KO", value=r["kofam_ko"])
        N("xf.ko2ec", "transform", op="ko2ec", inputs=["src.kofam"], ref="KEGG_109.1",
          output=r["kofam_ec"] or [], value=r["ko_name"])
        E("src.kofam", "xf.ko2ec", "derives")
        if r["kofam_quantile"] is not None:
            N("xf.kofam_q", "transform", op="gtdb_quantile", inputs=["src.kofam"], ref="GTDB_dist[KO]",
              output=round(r["kofam_quantile"], 3))
            E("src.kofam", "xf.kofam_q", "derives")
        st = r["status"]
        if st == "DISAGREE":
            j = jacc(rast, r["ko_name"]); genuine = j < SIM
            N("guard.name_kofam", "transform", op="name_divergence", inputs=["src.rast", "xf.ko2ec"],
              output={"jaccard": j, "genuine": genuine})
            N("chan.KOFAM", "channel", channel="KOFAM", vote="contradict" if genuine else "spurious",
              weight=0.5, target=r["kofam_ec"])
            E("xf.ko2ec", "chan.KOFAM", "derives")
            E("guard.name_kofam", "chan.KOFAM", "undercut", effect="pass" if genuine else "block")
            if genuine:
                E("chan.KOFAM", "fusion", "contradict", weight=0.5); contra_terms.append(("chan.KOFAM", 0.5))
        elif st in ("AGREE", "AGREE_LENIENT"):
            N("chan.KOFAM", "channel", channel="KOFAM", vote="corroborate", weight=0.5)
            E("xf.ko2ec", "chan.KOFAM", "derives"); E("chan.KOFAM", "fusion", "corroborate", weight=0.5)
            support_terms.append(("chan.KOFAM", 0.5))
        else:
            N("chan.KOFAM", "channel", channel="KOFAM", vote=st.lower())
            E("xf.ko2ec", "chan.KOFAM", "derives")
    else:
        N("chan.KOFAM", "channel", channel="KOFAM", vote="silent")
        E("chan.KOFAM", "fusion", "silent")

    # ── G — cluster ──
    anc = r["anchor_functions"]
    if anc is not None:
        N("src.cluster", "source", label=f"cluster {r['level']}", value={"anchors": list(anc), "H_bits": r["H_bits"]})
        seed = r["seed_class"]
        anc_e = sorted(set().union(*[set(ecs(a)) for a in anc])) if anc else []
        if seed == "CONTEST":
            j = max((jacc(rast, a) for a in anc), default=0.0)  # genuine only if ALL anchors diverge (matches fusion)
            disjoint = bool(rast_ec) and bool(anc_e) and not (set(rast_ec) & set(anc_e))
            genuine = (j < SIM) and disjoint
            # entropy is recorded for review but does NOT gate the vote in v1 fusion
            N("guard.entropy", "transform", op="entropy_gate", inputs=["src.cluster"],
              output={"H_bits": r["H_bits"], "admissible": (r["H_bits"] or 9) <= 0.5}, gating=False)
            N("guard.name_g", "transform", op="name_divergence", inputs=["src.rast", "src.cluster"],
              output={"jaccard": j, "genuine": genuine})
            N("chan.G", "channel", channel="G", vote="contradict" if genuine else "spurious", weight=1.0, target=anc_e)
            E("src.cluster", "guard.entropy", "report"); E("src.cluster", "guard.name_g", "derives")
            E("guard.name_g", "chan.G", "undercut", effect="pass" if genuine else "block")
            if genuine:
                E("chan.G", "fusion", "contradict", weight=1.0); contra_terms.append(("chan.G", 1.0))
        elif seed == "CONFIRM":
            N("chan.G", "channel", channel="G", vote="corroborate", weight=1.0)
            E("src.cluster", "chan.G", "derives"); E("chan.G", "fusion", "corroborate", weight=1.0)
            support_terms.append(("chan.G", 1.0))
        else:
            N("chan.G", "channel", channel="G", vote=str(seed).lower())
            E("src.cluster", "chan.G", "derives")
    else:
        N("chan.G", "channel", channel="G", vote="silent"); E("chan.G", "fusion", "silent")

    # ── N — neighbourhood (conformity and imputation are INDEPENDENT, additive signals) ──
    if r["n_label"] is not None:
        N("src.neighbour", "source", label="neighbourhood", value={"label": r["n_label"], "alt": r["n_alt"],
                                                                    "better_alt": r["better_alt"]})
        # conformity: how well F0 fits its neighbourhood
        if r["n_label"] == "High":
            N("chan.N.conf", "channel", channel="N", role="conformity", vote="corroborate", weight=1.0)
            E("src.neighbour", "chan.N.conf", "derives"); E("chan.N.conf", "fusion", "corroborate", weight=1.0)
            support_terms.append(("chan.N.conf", 1.0))
        elif r["n_label"] == "Low":
            N("chan.N.conf", "channel", channel="N", role="conformity", vote="anomalous", weight=0.5)
            E("src.neighbour", "chan.N.conf", "derives"); E("chan.N.conf", "fusion", "contradict", weight=0.5)
            contra_terms.append(("chan.N.conf", 0.5))
        # imputation: neighbourhood proposes a different function
        if r["better_alt"] == "YES" and r["n_alt"]:
            j = jacc(rast, r["n_alt"]); nalt_e = ecs(r["n_alt"])
            ec_ok = (not rast_ec) or (not nalt_e) or not (set(rast_ec) & set(nalt_e))
            genuine = (j < SIM) and ec_ok
            N("guard.name_nb", "transform", op="name_divergence", inputs=["src.rast", "src.neighbour"],
              output={"jaccard": j, "genuine": genuine})
            N("chan.N.imp", "channel", channel="N", role="imputation",
              vote="contradict" if genuine else "spurious", weight=1.0, target=nalt_e or r["n_alt"])
            E("src.neighbour", "guard.name_nb", "derives"); E("guard.name_nb", "chan.N.imp", "undercut",
              effect="pass" if genuine else "block")
            if genuine:
                E("chan.N.imp", "fusion", "contradict", weight=1.0); contra_terms.append(("chan.N.imp", 1.0))
    else:
        N("chan.N", "channel", channel="N", vote="unscored"); E("chan.N", "fusion", "silent")

    # ── P — phenotype/GSM ──
    if r["pheno_rast_wrong"]:
        N("src.pheno", "source", label="GSM phenotype", value={"n_media_wrong": r["pheno_n_wrong"],
                                                                "right_source": r["pheno_alt_source"]})
        N("chan.P", "channel", channel="P", vote="contradict", weight=1.0, target=r["pheno_alt_source"])
        E("src.pheno", "chan.P", "derives"); E("chan.P", "fusion", "contradict", weight=1.0)
        contra_terms.append(("chan.P", 1.0))

    # ── T — role trust ──
    if rast in untrusted:
        N("src.trust", "source", label="trust table", value={"untrusted_role": rast, "directed_alt": untrusted[rast]})
        N("chan.T", "channel", channel="T", vote="contradict", weight=0.5, target=untrusted[rast])
        E("src.trust", "chan.T", "derives"); E("chan.T", "fusion", "contradict", weight=0.5)
        contra_terms.append(("chan.T", 0.5))

    # ── fusion + opinion + decision ──
    support = round(sum(w for _, w in support_terms), 3)
    contra = round(sum(w for _, w in contra_terms), 3)
    denom = support + contra + W
    b, d, u = round(support / denom, 3), round(contra / denom, 3), round(W / denom, 3)
    N("fusion", "fusion", support=support, contradiction=contra, W=W,
      support_from=[n for n, _ in support_terms], contradiction_from=[n for n, _ in contra_terms])
    N("decision", "decision", **{"class": r["decision"], "tier": r["tier"], "suggested_alt": r["suggested_alt"],
                                 "opinion": {"belief": b, "disbelief": d, "uncertainty": u,
                                             "projected": round(b + BASE_RATE * u, 3)}})
    E("fusion", "decision", "derives")

    return {
        "feature_id": r["fid"], "protein_h": r["protein_h"], "genome": "acidovorax_3H11",
        "decision": {"class": r["decision"], "tier": r["tier"], "suggested_alt": r["suggested_alt"]},
        "opinion": {"belief": b, "disbelief": d, "uncertainty": u, "base_rate": BASE_RATE,
                    "projected": round(b + BASE_RATE * u, 3)},
        "manual": {"has_manual": r["manual_function"] is not None, "function": r["manual_function"]},
        "consistency_check": {"recomputed_support": support, "stored_support": round(r["support"], 3),
                              "recomputed_contradiction": contra, "stored_contradiction": round(r["contradiction"], 3)},
        "nodes": nodes, "edges": edges,
    }


def main():
    do_all = len(sys.argv) > 1 and sys.argv[1] == "all"
    df, untrusted = load()
    if not do_all:
        df = df.filter(pl.col("manual_function").is_not_null())
    OUT.mkdir(parents=True, exist_ok=True)
    catalog = []
    mism = 0
    for r in df.iter_rows(named=True):
        dag = build_dag(r, untrusted)
        (OUT / f"{r['fid']}.json").write_text(json.dumps(dag, indent=2))
        c = dag["consistency_check"]
        ok = abs(c["recomputed_support"] - c["stored_support"]) < 0.01 and \
             abs(c["recomputed_contradiction"] - c["stored_contradiction"]) < 0.01
        mism += (not ok)
        catalog.append({"feature_id": r["fid"], "decision": r["decision"], "tier": r["tier"],
                        "current_F0": r["rast"], "manual_function": r["manual_function"] or "",
                        "suggested_alt": r["suggested_alt"] or "",
                        "has_manual": r["manual_function"] is not None,
                        "belief": dag["opinion"]["belief"], "disbelief": dag["opinion"]["disbelief"],
                        "uncertainty": dag["opinion"]["uncertainty"], "n_nodes": len(dag["nodes"]),
                        "n_edges": len(dag["edges"]), "consistent": ok, "file": f"{r['fid']}.json"})
    pl.DataFrame(catalog).write_csv(OUT / "_catalog.tsv", separator="\t")
    print(f"wrote {len(catalog)} evidence DAGs → data/processed/evidence_dag/  (+ _catalog.tsv)")
    print(f"fusion consistency (recomputed == stored): {len(catalog)-mism}/{len(catalog)} OK")


if __name__ == "__main__":
    main()
