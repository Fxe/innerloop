#!/usr/bin/env python3
"""
Fusion — combine the evidence channels into a per-protein decision with
correlation-aware weights and a uniform name-divergence guard.

Channels (each a fallible opinion with a reliability weight w_k):
  S        RAST strength quantile            confidence axis (modulator, not a vote)
  G        cluster anchor (curation)         independent corrector      w=1.0
  N        neighbourhood imputation/conformity  independent of sequence w=1.0
  KOFAM    cross-method EC                    CORRELATED with RAST       w=0.5
  T        role-trust prior                   prior only                 w=0.5

Guard (applied to G, N, KOFAM uniformly): an EC/label disagreement counts only if the
function NAMES also diverge (token Jaccard < SIM) — EC mismatch alone overcounts ~2×.

Decision classes:
  NOVEL    F0 uninformative + admissible (low-entropy) cluster anchor
  CONTEST  weighted independent contradiction >= TAU_CONTEST  (sub: T1 agree / T2 differ on alt)
  CONFIRM  positive corroboration, no genuine contradiction
  WEAK     little evidence either way (low S / silent) — review / OOD

Run:  uv run python P1_sequence_evidence/fusion.py
"""
from __future__ import annotations
import re, hashlib
from pathlib import Path
import polars as pl

ROOT = Path("/home/fliu/vault/inner_loop/v1")
PROC = ROOT / "data/processed"
SE = PROC / "sequence_evidence"

# ── weights & thresholds (tunable) ───────────────────────────────────────────
W_CLUSTER, W_NEIGHBOUR, W_KOFAM, W_TRUST, W_CONFORM = 1.0, 1.0, 0.5, 0.5, 0.5
W_PHENO = 1.0         # GSM/phenotype: independent of sequence, experimentally grounded (model-mediated)
TAU_CONTEST = 1.0     # ≥ one independent channel (cluster or neighbour); KOFAM alone (0.5) cannot flip
TAU_CONFIRM = 1.0
SIM = 0.34            # name-divergence guard: Jaccard ≥ SIM ⇒ "same function" (spurious)
STRONG_Q = 0.5

EC = re.compile(r"(\d+\.\d+\.\d+\.\d+|\d+\.\d+\.\d+\.-)")
ecs = lambda s: set(EC.findall(s or ""))
ecs_l = lambda L: set().union(*[ecs(x) for x in L]) if L else set()
STOP = set("protein putative probable family domain subunit chain ec and of the type system related".split())
def toks(s): return {w for w in re.findall(r"[a-z0-9]+", (s or "").lower()) if len(w) > 2 and w not in STOP}
def names_diverge(a, b_iter):
    ta = toks(a)
    for b in (b_iter if isinstance(b_iter, (list, tuple)) else [b_iter]):
        tb = toks(b)
        if (ta | tb) and len(ta & tb) / len(ta | tb) >= SIM:
            return False   # at least one candidate is the same function ⇒ not divergent
    return True


def load():
    kof = pl.read_parquet(SE / "target_kofam_channel.parquet").select(
        "feature_id", "protein_h", "rast", "rast_ec", "status", "ko_name", "kofam_ec")
    s = pl.read_parquet(SE / "target_sequence_strength.parquet").select(
        "protein_h", pl.col("quantile").alias("rast_q"), pl.col("supported").alias("rast_sup"))
    clu = pl.read_parquet(PROC / "cluster_evidence/target_anchor_candidates.parquet").select(
        "protein_h", "seed_class", "anchor_functions", "clean")
    nb = (pl.read_csv(PROC / "neighborhood/acidovorax_3H11.neighborhood.tsv", separator="\t", infer_schema_length=6000)
          .select(pl.col("feature_id").alias("fid"), pl.col("label").alias("n_label"),
                  pl.col("alt_function").alias("n_alt"), "better_alt")
          .unique("fid", keep="first"))
    uninf = set(__import__("json").loads((PROC / "uninformative_labels.json").read_text()))
    prio = pl.read_csv(PROC.parent / "manual_mapping_pairs_priority.tsv", separator="\t", infer_schema_length=2000)
    untrusted = set(prio.filter(pl.col("needs_equivalent_role"))["rast"].to_list())

    ph = SE / "target_phenotype_channel.parquet"
    pheno = (pl.read_parquet(ph).select("fid", "pheno_rast_wrong", "pheno_alt_source")
             if ph.exists() else pl.DataFrame({"fid": [], "pheno_rast_wrong": [], "pheno_alt_source": []}))
    df = (kof.with_columns(pl.col("feature_id").str.replace("^acidovorax_3H11:", "").alias("fid"))
             .join(s, on="protein_h", how="left")
             .join(clu.unique("protein_h", keep="first"), on="protein_h", how="left")
             .join(nb, on="fid", how="left")
             .join(pheno, on="fid", how="left")
             .unique("feature_id", keep="first"))
    return df, uninf, untrusted


def decide(df, uninf, untrusted):
    rows = []
    for r in df.iter_rows(named=True):
        rast = r["rast"]; rast_e = set(r["rast_ec"] or [])
        # ── genuine contradictions (EC differ AND names diverge) ──
        # KOFAM
        kf_e = set(r["kofam_ec"] or [])
        kof_gen = (r["status"] == "DISAGREE" and bool(rast_e) and bool(kf_e)
                   and not (rast_e & kf_e) and names_diverge(rast, r["ko_name"]))
        # cluster
        anc = r["anchor_functions"] or []
        anc_e = ecs_l(anc)
        cl_gen = (r["seed_class"] == "CONTEST" and bool(rast_e) and bool(anc_e)
                  and not (rast_e & anc_e) and names_diverge(rast, anc))
        # neighbour (better_alt) + conformity
        nalt = r["n_alt"]; nalt_e = ecs(nalt)
        nb_gen = (r["better_alt"] == "YES" and bool(nalt) and names_diverge(rast, nalt)
                  and (not (rast_e and nalt_e) or not (rast_e & nalt_e)))
        conform_low = (r["n_label"] == "Low")
        trust_bad = rast in untrusted
        pheno_bad = bool(r.get("pheno_rast_wrong"))   # GSM/phenotype: RAST reactions fail observed growth

        contra = (W_CLUSTER*cl_gen + W_NEIGHBOUR*nb_gen + W_KOFAM*kof_gen
                  + W_TRUST*trust_bad + W_CONFORM*conform_low + W_PHENO*pheno_bad)
        n_indep = int(cl_gen) + int(nb_gen) + int(kof_gen) + int(pheno_bad)

        # ── positive support for F0 ──
        support = (W_CLUSTER*(r["seed_class"] == "CONFIRM") + W_KOFAM*(r["status"] in ("AGREE", "AGREE_LENIENT"))
                   + W_NEIGHBOUR*(r["n_label"] == "High")
                   + (0.5 if (r["rast_sup"] and (r["rast_q"] or 0) >= STRONG_Q) else 0.0))

        # ── candidate alternative consensus (T1/T2) ──
        alt_sets = [s for s, on in [(kf_e, kof_gen), (anc_e, cl_gen), (nalt_e, nb_gen)] if on and s]
        common = set.intersection(*alt_sets) if len(alt_sets) >= 2 else (alt_sets[0] if alt_sets else set())
        agree_alt = bool(set.intersection(*alt_sets)) if len(alt_sets) >= 2 else None

        # ── decision ──
        rast_uninf = rast in uninf
        if rast_uninf and r["clean"] and anc:
            cls, tier = "NOVEL", None
            alt = anc[0]
        elif contra >= TAU_CONTEST:
            cls = "CONTEST"
            tier = ("CONTEST_multi_agree" if n_indep >= 2 and agree_alt else
                    "CONTEST_multi_split" if n_indep >= 2 else "CONTEST_single")
            alt = "; ".join(sorted(common)) if common else (r["ko_name"] or (anc[0] if anc else nalt) or "")
        elif support >= TAU_CONFIRM:
            cls, tier, alt = "CONFIRM", None, None
        else:
            cls, tier, alt = "WEAK", None, None

        rows.append({**{k: r[k] for k in ("fid", "protein_h", "rast")},
                     "decision": cls, "tier": tier, "contradiction": round(contra, 2),
                     "support": round(support, 2), "n_indep_genuine": n_indep,
                     "cluster_g": cl_gen, "neighbour_g": nb_gen, "kofam_g": kof_gen,
                     "trust_bad": trust_bad, "pheno_bad": pheno_bad, "suggested_alt": alt})
    return pl.DataFrame(rows)


def main():
    df, uninf, untrusted = load()
    out = decide(df, uninf, untrusted)
    out.write_parquet(SE / "contest_decisions.parquet")
    print(f"fusion decisions for {out.height:,} target proteins → contest_decisions.parquet\n")
    print("decision classes:")
    for d in out.group_by("decision").len().sort("len", descending=True).to_dicts():
        print(f"  {d['len']:>5}  {d['decision']}")
    print("\nCONTEST tiers:")
    for d in out.filter(pl.col("decision") == "CONTEST").group_by("tier").len().sort("len", descending=True).to_dicts():
        print(f"  {d['len']:>3}  {d['tier']}")
    print("\nCONTEST_multi_agree (strongest reannotation hypotheses):")
    with pl.Config(fmt_str_lengths=38, tbl_rows=20, tbl_cols=-1, tbl_width_chars=200):
        print(out.filter(pl.col("tier") == "CONTEST_multi_agree").select("rast", "suggested_alt", "contradiction"))

    # ── validation vs 62 curated (cross-channel agreement) ──
    bench = pl.read_csv(ROOT / "data/annotation_benchmark2.tsv", separator="\t", infer_schema_length=3000)
    h = lambda x: hashlib.sha256(x.encode()).hexdigest() if x else None
    acid = (bench.filter(pl.col("orgId") == "acidovorax_3H11")
            .with_columns(pl.col("aaseq").map_elements(h, return_dtype=pl.Utf8).alias("protein_h"))
            .select("protein_h", pl.col("reannotation").alias("curated")))
    kofch = pl.read_parquet(SE / "target_kofam_channel.parquet").select("protein_h", "rast_ec")
    v = (acid.join(out, on="protein_h", how="inner").join(kofch, on="protein_h", how="left"))
    def cmp(r):
        g = ecs(r["curated"])
        if not g: return "gold_no_ec"
        return "RAST_right" if (g & set(r["rast_ec"] or [])) else "RAST_wrong"
    v = v.with_columns(pl.struct(["curated", "rast_ec"]).map_elements(cmp, return_dtype=pl.Utf8).alias("vs_gold"))
    print("\n── decisions on the 62 curated genes (cross-channel agreement) ──")
    cross = (v.filter(pl.col("vs_gold") != "gold_no_ec")
             .group_by("decision", "vs_gold").len().sort(["decision", "vs_gold"]))
    print("  decision × curation (EC-comparable only):")
    for d in cross.to_dicts():
        print(f"    {d['decision']:8} {d['vs_gold']:11} {d['len']}")
    # the key cells: CONTEST should enrich RAST_wrong; CONFIRM should enrich RAST_right
    ec = v.filter(pl.col("vs_gold") != "gold_no_ec")
    conf = ec.filter(pl.col("decision") == "CONFIRM")
    cont = ec.filter(pl.col("decision") == "CONTEST")
    print(f"\n  CONFIRM: {conf.filter(pl.col('vs_gold')=='RAST_right').height}/{conf.height} agree-with-curation as RAST_right")
    print(f"  CONTEST: {cont.filter(pl.col('vs_gold')=='RAST_wrong').height}/{cont.height} agree-with-curation as RAST_wrong")


if __name__ == "__main__":
    main()
