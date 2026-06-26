#!/usr/bin/env python3
"""
Score each annotated feature in a genome based on neighbourhood likelihood.

For every feature that appears as the center of at least one genomic window
(triple or quintuple), the NeighborhoodEstimator is queried and the resulting
z-score(s) are aggregated into a single per-feature score.  Features at contig
edges or surrounded by unannotated genes receive the label 'Unscored'.

Labels
------
  High      z >=  0.0   neighbourhood at or above the per-function average
  Medium   -1.5 <= z <  0.0   within normal range, annotation plausible
  Low       z <  -1.5  OR all windows unseen   anomalous / not in corpus
  Unscored  no qualifying windows (contig edge, unannotated neighbours)

Usage
-----
  # genome data stored as GFF + chain JSON (typical local layout)
  estimate_neighborhood.py \\
      --gff   data/genomes/GB_GCA_001464865.1.gff \\
      --chain data/genomes/GB_GCA_001464865.1.chain.json \\
      --estimator estimator_acido.pkl [--output results.tsv]

  # genome data stored as ec JSON + chain JSON
  estimate_neighborhood.py \\
      --ec    GENOME.json \\
      --chain GENOME.chain.json \\
      --estimator estimator_acido.pkl [--output results.tsv]
"""
import argparse
import csv
import importlib.util
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

from modelseed_vault.gnet.genome_net import build_windows_from_edges
from modelseed_vault.gnet.conformity import ConformityScorer
from modelseed_vault.gnet.imputation import FunctionImputer

# ── label thresholds (z-score boundaries) ───────────────────────────────────
#   High    : z >= 0.0   neighbourhood at or above per-function average
#   Medium  : z in [-1.5, 0.0)   plausible, within normal range
#   Low     : z < -1.5  or all windows unseen
#   Unscored: feature has no qualifying windows

THRESHOLDS = [(0.0, 'High'), (-1.5, 'Medium')]

# RAST labels that carry no functional information — treated as equivalent to
# "unannotated" for the purpose of alternative-function selection and flagging.
UNINFORMATIVE = frozenset({'none', 'hypothetical protein', 'hypothetical protein, conserved'})

# ── alternative-function gate defaults ───────────────────────────────────────
# Validated in improved_imputation.ipynb.  Without these gates the 'better_alt'
# flag fires for essentially every uninformative gene with annotated neighbours,
# dominated by a few promiscuous hub functions.  A suggestion must clear all
# three bars to be flagged 'YES'; a probable-but-promiscuous candidate is
# downgraded to 'WEAK' (surfaced, but not treated as confident).
DEFAULT_MIN_ALT_POST = 0.30   # candidate posterior floor
DEFAULT_MIN_MARGIN   = 0.10   # alt_post must beat current_post by this much
DEFAULT_MAX_PROMISC  = 100    # distinct r2 contexts above which an alt is a hub

TIER_RANK = {
    'r2_conditional': 5,
    'r2_marginal':    4,
    'r1_joint':       3,
    'r1_independent': 2,
    'unseen':         1,
}

OUTPUT_FIELDS = [
    'feature_id', 'function', 'n_windows',
    'best_zscore', 'mean_zscore', 'best_tier', 'label',
    'current_rank', 'current_posterior',
    'alt_function', 'alt_posterior',
    'impute_tier', 'better_alt',
]


# ── annotation loaders ───────────────────────────────────────────────────────

def load_ec_json(path: Path) -> dict[str, list]:
    """Load feature_id → [genome_hash, function, ec_list] from a JSON ec file."""
    with open(path) as fh:
        return json.load(fh)


def load_gff(path: Path) -> dict[str, list]:
    """
    Parse a GFF file produced by RAST/fetch_genome into the same
    {feature_id: [None, function, None]} format used by ec JSON files.
    """
    annotation = {}
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            fields = line.split('\t')
            if len(fields) < 9:
                continue
            props = {}
            for item in fields[8].split(';'):
                if '=' in item:
                    k, v = item.split('=', 1)
                    props[k] = v
            fid = props.get('ID')
            fn  = props.get('rast', '')
            if fid:
                annotation[fid] = [None, fn, None]
    return annotation


# ── helpers ──────────────────────────────────────────────────────────────────

def _label(best_z: float, all_unseen: bool) -> str:
    if all_unseen:
        return 'Low'
    if math.isnan(best_z):
        return 'Unscored'
    for threshold, lbl in THRESHOLDS:
        if best_z >= threshold:
            return lbl
    return 'Low'


def _fit_scorer(est) -> ConformityScorer:
    """Reconstruct training windows from the estimator and fit the null model."""
    fc_adj_pairs = {
        (up, center, down): list(gset)
        for center, pairs in est._r1_joint.items()
        for (up, down), gset in pairs.items()
    }
    fc_adj_5tuples = {
        (f1, x, center, y, f2): list(gset)
        for (center, f1, f2), pairs in est._r2_joint.items()
        for (x, y), gset in pairs.items()
    }
    scorer = ConformityScorer(est, hotspot_zscore_threshold=-1.5)
    scorer.fit_null(fc_adj_pairs, fc_adj_5tuples)
    return scorer


def _build_promiscuity(imputer: FunctionImputer) -> dict:
    """
    Count, for each function, the number of distinct radius-2 context keys in
    which it appears as a candidate center.  High values mark promiscuous hub
    functions that win imputation by marginal mass rather than specific
    neighbourhood evidence (e.g. 'Mobile element protein', 'BUG/TctC ...').
    """
    promisc: dict[str, int] = defaultdict(int)
    for table in (imputer._r2_from_pair, imputer._r2_from_context):
        for cand in table.values():
            for fn in cand:
                promisc[fn] += 1
    return dict(promisc)


def _grade_alt(
    function: str,
    current_rank,
    current_post: float,
    alt_fn,
    alt_post,
    promisc: dict | None,
    min_alt_post: float,
    min_margin: float,
    max_promisc: int,
) -> str:
    """
    Grade an alternative-function suggestion as 'YES', 'WEAK', or '' (no flag).

    A suggestion is flagged only when the model already prefers something other
    than the current annotation AND the candidate clears the posterior floor and
    the margin over the current annotation.  A candidate that clears those bars
    but is a promiscuous hub is downgraded to 'WEAK'.
    """
    if alt_fn is None:
        return ''

    # model must disagree with the current annotation
    model_disagrees = (
        function in UNINFORMATIVE
        or current_rank is None
        or current_rank > 1
    )
    if not model_disagrees:
        return ''

    if alt_post is None or alt_post < min_alt_post:
        return ''
    if (alt_post - current_post) < min_margin:
        return ''

    if promisc is not None and promisc.get(alt_fn, 0) > max_promisc:
        return 'WEAK'
    return 'YES'


def _load_estimator(path: Path):
    # Replaces the legacy external io.py with the estimator's own JSON loader
    # (now part of modelseed_vault.gnet.genome_net.NeighborhoodEstimator).
    from modelseed_vault.gnet.genome_net import NeighborhoodEstimator
    return NeighborhoodEstimator.load(path)


# ── core scoring ─────────────────────────────────────────────────────────────

def _impute_row(
    imputer: FunctionImputer,
    function: str,
    best_fns: tuple,
    promisc: dict | None = None,
    min_alt_post: float = DEFAULT_MIN_ALT_POST,
    min_margin: float = DEFAULT_MIN_MARGIN,
    max_promisc: int = DEFAULT_MAX_PROMISC,
) -> dict:
    """
    Run imputation on the best window context and return the extra columns.

    best_fns is a function-name triple (up, center, down) or quintuple
    (f1, x, center, y, f2).  Returns a dict of the six imputation columns.

    The 'better_alt' column is graded 'YES' / 'WEAK' / '' by _grade_alt using
    the posterior floor, margin, and hub-promiscuity thresholds.  Pass `promisc`
    (from _build_promiscuity) to enable the hub penalty; without it, candidates
    that clear the posterior/margin bars are always 'YES'.
    """
    if len(best_fns) == 5:
        f1, up, _, down, f2 = best_fns
        imp = imputer.impute_center(upstream=up, downstream=down, f1=f1, f2=f2)
    else:
        up, _, down = best_fns
        imp = imputer.impute_center(upstream=up, downstream=down)

    if not imp.is_resolved:
        return {
            'current_rank':      '',
            'current_posterior': '',
            'alt_function':      '',
            'alt_posterior':     '',
            'impute_tier':       'unseen',
            'better_alt':        '',
        }

    current_rank = imp.rank_of(function)
    current_post = imp.prob_of(function)

    # Best alternative: top prediction that is informative (not none/hypothetical)
    # and differs from the current annotation.
    alt_fn = alt_post = None
    for fn_cand, post, *_ in imp.predictions:
        if fn_cand != function and fn_cand not in UNINFORMATIVE:
            alt_fn   = fn_cand
            alt_post = post
            break

    # Grade the suggestion: 'YES' (confident), 'WEAK' (probable but hub-dominated),
    # or '' (does not clear the posterior floor / margin, or model agrees with the
    # current annotation).
    better_alt = _grade_alt(
        function, current_rank, current_post, alt_fn, alt_post,
        promisc, min_alt_post, min_margin, max_promisc,
    )

    return {
        'current_rank':      current_rank if current_rank is not None else '',
        'current_posterior': f'{current_post:.4f}',
        'alt_function':      alt_fn or '',
        'alt_posterior':     f'{alt_post:.4f}' if alt_post is not None else '',
        'impute_tier':       imp.tier,
        'better_alt':        better_alt,
    }


def score_genome(
    feature_ec: dict,
    chain_path: Path,
    scorer: ConformityScorer,
    imputer: FunctionImputer,
    gap_filter: int | None = None,
    strand_filter: bool = True,
    min_alt_post: float = DEFAULT_MIN_ALT_POST,
    min_margin: float = DEFAULT_MIN_MARGIN,
    max_promisc: int = DEFAULT_MAX_PROMISC,
) -> list[dict]:
    """
    Score every feature in a genome and impute the best alternative function.

    Parameters
    ----------
    feature_ec : {feature_id: [_, function, _]} — from load_ec_json or load_gff
    chain_path : path to the ADJACENT_TO chain JSON
    scorer     : fitted ConformityScorer
    imputer    : FunctionImputer built from the same estimator
    min_alt_post, min_margin, max_promisc : alternative-function gate thresholds
        passed to _impute_row (see DEFAULT_* constants and _grade_alt).

    Returns a list of dicts (one per feature), sorted by best_zscore descending.
    """
    promisc = _build_promiscuity(imputer)

    with open(chain_path) as fh:
        chain = json.load(fh)

    edges = [e for e in chain if e.get('type') == 'ADJACENT_TO']
    raw_triples, raw_quintuples = build_windows_from_edges(
        edges, gap_filter=gap_filter, strand_filter=strand_filter
    )

    def fn(fid: str) -> str | None:
        v = feature_ec.get(fid)
        return v[1] if v else None

    # Store (WindowScore, fn_tuple) so we can pick the best context for imputation
    feature_windows: dict[str, list] = defaultdict(list)

    for raw in raw_triples:
        fns = tuple(fn(fid) for fid in raw)
        if None in fns:
            continue
        feature_windows[raw[1]].append((scorer.score_window(fns), fns))

    for raw in raw_quintuples:
        fns = tuple(fn(fid) for fid in raw)
        if None in fns:
            continue
        feature_windows[raw[2]].append((scorer.score_window(fns), fns))

    _empty_impute = {
        'current_rank': '', 'current_posterior': '',
        'alt_function': '', 'alt_posterior': '',
        'impute_tier': '',  'better_alt': '',
    }

    rows = []
    for fid, feat_data in feature_ec.items():
        function     = feat_data[1] if feat_data else ''
        window_pairs = feature_windows.get(fid, [])

        if not window_pairs:
            rows.append({
                'feature_id':  fid,
                'function':    function or '',
                'n_windows':   0,
                'best_zscore': '',
                'mean_zscore': '',
                'best_tier':   '',
                'label':       'Unscored',
                **_empty_impute,
            })
            continue

        windows    = [ws for ws, _ in window_pairs]
        valid_z    = [ws.zscore for ws in windows if not math.isnan(ws.zscore)]
        best_z     = max(valid_z) if valid_z else float('nan')
        mean_z     = sum(valid_z) / len(valid_z) if valid_z else float('nan')
        best_tier  = max(windows, key=lambda ws: TIER_RANK.get(ws.tier, 0)).tier
        all_unseen = all(ws.tier == 'unseen' for ws in windows)

        # Use the highest-tier window (then highest z-score) for imputation context
        best_ws, best_fns = max(
            window_pairs,
            key=lambda t: (
                TIER_RANK.get(t[0].tier, 0),
                t[0].zscore if not math.isnan(t[0].zscore) else -math.inf,
            ),
        )

        rows.append({
            'feature_id':  fid,
            'function':    function or '',
            'n_windows':   len(windows),
            'best_zscore': f'{best_z:.4f}' if not math.isnan(best_z) else '',
            'mean_zscore': f'{mean_z:.4f}' if not math.isnan(mean_z) else '',
            'best_tier':   best_tier,
            'label':       _label(best_z, all_unseen),
            **_impute_row(
                imputer, function, best_fns, promisc,
                min_alt_post=min_alt_post,
                min_margin=min_margin,
                max_promisc=max_promisc,
            ),
        })

    rows.sort(
        key=lambda r: float(r['best_zscore']) if r['best_zscore'] else -math.inf,
        reverse=True,
    )
    return rows


# ── CLI ──────────────────────────────────────────────────────────────────────

def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ann = parser.add_mutually_exclusive_group(required=True)
    ann.add_argument('--gff', type=Path,
                     help='GFF annotation file  (RAST rast= attribute)')
    ann.add_argument('--ec',  type=Path,
                     help='EC JSON file  (feature_id → [hash, function, ec])')

    parser.add_argument('--chain',      required=True, type=Path,
                        help='Adjacency chain JSON')
    parser.add_argument('--estimator',  required=True, type=Path,
                        help='Saved NeighborhoodEstimator (.pkl or .json)')
    parser.add_argument('--output',     type=Path, default=None,
                        help='Output TSV path (default: stdout)')
    parser.add_argument('--gap-filter', type=int, default=None,
                        help='Max intergenic gap (bp) allowed inside a window')
    parser.add_argument('--no-strand-filter', action='store_true',
                        help='Allow mixed-strand windows')
    parser.add_argument('--min-alt-post', type=float, default=DEFAULT_MIN_ALT_POST,
                        help='Alternative-function posterior floor for better_alt')
    parser.add_argument('--min-margin', type=float, default=DEFAULT_MIN_MARGIN,
                        help='Required margin of alt over current posterior')
    parser.add_argument('--max-promisc', type=int, default=DEFAULT_MAX_PROMISC,
                        help='Promiscuity above which an alt is downgraded to WEAK')
    args = parser.parse_args(argv)

    print('Loading estimator …', file=sys.stderr)
    est = _load_estimator(args.estimator)
    print(f'  corpus: {est.total_genomes} genomes', file=sys.stderr)

    print('Fitting null model …', file=sys.stderr)
    scorer = _fit_scorer(est)
    ns = scorer.null_stats()
    print(f'  null: mean log P = {ns["global_null_mean"]:.3f}, '
          f'std = {ns["global_null_std"]:.3f}, '
          f'per-center nulls = {ns["n_centers_with_null"]}', file=sys.stderr)

    print('Building imputation index …', file=sys.stderr)
    imputer = FunctionImputer(est)
    idx = imputer.index_stats()
    print(f'  r1 pair keys: {idx["r1_pair_keys"]:,}  '
          f'r2 context keys: {idx["r2_context_keys"]:,}', file=sys.stderr)

    ann_path = args.gff or args.ec
    print(f'Loading annotation from {ann_path.name} …', file=sys.stderr)
    feature_ec = load_gff(args.gff) if args.gff else load_ec_json(args.ec)
    print(f'  {len(feature_ec):,} features', file=sys.stderr)

    print(f'Scoring {args.chain.name} …', file=sys.stderr)
    rows = score_genome(
        feature_ec, args.chain, scorer, imputer,
        gap_filter=args.gap_filter,
        strand_filter=not args.no_strand_filter,
        min_alt_post=args.min_alt_post,
        min_margin=args.min_margin,
        max_promisc=args.max_promisc,
    )

    from collections import Counter
    counts = Counter(r['label'] for r in rows)
    total  = len(rows)
    print(f'Features scored: {total:,}', file=sys.stderr)
    for lbl in ('High', 'Medium', 'Low', 'Unscored'):
        n = counts.get(lbl, 0)
        print(f'  {lbl:<10} {n:5,}  ({100 * n / total:.1f} %)', file=sys.stderr)

    alt_counts = Counter(r['better_alt'] for r in rows)
    print(f"Alternative functions:  YES {alt_counts.get('YES', 0):,}  "
          f"WEAK {alt_counts.get('WEAK', 0):,}", file=sys.stderr)

    out = open(args.output, 'w', newline='') if args.output else sys.stdout
    writer = csv.DictWriter(out, fieldnames=OUTPUT_FIELDS, delimiter='\t')
    writer.writeheader()
    writer.writerows(rows)
    if args.output:
        out.close()
        print(f'Written → {args.output}', file=sys.stderr)


if __name__ == '__main__':
    main()
