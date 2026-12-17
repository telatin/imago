#!/usr/bin/env python3
"""
04_evaluate.py — Compute AUROC for TE vs non-TE separation.

Reads directories of imago TSV score files (one per sequence) and computes
the L2 norm as a scalar discriminant score, then calculates AUROC.

Usage:
  python3 04_evaluate.py results/scoreA_TE results/scoreA_nonTE --label "Exp A: all TEs"
  python3 04_evaluate.py results/scoreB_chr4_TE results/scoreB_chr4_nonTE --label "Exp B: chr4"
"""
import argparse, math, sys, struct
from pathlib import Path

def l2(values):
    return math.sqrt(sum(x*x for x in values))

def read_dir_scores(dirpath: str) -> list[float]:
    """Read all .tsv or .float files in a directory, return mean score per sequence.

    TSV format (imago score --outFmt tsv):
      header: pos<TAB><seqname>
      rows:   <int_pos><TAB><float_value>
    Returns mean of the per-position values as a single scalar.

    Float format: raw little-endian float32 sequence; returns mean.
    """
    scores = []
    d = Path(dirpath)
    # Try TSV files first
    files = list(d.glob('*.tsv'))
    if files:
        for f in files:
            try:
                lines = f.read_text().splitlines()
                vals = []
                for line in lines[1:]:  # skip header
                    parts = line.split('\t')
                    if len(parts) == 2:
                        vals.append(float(parts[1]))
                if vals:
                    # Use max (peak enrichment) as discriminant
                    scores.append(max(vals))
            except Exception:
                pass
        return scores
    # Fall back to float files
    files = list(d.glob('*.float'))
    for f in files:
        raw = f.read_bytes()
        n = len(raw) // 4
        if n == 0:
            continue
        vals = struct.unpack_from('<' + 'f' * n, raw)
        scores.append(sum(vals) / len(vals))
    return scores

def auroc(pos: list[float], neg: list[float]) -> float:
    """Wilcoxon-Mann-Whitney AUROC."""
    if not pos or not neg:
        return float('nan')
    n_pos, n_neg = len(pos), len(neg)
    wins = sum(1 for p in pos for n in neg if p > n)
    ties = sum(1 for p in pos for n in neg if p == n)
    return (wins + 0.5 * ties) / (n_pos * n_neg)

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('pos', help='Directory of positive (TE) score files')
    ap.add_argument('neg', help='Directory of negative (non-TE) score files')
    ap.add_argument('--label', default='Experiment')
    ap.add_argument('--max-pairs', type=int, default=5_000_000,
                    help='Max pos×neg pairs for AUROC (subsample if larger)')
    args = ap.parse_args()

    print(f"Reading positive scores from {args.pos}...", file=sys.stderr)
    pos_scores = read_dir_scores(args.pos)
    print(f"Reading negative scores from {args.neg}...", file=sys.stderr)
    neg_scores = read_dir_scores(args.neg)

    if not pos_scores:
        sys.exit(f"ERROR: no scores read from {args.pos}")
    if not neg_scores:
        sys.exit(f"ERROR: no scores read from {args.neg}")

    # Subsample so AUROC computation stays fast (O(n*m) pairs)
    import random; random.seed(42)
    max_per_class = int(math.sqrt(args.max_pairs))
    if len(pos_scores) > max_per_class:
        pos_scores = random.sample(pos_scores, max_per_class)
        print(f"  (subsampled positives to {max_per_class})", file=sys.stderr)
    if len(neg_scores) > max_per_class:
        neg_scores = random.sample(neg_scores, max_per_class)
        print(f"  (subsampled negatives to {max_per_class})", file=sys.stderr)

    auc = auroc(pos_scores, neg_scores)
    mean_pos = sum(pos_scores) / len(pos_scores)
    mean_neg = sum(neg_scores) / len(neg_scores)
    median = lambda x: sorted(x)[len(x)//2]

    print(f"\n{'='*60}")
    print(f"  {args.label}")
    print(f"{'='*60}")
    print(f"  Positive (TE) n:   {len(pos_scores):>8,}")
    print(f"  Negative n:        {len(neg_scores):>8,}")
    print(f"  AUROC:             {auc:>8.4f}")
    print(f"  Mean score (pos):  {mean_pos:>8.4f}")
    print(f"  Mean score (neg):  {mean_neg:>8.4f}")
    print(f"  Median score (pos):{median(pos_scores):>8.4f}")
    print(f"  Median score (neg):{median(neg_scores):>8.4f}")
    print(f"{'='*60}\n")

if __name__ == '__main__':
    main()
