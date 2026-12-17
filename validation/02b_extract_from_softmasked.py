#!/usr/bin/env python3
"""
02b_extract_from_softmasked.py
Extract TE (lowercase) and non-TE (uppercase) regions from a softmasked FASTA.

Softmasked convention: lowercase letters = RepeatMasker-flagged repeats (mostly TEs).

Output:
  arabidopsis/te_regions.fa     — TE windows ≥ min_len bp
  arabidopsis/nonTE_regions.fa  — non-TE windows (500 bp tiles, all-uppercase)

Usage:
  python3 02b_extract_from_softmasked.py arabidopsis/TAIR10_sm.fa.gz
"""
import gzip, sys, re, argparse
from pathlib import Path

def extract_regions(fasta_gz: str, te_fa: str, nonte_fa: str,
                    min_te_len: int = 100, nonte_win: int = 500,
                    max_nonte: int = 50_000, chroms: set = None):
    te_out   = open(te_fa,    'w')
    non_out  = open(nonte_fa, 'w')
    te_count = nonte_count = 0
    nonte_sampled = 0

    opener = gzip.open if fasta_gz.endswith('.gz') else open
    with opener(fasta_gz, 'rt') as fh:
        chrom = None
        seq_parts = []

        def process_seq(chrom, seq):
            nonlocal te_count, nonte_count, nonte_sampled
            if chroms and chrom not in chroms:
                return
            # Scan for runs of lowercase (TE) and uppercase (non-TE)
            i = 0; n = len(seq)
            while i < n:
                c = seq[i]
                if c.islower():
                    j = i
                    while j < n and seq[j].islower():
                        j += 1
                    region = seq[i:j].upper()
                    if len(region) >= min_te_len:
                        te_out.write(f">{chrom}:{i}-{j}\n")
                        # Write in 60-char lines
                        for k in range(0, len(region), 60):
                            te_out.write(region[k:k+60] + '\n')
                        te_count += 1
                    i = j
                elif c.isupper():
                    j = i
                    while j < n and seq[j].isupper():
                        j += 1
                    region = seq[i:j]
                    # Tile into nonte_win windows
                    for start in range(0, len(region) - nonte_win + 1, nonte_win):
                        if nonte_sampled >= max_nonte:
                            break
                        win = region[start:start + nonte_win]
                        if 'N' not in win and len(win) == nonte_win:
                            non_out.write(f">{chrom}:{i+start}-{i+start+nonte_win}\n")
                            for k in range(0, len(win), 60):
                                non_out.write(win[k:k+60] + '\n')
                            nonte_count += 1
                            nonte_sampled += 1
                    i = j
                else:
                    i += 1  # skip N or other

        for line in fh:
            line = line.rstrip('\n')
            if line.startswith('>'):
                if chrom is not None:
                    process_seq(chrom, ''.join(seq_parts))
                chrom = line[1:].split()[0]
                seq_parts = []
                print(f"  reading {chrom}...", file=sys.stderr)
            else:
                seq_parts.append(line)
        if chrom is not None:
            process_seq(chrom, ''.join(seq_parts))

    te_out.close(); non_out.close()
    print(f"TE sequences:     {te_count:,}", file=sys.stderr)
    print(f"Non-TE sequences: {nonte_count:,}", file=sys.stderr)

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('fasta', help='Softmasked FASTA (.fa or .fa.gz)')
    ap.add_argument('--te-out',    default='arabidopsis/te_regions.fa')
    ap.add_argument('--nonte-out', default='arabidopsis/nonTE_regions.fa')
    ap.add_argument('--min-te',    type=int, default=100,
                    help='Minimum TE region length (default: 100)')
    ap.add_argument('--win',       type=int, default=500,
                    help='Non-TE window size (default: 500)')
    ap.add_argument('--max-nonte', type=int, default=50_000,
                    help='Max non-TE windows to emit (default: 50000)')
    ap.add_argument('--chroms', default='1,2,3,4,5',
                    help='Chromosomes to include (comma-separated, default: 1,2,3,4,5)')
    args = ap.parse_args()

    chroms = set(args.chroms.split(',')) if args.chroms else None
    print(f"Extracting TE and non-TE regions from {args.fasta}...", file=sys.stderr)
    extract_regions(args.fasta, args.te_out, args.nonte_out,
                    min_te_len=args.min_te, nonte_win=args.win,
                    max_nonte=args.max_nonte, chroms=chroms)
    print("Done.", file=sys.stderr)

if __name__ == '__main__':
    main()
