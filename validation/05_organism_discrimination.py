#!/usr/bin/env python3
"""
05_organism_discrimination.py
Tile genomes into 1000 bp windows for organism discrimination experiments.

Usage:
  python3 05_organism_discrimination.py \
    arabidopsis/TAIR10_sm.fa.gz \
    ecoli_K12.fa.gz \
    --win 1000 --seed 42 --n-train 2000 --n-test 1000
"""
import gzip, sys, random, argparse
from pathlib import Path

def tile_genome(fasta_path: str, win: int, chroms=None, max_windows=None) -> list[tuple[str,str]]:
    """Return list of (name, sequence) windows from genome."""
    windows = []
    opener = gzip.open if fasta_path.endswith('.gz') else open
    with opener(fasta_path, 'rt') as fh:
        chrom = None; seq_parts = []
        def process(chrom, seq):
            if chroms and chrom not in chroms:
                return
            for start in range(0, len(seq) - win + 1, win):
                s = seq[start:start+win].upper()
                if 'N' not in s:
                    windows.append((f"{chrom}:{start}-{start+win}", s))
        for line in fh:
            line = line.rstrip()
            if line.startswith('>'):
                if chrom: process(chrom, ''.join(seq_parts))
                chrom = line[1:].split()[0]; seq_parts = []
                print(f"  tiling {chrom}...", file=sys.stderr)
            else:
                seq_parts.append(line)
        if chrom: process(chrom, ''.join(seq_parts))
    if max_windows and len(windows) > max_windows:
        random.shuffle(windows)
        windows = windows[:max_windows]
    return windows

def write_fasta(windows: list[tuple[str,str]], path: str):
    with open(path, 'w') as f:
        for name, seq in windows:
            f.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                f.write(seq[i:i+60] + '\n')

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('arabidopsis_fa', help='Arabidopsis genome FASTA (gz ok)')
    ap.add_argument('ecoli_fa',       help='E. coli genome FASTA (gz ok)')
    ap.add_argument('--win',     type=int, default=1000, help='Window size (default: 1000)')
    ap.add_argument('--seed',    type=int, default=42)
    ap.add_argument('--n-train', type=int, default=2000, help='Windows for training (chr1)')
    ap.add_argument('--n-test',  type=int, default=1000, help='Windows for test (chr2 and E. coli)')
    args = ap.parse_args()

    random.seed(args.seed)
    out = Path('arabidopsis')
    out.mkdir(exist_ok=True)

    print("→ Tiling Arabidopsis chr1 (training)...", file=sys.stderr)
    at_train = tile_genome(args.arabidopsis_fa, args.win, chroms={'1'}, max_windows=args.n_train)
    write_fasta(at_train, str(out / 'at_train.fa'))
    print(f"  {len(at_train)} windows written to at_train.fa", file=sys.stderr)

    print("→ Tiling Arabidopsis chr2 (test, positive)...", file=sys.stderr)
    at_test = tile_genome(args.arabidopsis_fa, args.win, chroms={'2'}, max_windows=args.n_test)
    write_fasta(at_test, str(out / 'at_test_chr2.fa'))
    print(f"  {len(at_test)} windows written to at_test_chr2.fa", file=sys.stderr)

    print("→ Tiling E. coli (test, negative)...", file=sys.stderr)
    ec_test = tile_genome(args.ecoli_fa, args.win, max_windows=args.n_test)
    write_fasta(ec_test, str(out / 'ecoli_test.fa'))
    print(f"  {len(ec_test)} windows written to ecoli_test.fa", file=sys.stderr)

    print("Done.", file=sys.stderr)

if __name__ == '__main__':
    main()
