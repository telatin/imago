#!/usr/bin/env bash
# 01_prepare_chromosomes.sh
# Split TAIR10_genome.fa.gz into per-chromosome FASTA files.
# Ensembl Plants naming: chromosomes are "1","2","3","4","5"; also Mt, Pt
set -euo pipefail
cd "$(dirname "$0")"

GENOME="arabidopsis/TAIR10_genome.fa.gz"
OUTDIR="arabidopsis/chroms"
mkdir -p "$OUTDIR"

echo "→ Splitting genome into per-chromosome files..."
zcat "$GENOME" | awk '
  /^>/ {
    if (out) close(out)
    split($1, a, ">"); id = a[2]
    out = "'"$OUTDIR"'/" id ".fa"
    print "  writing " out > "/dev/stderr"
  }
  out { print > out }
'

echo "→ Done. Files:"
ls -lh "$OUTDIR"
