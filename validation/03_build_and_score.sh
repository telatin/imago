#!/usr/bin/env bash
# 03_build_and_score.sh
# Experiment A: Self-score (train on all TEs, score all TEs → TE vs non-TE separation)
# Experiment B: Model reuse (train on chr1-3+5 TEs, score chr4 TEs and non-TE chr4 windows)
# Experiment C: Spaced vs contiguous at equal weight (def=6, undef=0 vs def=6, undef=4)
#
# Note: Ensembl chromosome names are "1","2","3","4","5"
set -euo pipefail
cd "$(dirname "$0")"

IMAGO="$(cd .. && pwd)/rea-work/imago"
DIR="arabidopsis"
RESULTS="results"
mkdir -p "$RESULTS"

DEF=6
UNDEF=4
STRAND="double"
MAXSEQS=5000  # subsample corpus; remove for full run

echo "=== Experiment A: Self-score (all TEs vs all background) ==="
MA="$DIR/matrices_A"; mkdir -p "$MA"

echo "  Building matrices from TE corpus..."
"$IMAGO" build --def "$DEF" --undef "$UNDEF" --strand "$STRAND" \
  --maxSeqs "$MAXSEQS" --seed 42 "$DIR/te_regions.fa" -o "$MA"

echo "  Scoring TE sequences..."
"$IMAGO" score "$MA" "$DIR/te_regions.fa" -o "$RESULTS/scoreA_TE.tsv" --outFmt tsv

echo "  Scoring background sequences..."
"$IMAGO" score "$MA" "$DIR/nonTE_regions.fa" -o "$RESULTS/scoreA_nonTE.tsv" --outFmt tsv

echo "  → Experiment A complete."

echo ""
echo "=== Experiment B: Model reuse (chr1+2+3+5 → chr4) ==="
# Split TE FASTA by chromosome (Ensembl: >1:start-end notation from bedtools getfasta)
for CHR in 1 2 3 4 5; do
  python3 -c "
import sys
fa_in = open('$DIR/te_regions.fa')
fa_out = open('$DIR/te_chr${CHR}.fa', 'w')
write = False
for line in fa_in:
    if line.startswith('>'):
        # bedtools nameOnly or coords: check if chr matches
        write = line.startswith('>${CHR}:') or line.startswith('>${CHR} ')
    if write:
        fa_out.write(line)
"
  echo "  chr${CHR} TE sequences: $(grep -c '^>' "$DIR/te_chr${CHR}.fa" 2>/dev/null || echo 0)"
done

# Non-TE windows for chr4 only
python3 -c "
fa_in = open('$DIR/nonTE_regions.fa')
fa_out = open('$DIR/nonTE_chr4.fa', 'w')
write = False
for line in fa_in:
    if line.startswith('>'):
        write = line.startswith('>4:') or line.startswith('>4 ')
    if write:
        fa_out.write(line)
"
echo "  chr4 non-TE sequences: $(grep -c '^>' "$DIR/nonTE_chr4.fa" 2>/dev/null || echo 0)"

MB="$DIR/matrices_B"; mkdir -p "$MB"
echo "  Building matrices from chr1+2+3+5 TEs..."
cat "$DIR/te_chr1.fa" "$DIR/te_chr2.fa" "$DIR/te_chr3.fa" "$DIR/te_chr5.fa" \
  > "$DIR/te_train.fa"

"$IMAGO" build --def "$DEF" --undef "$UNDEF" --strand "$STRAND" \
  --maxSeqs "$MAXSEQS" --seed 42 "$DIR/te_train.fa" -o "$MB"

echo "  Scoring chr4 TE sequences..."
"$IMAGO" score "$MB" "$DIR/te_chr4.fa" \
  -o "$RESULTS/scoreB_chr4_TE.tsv" --outFmt tsv

echo "  Scoring chr4 non-TE windows..."
"$IMAGO" score "$MB" "$DIR/nonTE_chr4.fa" \
  -o "$RESULTS/scoreB_chr4_nonTE.tsv" --outFmt tsv

echo "  → Experiment B complete."

echo ""
echo "=== Experiment C: Spaced (undef=4) vs contiguous (undef=0) ==="
MC="$DIR/matrices_C"; mkdir -p "$MC"
echo "  Building contiguous matrices (undef=0)..."
"$IMAGO" build --def "$DEF" --undef 0 --strand "$STRAND" \
  --maxSeqs "$MAXSEQS" --seed 42 "$DIR/te_regions.fa" -o "$MC"

echo "  Scoring TE (contiguous)..."
"$IMAGO" score "$MC" "$DIR/te_regions.fa" \
  -o "$RESULTS/scoreC_contig_TE.tsv" --outFmt tsv

echo "  Scoring non-TE (contiguous)..."
"$IMAGO" score "$MC" "$DIR/nonTE_regions.fa" \
  -o "$RESULTS/scoreC_contig_nonTE.tsv" --outFmt tsv

echo "  → Experiment C complete."

echo ""
echo "=== Results written to $RESULTS/ ==="
ls -lh "$RESULTS/"
