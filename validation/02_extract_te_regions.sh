#!/usr/bin/env bash
# 02_extract_te_regions.sh
# Extract TE regions from Ensembl GFF3 and create:
#   arabidopsis/te_regions.fa   — TE sequences (foreground)
#   arabidopsis/nonTE_regions.fa — non-TE 500 bp windows (background)
# Requires: bedtools, samtools faidx (or python3 fallback)
set -euo pipefail
cd "$(dirname "$0")"

GFF="arabidopsis/TAIR10.gff3.gz"
GENOME_GZ="arabidopsis/TAIR10_genome.fa.gz"
GENOME_FA="arabidopsis/genome.fa"
TEFA="arabidopsis/te_regions.fa"
NON_TE_FA="arabidopsis/nonTE_regions.fa"

echo "→ Decompressing genome (needed for bedtools faidx)..."
if [[ ! -f "$GENOME_FA" ]]; then
  zcat "$GENOME_GZ" > "$GENOME_FA"
fi

echo "→ Indexing genome..."
if [[ ! -f "${GENOME_FA}.fai" ]]; then
  samtools faidx "$GENOME_FA"
fi

echo "→ Extracting TE BED from GFF3..."
# Ensembl GFF3: transposable_element feature type, chr names are numbers (1-5, Mt, Pt)
# Keep only nuclear chromosomes 1-5
zcat "$GFF" | awk '
  !/^#/ && $3 ~ /transposable_element/ && $1 ~ /^[1-5]$/ {
    printf "%s\t%d\t%d\t%s\n", $1, $2-1, $3, $3
  }
' | sort -k1,1 -k2,2n > arabidopsis/te.bed

COUNT=$(wc -l < arabidopsis/te.bed)
echo "  TE regions: $COUNT"

if [[ "$COUNT" -eq 0 ]]; then
  echo "  WARNING: no TEs found with 'transposable_element' feature type."
  echo "  Trying broader match (transposable_element_gene, repeat_region)..."
  zcat "$GFF" | awk '
    !/^#/ && ($3 ~ /transposable/ || $3 ~ /repeat_region/) && $1 ~ /^[1-5]$/ {
      printf "%s\t%d\t%d\t%s\n", $1, $2-1, $3, $3
    }
  ' | sort -k1,1 -k2,2n > arabidopsis/te.bed
  echo "  TE regions (broad): $(wc -l < arabidopsis/te.bed)"
fi

echo "→ Extracting TE sequences with bedtools..."
bedtools getfasta -fi "$GENOME_FA" -bed arabidopsis/te.bed \
  -fo "$TEFA" -nameOnly

echo "  TE FASTA sequences: $(grep -c '^>' "$TEFA")"

echo "→ Building genome chrom sizes..."
cut -f1,2 "${GENOME_FA}.fai" | awk '$1 ~ /^[1-5]$/' > arabidopsis/chrom.sizes

echo "→ Extracting non-TE 500 bp windows (background)..."
bedtools complement -i arabidopsis/te.bed -g arabidopsis/chrom.sizes | \
  bedtools makewindows -b - -w 500 -s 500 | \
  awk '$3-$2 == 500' | \
  bedtools getfasta -fi "$GENOME_FA" -bed - \
  -fo "$NON_TE_FA" -nameOnly

echo "  Background FASTA sequences: $(grep -c '^>' "$NON_TE_FA")"
echo "→ Done."
