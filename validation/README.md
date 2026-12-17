# Validation experiments

Biological validation of imago spaced-word frequency matrices.

## Organism discrimination (Arabidopsis vs E. coli)

**Data**: TAIR10 Arabidopsis genome (Ensembl Plants release 60) and E. coli K-12 MG1655 (NCBI GCF_000005845.2).

**Protocol**: tile genomes into 1000 bp windows, build imago model on Arabidopsis chr1, score Arabidopsis chr2 (positive) and E. coli (negative).

| def | undef | patterns | AUROC |
|-----|-------|----------|-------|
| 6   | 0 (contiguous) | 1 | 0.627 |
| 6   | 2     | 3        | 0.830 |
| 6   | 4     | 6        | 0.846 |
| 6   | 6     | 10       | 0.872 |
| 6   | 8     | 15       | 0.881 |

**Key finding**: spaced words substantially outperform contiguous 6-mers (AUROC 0.846 vs 0.627 at equal defined-position count). Longer gaps improve discrimination by capturing longer-range compositional signals.

**Model reuse**: model trained on chr1+2+3+5 scores chr4 (held-out chromosome) vs E. coli with AUROC 0.840 — essentially identical to the full-genome model (0.846), confirming that imago models generalise across chromosomes.

## Scripts

| script | description |
|--------|-------------|
| `01_prepare_chromosomes.sh` | split genome FASTA into per-chromosome files |
| `02_extract_te_regions.sh` | extract TE BED from GFF3 (requires bedtools) |
| `02b_extract_from_softmasked.py` | extract TE / non-TE windows from softmasked FASTA |
| `03_build_and_score.sh` | full TE vs non-TE pipeline |
| `04_evaluate.py` | compute AUROC from imago score output directories |
| `05_organism_discrimination.py` | tile genome windows for organism discrimination |

## Requirements

- imago (from this repo)
- Python 3.9+
- bedtools (for scripts 02 and 03)
- curl (for downloading data)

## Data sources

```bash
# Arabidopsis TAIR10 softmasked genome (Ensembl Plants release 60)
curl -fsSL https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-60/fasta/arabidopsis_thaliana/dna/Arabidopsis_thaliana.TAIR10.dna_sm.toplevel.fa.gz -o TAIR10_sm.fa.gz

# E. coli K-12 MG1655
curl -fsSL https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_genomic.fna.gz -o ecoli_K12.fa.gz
```
