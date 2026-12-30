---
layout: default
title: imago words
command: words
description: Rank spaced words or export their positions in BED format.
permalink: /usage/words/
---

# `imago words`

Decode all matrix cells back to their DNA sequences and emit a ranked TSV table. Each row represents one canonical spaced word with its count, frequency, and (when available) prevalence. Works on raw matrices from `imago build` and on log-ratio matrices from `imago compare`.

```bash
imago words [options] <file-or-dir> [...]
```

| Option | Default | Description |
|---|---|---|
| `--top` | `0` | Emit only the top N words by score (0 = all) |
| `--minScore` | `-inf` | Skip words with score below this threshold (negative log-ratios included by default) |
| `--minPrev` | `0.0` | Skip words with prevalence below this fraction |
| `--logRatio` | `false` | Force float32 interpretation (auto-detected for v4 matrices) |
| `--expandRc` | `false` | Add a column with the reverse-complement partner word |
| `--noHeader` | `false` | Suppress the TSV header line |
| `--positions` | — | FASTA/FASTQ file(s) to rescan; switches output to BED6 |

Arguments can be individual `.imago` files or directories; directories are expanded to all `*.imago` files within them. Multiple inputs are pooled and sorted together.

**Output columns (TSV, raw matrix):**

| Column | Description |
|---|---|
| `pattern` | Spaced-word pattern (e.g. `OO----OO`) |
| `word` | DNA sequence at defined positions; gaps shown as `-` |
| `count` | Raw occurrence counter |
| `freq` | `count / corpus_valid_windows` |
| `prevalence` | `support_records / eligible_records` (when available) |

For log-ratio matrices the `count` and `freq` columns are replaced by a single `log_ratio` column. Positive = enriched in `--src-a`; negative = enriched in `--src-b`. Because `--min-score` defaults to `-inf`, **both directions are reported by default**; pass `--min-score 0` to keep only `--src-a`-enriched words. The flag is detected automatically from the file header for matrices produced by `imago compare`; `--log-ratio` can be used as a manual override for older files. Log-ratio matrices carry no prevalence data, so the `prevalence` column is omitted for `compare` output.

**BED6 output (`--positions`):**

Pass one or more FASTA/FASTQ files via `--positions` to rescan sequences and emit a BED6 file instead of the TSV table. Each line reports one occurrence of a selected word:

| Column | Content |
|---|---|
| chrom | Sequence name |
| start | 0-based start position |
| end | End position (start + pattern length) |
| word | Canonical spaced word string |
| score | Word frequency (or log-ratio for compare output) |
| strand | `.` for single-strand; `+`/`-` for double-strand |

Combine with `--top` to restrict rescanning to the highest-scoring words only.

```bash
# Top 20 most frequent words from a matrix directory
imago words matrices/ --top 20

# With prevalence filter: words present in ≥10 % of corpus records
imago words matrices/ --top 50 --min-prev 0.1

# Log-ratio table from compare output — flag auto-detected
imago words logratio/ --top 100 --min-score 1.0

# Export occurrence coordinates as BED (top 50 words)
imago words matrices/ --top 50 --positions genome.fa > hits.bed

# BED output piped into bedtools for peak/flank validation
imago words fg_mat/ --top 50 --positions peaks.fa \
  | bedtools intersect -a - -b flank.bed

# Show reverse-complement partner for each canonical word
imago words matrices/OO----OO.imago --top 20 --expand-rc

# Pipe into sort for custom ordering
imago words matrices/ --no-header | sort -k4,4gr | head -20
```
