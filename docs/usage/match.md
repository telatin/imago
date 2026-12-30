---
layout: default
title: imago match
command: match
description: Rank words by how closely they match an IUPAC motif.
permalink: /usage/match/
---

# `imago match`

Rank all spaced words in one or more matrix files by compatibility with an IUPAC consensus motif. Useful for validating discovered words against a known binding site, or for finding which pattern and word best captures a motif of interest.

```bash
imago match [options] <file-or-dir> [...]
```

| Option | Default | Description |
|---|---|---|
| `--motif` | — | IUPAC consensus string (required) |
| `--top` | `0` | Emit only the top N rows (0 = all) |
| `--minCompat` | `0.0` | Minimum compatibility score (0–1) to report |
| `--minScore` | `-inf` | Minimum word score (frequency or log-ratio); negative log-ratios included by default |
| `--minPrev` | `0.0` | Minimum prevalence (requires `--count-mode presence` or `both`) |
| `--logRatio` | `false` | Force float32 interpretation (auto-detected for v4 matrices) |
| `--bothOrient` | `true` | Also score RC of each word against RC of motif; report best |
| `--noHeader` | `false` | Suppress the TSV header line |

**How compatibility is scored:**

The motif's non-gap characters are matched one-to-one against the word's defined bases in order. Gaps (`-`, `N`) in the motif are treated as wildcards. Compatibility is the fraction of defined positions where the word's base falls within the IUPAC set at that position (0 = no match, 1 = perfect match).

Standard IUPAC codes are supported: `R` (A/G), `Y` (C/T), `S` (C/G), `W` (A/T), `K` (G/T), `M` (A/C), `B` (C/G/T), `D` (A/G/T), `H` (A/C/T), `V` (A/C/G), `N` (any).

With `--both-orient` (default), the reverse complement of each word is also scored against the reverse complement of the motif, and the higher of the two compatibility values is reported. This correctly handles palindromic motifs and double-strand matrices.

**Output columns:**

| Column | Description |
|---|---|
| `pattern` | Spaced-word pattern |
| `word` | DNA sequence at defined positions |
| `compatibility` | Fraction of positions matching the IUPAC motif (0–1) |
| `score` | Word frequency or log-ratio from the matrix |
| `prevalence` | Fraction of corpus records containing the word (when available) |

Rows are sorted by compatibility descending, then score descending.

```bash
# Find words matching the Cra binding site consensus
imago match matrices/ --motif CGGNNNNNNNNNNNCCG --top 50

# Strict match: only words with ≥80 % compatibility
imago match matrices/ --motif TGASTCAG --min-compat 0.8 --top 20

# Against log-ratio matrices (flag auto-detected for v4)
imago match logratio/ --motif ACGT --top 50

# Single orientation only (e.g. oriented promoter sequences)
imago match matrices/ --motif TATAAA --no-both-orient --top 20

# Combine with enrichment: validate top enrich hits against known motif
imago enrich chip.fa --bg input.fa --top 100 \
  | awk 'NR>2{print $2}' \
  | grep -Ff - <(imago match matrices/ --motif CGGNNNNNCCG --no-header)
```
