---
layout: default
title: imago enrich
command: enrich
description: Test which words occur more often in a foreground corpus than in a background corpus.
permalink: /usage/enrich/
---

# `imago enrich`

Test foreground vs background enrichment for every spaced word across all patterns. For each word, computes a one-sided p-value and applies Benjamini-Hochberg FDR correction jointly across all words and patterns.

```bash
imago enrich [options] [fg: string...] --bg <file> [...]
```

**Input modes (use one):**

| Mode | Arguments | Notes |
|---|---|---|
| In-memory build | Positional FASTA + `--bg` | Builds matrices on the fly; no prior `build` step needed |
| Pre-built matrices | `--mat-fg <dir>` + `--mat-bg <dir>` | Loads saved `.imago` files |

| Option | Default | Description |
|---|---|---|
| `--bg` | — | Background FASTA/FASTQ file(s) (required for FASTA mode) |
| `--matFg` | — | Foreground matrix directory (pre-built mode) |
| `--matBg` | — | Background matrix directory (pre-built mode) |
| `--def` | `8` | Defined positions |
| `--undef` | `4` | Gap positions |
| `--maxUndef` | `-1` | Sweep gap sizes 0..N (overrides `--undef`) |
| `--strand` | `single` | `single` or `double` |
| `--top` | `0` | Emit only the top N rows (0 = all) |
| `--minLog2` | `-∞` | Minimum log₂ enrichment to report |
| `--maxPadj` | `1.0` | Maximum adjusted p-value to report |
| `--presence` | `true` | Use presence/absence per sequence (Fisher exact); disable for occurrence counts (z-test) |
| `--noHeader` | `false` | Suppress header lines |

**Statistical test:**

With `--presence` (default), each sequence contributes a binary observation (word present/absent). The 2×2 contingency table is tested with a one-sided Fisher's exact test. With `--no-presence`, occurrence counts and total windows are used in a two-proportion z-test — appropriate for genome vs genome comparisons.

> **Note:** Overlapping spaced words within a sequence are not independent. Presence mode reduces but does not eliminate this dependence. Treat p-values as a ranking heuristic; use `padj` to control FDR.

**Output columns:**

| Column | Description |
|---|---|
| `pattern` | Spaced-word pattern |
| `word` | DNA sequence at defined positions |
| `fg_count` | Foreground sequences (or windows) containing the word |
| `fg_total` | Total foreground sequences (or windows) |
| `bg_count` | Background sequences (or windows) containing the word |
| `bg_total` | Total background sequences (or windows) |
| `log2_enrichment` | log₂(fg_freq / bg_freq); `Inf` when bg_freq = 0 |
| `pval` | One-sided p-value (Fisher exact or z-test) |
| `padj` | BH-adjusted p-value |

```bash
# In-memory: build and test against a background in one step
imago enrich bound_promoters.fa --bg genome.fa --top 50

# Filter by FDR and enrichment direction
imago enrich chip.fa --bg input.fa --max-padj 0.05 --min-log2 1.0

# Sweep multiple gap sizes
imago enrich fg.fa --bg bg.fa --def 6 --max-undef 6 --top 100

# Pre-built matrices (saves rebuild time for repeated testing)
imago build bound.fa --def 6 --undef 4 --count-mode both -o fg_mat/
imago build genome.fa --def 6 --undef 4 --count-mode both -o bg_mat/
imago enrich --mat-fg fg_mat/ --mat-bg bg_mat/ --max-padj 0.01

# Genome-scale comparison (occurrence counts, z-test)
imago enrich repeat_rich.fa --bg unique.fa --no-presence --top 200
```
