---
layout: default
title: imago sweep
command: sweep
description: Test enrichment across multiple pattern sizes with a shared false discovery rate correction.
permalink: /usage/sweep/
---

# `imago sweep`

Sweep over a grid of `(def, undef)` parameter combinations and apply a **single joint Benjamini-Hochberg FDR correction** across all results. This ensures adjusted p-values are comparable across the sweep, unlike running `imago enrich` separately for each setting and combining results afterwards.

```bash
imago sweep [options] [fg: string...] --bg <file> [...]
```

| Option | Short | Default | Description |
|---|---|---|---|
| `--bg` | `-b` | — | Background FASTA file(s) |
| `--defs` | `-d` | `6,8` | Defined-position values to sweep (append multiple) |
| `--max-undef` | `-m` | `= def` | Maximum gap positions; sweep undef from 2 to this value in steps of 2 |
| `--locked` | `-l` | `true` | Only full-length patterns |
| `--strand` | `-s` | `single` | `single` or `double` |
| `--top` | `-t` | `0` | Emit only the top N rows (0 = all) |
| `--min-log2` | | `-Inf` | Minimum log₂ enrichment to report |
| `--max-padj` | | `1.0` | Maximum adjusted p-value to report |
| `--presence` | `-p` | `true` | Use sequence presence/absence (Fisher exact); `--no-presence` uses occurrence counts (z-test) |
| `--dedup` | | `false` | Keep only the best row per `(def, word)` pair |
| `--no-header` | `-n` | `false` | Suppress TSV header line |

**Output columns** (TSV):

| Column | Description |
|---|---|
| `def` | Defined-position count for this row |
| `undef` | Gap-position count for this row |
| `pattern` | Spaced-word pattern string |
| `word` | Defined bases of the spaced word |
| `fg_count` | Foreground presence/occurrence count |
| `fg_total` | Foreground total (sequences or windows) |
| `bg_count` | Background presence/occurrence count |
| `bg_total` | Background total |
| `log2_enrichment` | log₂(fg freq / bg freq) |
| `pval` | Raw one-sided p-value |
| `padj` | BH-adjusted p-value (joint across all sweep combinations) |

**Parameter sweep logic:**

For each `d` in `--defs` and each even `u` from 2 to `--max-undef` (default = `d`):
- Builds foreground and background matrices in-memory from the provided FASTA files
- Collects enrichment rows for all patterns at `(d, u)`
- Reports progress per combination to stderr

After all combinations are processed, a single BH step-up correction is applied to the pooled p-values from every combination, so the `padj` column reflects FDR control over the full search.

**`--dedup`:** After BH correction the results are sorted by `padj` ascending, so the first occurrence of each `(def, word)` key is already the best-supported one. `--dedup` then collapses duplicate defined-base words, reducing output size when many gap arrangements detect the same underlying sequence motif.

```bash
# Default sweep: def ∈ {6,8}, undef ∈ {2,4,...,def}
imago sweep bound.fa --bg upstream.fa

# Narrow sweep, strict FDR, top 50
imago sweep chip.fa --bg input.fa --defs 6 --max-undef 8 --max-padj 0.05 --top 50

# Wide sweep across two def values, dedup by defined bases
imago sweep bound.fa --bg genome.fa --defs 6 8 --max-undef 8 --dedup --top 100

# Double-strand with min log₂ filter
imago sweep chip.fa --bg input.fa --strand double --min-log2 1.0 --max-padj 0.1

# Occurrence-count mode (genome vs genome)
imago sweep promoters.fa --bg intergenic.fa --no-presence --top 200
```

> **Choosing parameters:** Start with `--defs 6 8 --max-undef 8` as a broad first pass. If a signal is detected, narrow to the `(def, undef)` with the most significant hits and run `imago match` to compare against known IUPAC motifs.
