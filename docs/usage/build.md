---
layout: default
title: imago build
command: build
description: Count spaced words in FASTA or FASTQ files and save the matrices.
permalink: /usage/build/
---

# `imago build`

Build spaced-word frequency matrices from a FASTA or FASTQ corpus. Accepts plain or gzip-compressed files.

Sequences are loaded into memory once; all patterns are then counted **in parallel** using a thread pool. Matrices are written to `<out-dir>/<pattern>.imago`.

```bash
imago build [options] input.fa [input2.fa ...]
```

| Option | Short | Default | Description |
|---|---|---|---|
| `--outDir` | `-o` | `matrices` | Output directory |
| `--def` | `-d` | `8` | Defined positions |
| `--undef` | `-u` | `4` | Gap positions |
| `--maxUndef` | | `-1` | When non-negative, use all gap counts from 0 through this value instead of `--undef` |
| `--maxPat` | `-m` | `0` | Maximum patterns (0 = all) |
| `--locked` | `-l` | `true` | Only full-length patterns |
| `--strand` | `-s` | `single` | `single` or `double` |
| `--countMode` | | `occurrences` | `occurrences`, `presence`, or `both` |
| `--maxSeqs`   |    | `0`         | Subsample corpus to N sequences (0 = all) |
| `--seed`      |    | `0`         | RNG seed for `--max-seqs` (0 = wall clock) |
| `--patFile` | `-p` | — | Load patterns from file |
| `--jobs` | `-j` | `0` | Max patterns counted concurrently (0 = compile-time pool size; 1 = sequential) |
| `--verbose` | `-v` | `false` | Log each matrix path |

`--count-mode` controls what is recorded per word:

| Mode | Stored | Use for |
|---|---|---|
| `occurrences` | Total occurrence count C | Abundance profiles (default) |
| `presence` | Per-record support count R | Prevalence profiles |
| `both` | C and R | All three metrics: abundance, prevalence, multiplicity |

```bash
# Basic: 10 patterns, single strand, occurrence counts only
imago build genome.fa --def 6 --undef 6

# Track both occurrences and per-record support
imago build promoters.fa --def 6 --undef 6 --count-mode both

# Multiple files, double strand, custom output directory
imago build *.fa --strand double --out-dir mat/

# Debug mode: sequential, one pattern at a time
imago build genome.fa --jobs 1 --verbose

# Custom pattern file
imago build corpus.fa --patFile patterns.txt

# Reproducible subsample: 10 000 random sequences, same result every run
imago build reads.fa --max-seqs 10000 --seed 42 --def 10 --undef 4
```

<div class="note">
<p><strong>Memory note:</strong> all input sequences are loaded into RAM before counting begins. For chromosome-scale inputs (&gt; 1 GB) consider splitting by chromosome and running imago on each separately, then combining matrices.</p>
</div>
