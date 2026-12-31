---
layout: default
title: imago run
command: run
description: Build matrices in memory and score the same sequences in one command.
permalink: /usage/run/
---

# `imago run`

Combined build + score pipeline. Sequences are loaded once, all matrices are built in parallel in memory, then sequences are scored. No intermediate matrix files are written to disk.

```bash
imago run [options] input.fa [input2.fa ...]
```

See [`build`](../build/) for counting options and [`score`](../score/) for scoring options. The `run` command omits `--matrix-dir` and `--min-len`.

| Extra option | Default | Description |
|---|---|---|
| `--outDir` | `output` | Output directory for vectors |
| `--outFmt` | `float` | Output format |
| `--countMode` | `occurrences` | What to track per word |
| `--metric` | `abundance` | Metric to write to output vectors |
| `--jobs` | `0` | Max patterns counted concurrently (0 = compile-time pool size; 1 = sequential) |
| `--logScale`      | `false`     | Apply log₂(1 + 10⁶ × freq) per pattern before averaging |
| `--minPrevalence` | `0.0`       | Suppress words rarer than this corpus-record fraction |
| `--maxSeqs`       | `0`         | Subsample corpus to N sequences |
| `--seed`          | `0`         | RNG seed for `--max-seqs` |

```bash
# All in one — 10 patterns, TSV output
imago run corpus.fa --def 6 --undef 6 --out-fmt tsv

# Track both occurrence and prevalence, then output prevalence vectors
imago run promoters.fa --def 6 --undef 6 \
  --count-mode both --metric prevalence --out-fmt tsv

# Double strand, bedGraph, 100-base smoothing
imago run genome.fa --strand double --out-fmt bedgraph --average 100

# Reproducible subsample + log-scale bedGraph
imago run reads.fa --def 12 --max-undef 6 \
  --max-seqs 5000 --seed 42 --log-scale --out-fmt bedgraph
```

<div class="tip">
<p>For large corpora that need to be re-scored against different queries, use <code>imago build</code> + <code>imago score</code> separately — build once, score many times.</p>
</div>
