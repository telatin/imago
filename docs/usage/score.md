---
layout: default
title: imago score
command: score
description: Score query sequences against saved matrices.
permalink: /usage/score/
---

# `imago score`

Score sequences against previously built matrices to produce image vectors.

```bash
imago score [options] input.fa [input2.fa ...]
```

| Option | Short | Default | Description |
|---|---|---|---|
| `--matrixDir` | `-m` | `matrices` | Directory of `.imago` files |
| `--outDir` | `-o` | `vectors` | Output directory |
| `--outFmt` | | `float` | `float`, `tsv`, or `bedgraph` |
| `--average` | `-a` | `0` | Moving-average window (0 = off) |
| `--chrom` | `-c` | `chr1` | Chromosome name for bedGraph headers |
| `--minLen` | | `0` | Skip sequences shorter than this |
| `--normalize` | `-n` | `true` | Divide by valid-window count (abundance only) |
| `--metric` | | `abundance` | `abundance`, `prevalence`, or `multiplicity` |
| `--logScale`      |    | `false`     | Apply log₂(1 + 10⁶ × freq) per pattern before averaging |
| `--minPrevalence` |    | `0.0`       | Skip words appearing in fewer than this fraction of corpus records |
| `--verbose` | `-v` | `false` | Log each output path |

`--metric` selects which quantity is written to the output vector at each position:

| Metric | Formula | Requires |
|---|---|---|
| `abundance` | C / N (occurrences / valid windows) | any count mode |
| `prevalence` | R / M (supporting records / eligible records) | `presence` or `both` |
| `multiplicity` | C / R (occurrences / supporting records) | `both` |

Using `--metric prevalence` or `--metric multiplicity` against matrices built with `--count-mode occurrences` will emit a warning and return zeros for those metrics.

```bash
# Default: abundance (occurrence frequency) as binary float
imago score query.fa --matrix-dir matrices/

# Prevalence profile: fraction of corpus records containing each word
imago score query.fa --matrix-dir matrices/ --metric prevalence --out-fmt tsv

# TSV with 50-base moving average
imago score query.fa --out-fmt tsv --average 50

# bedGraph for IGV, specifying chromosome name
imago score chr4.fa --out-fmt bedgraph --chrom chr4

# Skip short sequences (useful with fragmented assemblies)
imago score assembly.fa --min-len 1000

# Log-scale bedGraph: compresses dynamic range for genome-browser tracks
imago score genome.fa --out-fmt bedgraph --chrom chr4 --log-scale

# Suppress rare words (need matrices built with --count-mode presence or both)
imago score genome.fa --out-fmt tsv --min-prevalence 0.05
```
