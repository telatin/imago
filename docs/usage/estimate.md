---
layout: default
title: imago estimate
command: estimate
description: Estimate how much memory the matrices will need.
permalink: /usage/estimate/
---

# `imago estimate`

Estimate matrix storage before running [`imago build`](../build/) or [`imago run`](../run/). No input sequences are needed.

```bash
imago estimate [options]
```

| Option | Default | Description |
|---|---|---|
| `--def` | `8` | Number of defined positions (positive and even) |
| `--undef` | `4` | Number of gap positions |
| `--maxUndef` | `-1` | When non-negative, try every gap count from zero to this limit instead of using `--undef` |
| `--maxPat` | `0` | Limit the total number of patterns (0 = all) |
| `--locked` | `true` | Only use full-length patterns |
| `--strand` | `single` | `single` or `double` |
| `--countMode` | `occurrences` | `occurrences`, `presence`, or `both` |
| `--genomeLen` | `0` | Supply a length in bases to also estimate hits per word |

## Examples

```bash
# Compare a fixed gap count with a range of gap counts
imago estimate --def 8 --undef 4
imago estimate --def 8 --max-undef 4

# Include expected hits per word for a 5 Mb genome
imago estimate --def 10 --undef 0 --strand double --genome-len 5000000
```

## Reading the output

The summary reports the number of patterns, vocabulary size, matrix dimensions and total matrix memory. The table lists the bytes required for each pattern. Allow additional memory for the input sequences and other working data.

The optional hits-per-word estimate assumes equally frequent bases. Use [`imago poisson`](../poisson/) to see the corresponding count distribution.
