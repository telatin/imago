---
layout: default
title: imago poisson
command: poisson
description: Calculate expected word counts for a genome of a given length.
permalink: /usage/poisson/
---

# `imago poisson`

Print the theoretical Poisson distribution of spaced-word counts for a given genome size and pattern configuration. Useful for choosing thresholds analytically before looking at real data.

```bash
imago poisson [options]
```

| Option | Default | Description |
|---|---|---|
| `--genomeLen` | — | Genome length in base pairs (required) |
| `--def` | `8` | Defined positions |
| `--strand` | `single` | `single` or `double` |
| `--steps` | `50` | Number of k values to print |

```bash
# Human genome, 8 defined positions, double strand
imago poisson --genome-len 3000000000 --def 8 --strand double

# Small genome, 6 defined positions
imago poisson --genome-len 120000000 --def 6 --steps 20
```

The λ value (expected count per word) is printed as a header comment.
