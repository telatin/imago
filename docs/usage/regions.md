---
layout: default
title: imago regions
command: regions
description: Extract or mask high-scoring stretches of sequence.
permalink: /usage/regions/
---

# `imago regions`

Find over-represented regions in an image vector and extract or mask them.

```bash
imago regions [options]
```

| Option | Short | Default | Description |
|---|---|---|---|
| `--vectorFile` | `-v` | — | Binary `.float` vector (required) |
| `--fastaFile` | `-f` | — | Matching FASTA sequence (required) |
| `--threshold` | `-t` | `0.5` | Score threshold to enter a region |
| `--minLen` | `-l` | `50` | Minimum region length (bp) |
| `--gapMax` | `-g` | `5` | Max low-scoring bases before closing region |
| `--edge` | `-e` | `0` | Extend each region by this many bases |
| `--purity` | `-p` | `80.0` | Min % of positions above threshold |
| `--mode` | `-m` | `repeat` | `repeat` (FASTA out) or `filter` (mask) |
| `--maskChar` | | `N` | Masking character for `filter` mode |

```bash
# Extract high-scoring regions as FASTA
imago regions -v vectors/seq.float -f seq.fa --threshold 0.6

# Mask regions with N (soft-masking would use --mask-char x)
imago regions -v vectors/seq.float -f seq.fa --mode filter

# More lenient: shorter min-len, larger gap tolerance
imago regions -v vectors/seq.float -f seq.fa \
  --threshold 0.4 --min-len 20 --gap-max 20
```
