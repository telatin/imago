---
layout: default
title: imago hist
command: hist
description: Summarise the distribution of scores in a binary image vector.
permalink: /usage/hist/
---

# `imago hist`

Print a histogram of values in a binary `.float` image vector. Useful for choosing a good `--threshold` for `imago regions`.

```bash
imago hist [options]
```

| Option | Short | Default | Description |
|---|---|---|---|
| `--vectorFile` | `-v` | — | Binary `.float` file (required) |
| `--bins` | `-b` | `20` | Number of histogram bins |
| `--maxVal` | | `1.0` | Upper bound of histogram range |

```bash
imago hist -v vectors/seq.float --bins 30 --max-val 0.001
```

Output is a TSV with columns `bin_lo`, `bin_hi`, `count`, `freq`.
