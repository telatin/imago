---
layout: default
title: imago compare
command: compare
description: Compute log-ratio matrices for two sets of counts.
permalink: /usage/compare/
---

# `imago compare`

Build log-ratio matrices between two corpus matrix directories. For each pattern present in both, computes `log(freq_A(w) / freq_B(w))` with pseudocount smoothing. Words absent from both corpora receive a log-ratio of zero (not ±∞).

```bash
imago compare --srcA <dir> --srcB <dir> [options]
```

| Option | Default | Description |
|---|---|---|
| `--srcA` | — | Matrices for corpus A (required) |
| `--srcB` | — | Matrices for corpus B (required) |
| `--outDir` | `logratio` | Output directory |
| `--pseudo` | `0.1` | Pseudocount fraction |
| `--verbose` | `false` | Log each output path |

Log-ratio matrices are written with a type flag (`v4` format) so that `imago score`, `imago words`, and `imago match` automatically interpret cell values as `float32` log-ratios rather than raw counts. The `--log-ratio` flag on `imago words` is still accepted for backward compatibility with matrices produced by older versions. Prevalence/support data from corpus A is **not** carried into the log-ratio output (it would be misleading), so `words`/`match` report no `prevalence` column for `compare` output; both source directories are recorded as provenance.

```bash
# Compare repeat-rich vs unique-sequence matrices
imago compare --srcA repeats/ --srcB unique/ --out-dir logratio/

# Then score sequences with the log-ratio matrices (flag detected automatically)
imago score query.fa --matrix-dir logratio/

# Top enriched words — no --log-ratio flag needed for v4 matrices
imago words logratio/ --top 50 --min-score 1.0
```
