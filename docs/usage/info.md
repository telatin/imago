---
layout: default
title: imago info
command: info
description: Inspect the metadata in saved matrix files.
permalink: /usage/info/
---

# `imago info`

Print metadata stored inside one or more `.imago` matrix files.

```bash
imago info matrices/*.imago
```

Example output:

```
matrices/OOO------OOO.imago
  pattern      : OOO------OOO
  def / undef  : 6 / 6
  total length : 12
  strand       : single
  valid windows: 169857
  records      : 3
  count mode   : occurrences
  prevalence   : no
  matrix dim   : 64 × 64  (4^3)
  row storage  : square (single-strand)
  imago ver    : 0.2.0
```

When built with `--count-mode both`, the output also shows `prevalence: yes` and `records` reflects the number of eligible input sequences (those long enough to yield at least one counting window).

Log-ratio matrices produced by `imago compare` additionally show:

```
  log-ratio    : yes (cells are float32 log-ratio values)
```
