---
layout: default
title: Usage
permalink: /usage/
---

# Usage

Imago counts spaced words in DNA sequences and uses those counts to assign a score to each base. Choose a workflow according to which sequences you want to score.

- **Score a corpus against itself** with [`run`](run/). The matrices stay in memory.
- **Score new sequences against a reference** with [`build`](build/) followed by [`score`](score/). You can reuse the saved matrices for each query.
- **Compare two corpora** with [`enrich`](enrich/) to find overrepresented words or [`compare`](compare/) to produce log-ratio matrices for scoring.

## Quick start

With `imago` [installed](#installation) and on your path, run the following commands to produce a tab-separated score file for each query sequence in `vectors/`.

```bash
imago build --out-dir matrices reference.fa
imago score --matrix-dir matrices --out-fmt tsv query.fa
```

For a worked example, follow the [tutorial]({{ '/tutorial/' | relative_url }}).

## Subcommands

{% assign commands = site.pages | where_exp: "item", "item.command" | sort: "command" %}
| Command | Purpose |
|---|---|
{% for item in commands %}| <a id="imago-{{ item.command }}" href="{{ item.url | relative_url }}"><code>{{ item.command }}</code></a> | {{ item.description }} |
{% endfor %}

## Installation

From the Imago source directory, install the dependencies and compile the executable. Add the directory containing the resulting `imago` executable to your `PATH`, or run it as `./imago`.

```bash
# Prerequisites: Nim ≥ 2.0, Nimble
nimble install "cligen >= 1.12.0" readfx malebolgia

# Release build (recommended)
nim c -d:release -o:imago imago.nim

# Custom thread-pool size (compile-time constant)
nim c -d:release -d:ThreadPoolSize=16 -o:imago imago.nim
```

## Getting help

Use `--help` to list commands or inspect the options for one command.

```bash
imago --help          # list all subcommands
imago build --help    # options for 'build'
imago score --help    # options for 'score'
```

---

## Output formats

### `float` (default)

Raw binary little-endian `float32` values, one per sequence position, no header. Compatible with any tool that reads flat float arrays. File extension: `.float`.

### `tsv`

Tab-separated text with a header row: `pos\t<sequence_name>`. One row per position. Easy to load with `pandas.read_csv()`, R `read.tsv()`, or AWK. File extension: `.tsv`.

### `bedgraph`

UCSC bedGraph format: `chrom start end value`, one entry per non-zero position. Compatible with IGV, UCSC genome browser, and `bedGraphToBigWig`. Use `--chrom` to set the chromosome name. File extension: `.bedgraph`.

---

## Parallelism

The counting phase in `imago build` and `imago run` is parallelised across patterns using [malebolgia](https://github.com/Araq/malebolgia)'s structured thread pool.

```
Patterns:  P1  P2  P3  P4  P5  P6  P7  P8  P9  P10
Threads:   ─── ─── ─── ─── ─── ─── ─── ─── ┐
                                              └─ P9, P10 queue
```

The pool size defaults to 8 at compile time. Override with:

```bash
nim c -d:release -d:ThreadPoolSize=24 -o:imago imago.nim
```

Use `--jobs 1` for sequential execution (useful for benchmarking or debugging a single pattern at a time). CPU time is the same; wall-clock time scales with the number of cores available.
