---
layout: default
title: Usage
---

# Usage

## Installation

```bash
# Prerequisites: Nim ≥ 2.0, Nimble
nimble install cligen readfx malebolgia

# Release build (recommended)
nim c -d:release -o:imago imago.nim

# Custom thread-pool size (compile-time constant)
nim c -d:release -d:ThreadPoolSize=16 -o:imago imago.nim
```

## Getting help

Every subcommand exposes its own `--help`:

```bash
imago --help          # list all subcommands
imago build --help    # options for 'build'
imago score --help    # options for 'score'
# … etc.
```

---

## Subcommands

### `imago list`

Enumerate reverse-symmetric spaced-word patterns without building anything.

```bash
imago list [options]
```

| Option | Short | Default | Description |
|---|---|---|---|
| `--def` | `-d` | `8` | Defined positions (even) |
| `--undef` | `-u` | `4` | Gap positions (even) |
| `--maxPat` | `-m` | `0` | Limit output (0 = all) |
| `--locked` | `-l` | `true` | Only full-length patterns |
| `--patFile` | `-p` | — | Load patterns from file instead |
| `--lengths` | | `false` | Also print pattern length column |

```bash
# Standard 10-pattern ensemble
imago list --def 6 --undef 6

# Show lengths too
imago list --def 8 --undef 4 --lengths

# Load a custom pattern file (tab-separated: id TAB pattern)
imago list --patFile my_patterns.txt
```

---

### `imago build`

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
| `--maxPat` | `-m` | `0` | Maximum patterns (0 = all) |
| `--locked` | `-l` | `true` | Only full-length patterns |
| `--strand` | `-s` | `single` | `single` or `double` |
| `--countMode` | | `occurrences` | `occurrences`, `presence`, or `both` |
| `--patFile` | `-p` | — | Load patterns from file |
| `--jobs` | `-j` | `0` | Parallel jobs (0 = pool size) |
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
```

<div class="note">
<p><strong>Memory note:</strong> all input sequences are loaded into RAM before counting begins. For chromosome-scale inputs (&gt; 1 GB) consider splitting by chromosome and running imago on each separately, then combining matrices.</p>
</div>

---

### `imago score`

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
```

---

### `imago run`

Combined build + score pipeline. Sequences are loaded once, all matrices are built in parallel in memory, then sequences are scored. No intermediate matrix files are written to disk.

```bash
imago run [options] input.fa [input2.fa ...]
```

Accepts all options from both `build` and `score` (except `--matrix-dir`).

| Extra option | Default | Description |
|---|---|---|
| `--outDir` | `output` | Output directory for vectors |
| `--outFmt` | `float` | Output format |
| `--countMode` | `occurrences` | What to track per word |
| `--metric` | `abundance` | Metric to write to output vectors |
| `--jobs` | `0` | Parallel jobs for counting phase |

```bash
# All in one — 10 patterns, TSV output
imago run corpus.fa --def 6 --undef 6 --out-fmt tsv

# Track both occurrence and prevalence, then output prevalence vectors
imago run promoters.fa --def 6 --undef 6 \
  --count-mode both --metric prevalence --out-fmt tsv

# Double strand, bedGraph, 100-base smoothing
imago run genome.fa --strand double --out-fmt bedgraph --average 100
```

<div class="tip">
<p>For large corpora that need to be re-scored against different queries, use <code>imago build</code> + <code>imago score</code> separately — build once, score many times.</p>
</div>

---

### `imago info`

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
```

When built with `--count-mode both`, the output also shows `prevalence: yes` and `records` reflects the number of eligible input sequences (those long enough to yield at least one counting window).

---

### `imago regions`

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

---

### `imago compare`

Build log-ratio matrices between two corpus matrix directories. For each pattern present in both, computes `log(freq_A(w) / freq_B(w))` with pseudocount smoothing.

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

```bash
# Compare repeat-rich vs unique-sequence matrices
imago compare --srcA repeats/ --srcB unique/ --out-dir logratio/

# Then score sequences with the log-ratio matrices
imago score query.fa --matrix-dir logratio/
```

---

### `imago hist`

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

---

### `imago poisson`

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
