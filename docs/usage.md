---
layout: default
title: Usage
---

# Usage

## Installation

```bash
# Prerequisites: Nim ≥ 2.0, Nimble
nimble install "cligen >= 1.12.0" readfx malebolgia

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
| `--maxSeqs`   |    | `0`         | Subsample corpus to N sequences (0 = all) |
| `--seed`      |    | `0`         | RNG seed for `--max-seqs` (0 = wall clock) |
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

# Reproducible subsample: 10 000 random sequences, same result every run
imago build reads.fa --max-seqs 10000 --seed 42 --def 10 --undef 4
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
  imago ver    : 0.2.0
```

When built with `--count-mode both`, the output also shows `prevalence: yes` and `records` reflects the number of eligible input sequences (those long enough to yield at least one counting window).

Log-ratio matrices produced by `imago compare` additionally show:

```
  log-ratio    : yes (cells are float32 log-ratio values)
```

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

Log-ratio matrices are written with a type flag (`v4` format) so that `imago score`, `imago words`, and `imago match` automatically interpret cell values as `float32` log-ratios rather than raw counts. The `--log-ratio` flag on `imago words` is still accepted for backward compatibility with matrices produced by older versions.

```bash
# Compare repeat-rich vs unique-sequence matrices
imago compare --srcA repeats/ --srcB unique/ --out-dir logratio/

# Then score sequences with the log-ratio matrices (flag detected automatically)
imago score query.fa --matrix-dir logratio/

# Top enriched words — no --log-ratio flag needed for v4 matrices
imago words logratio/ --top 50 --min-score 1.0
```

---

### `imago words`

Decode all matrix cells back to their DNA sequences and emit a ranked TSV table. Each row represents one canonical spaced word with its count, frequency, and (when available) prevalence. Works on raw matrices from `imago build` and on log-ratio matrices from `imago compare`.

```bash
imago words [options] <file-or-dir> [...]
```

| Option | Default | Description |
|---|---|---|
| `--top` | `0` | Emit only the top N words by score (0 = all) |
| `--minScore` | `0.0` | Skip words with score below this threshold |
| `--minPrev` | `0.0` | Skip words with prevalence below this fraction |
| `--logRatio` | `false` | Force float32 interpretation (auto-detected for v4 matrices) |
| `--expandRc` | `false` | Add a column with the reverse-complement partner word |
| `--noHeader` | `false` | Suppress the TSV header line |
| `--positions` | — | FASTA/FASTQ file(s) to rescan; switches output to BED6 |

Arguments can be individual `.imago` files or directories; directories are expanded to all `*.imago` files within them. Multiple inputs are pooled and sorted together.

**Output columns (TSV, raw matrix):**

| Column | Description |
|---|---|
| `pattern` | Spaced-word pattern (e.g. `OO----OO`) |
| `word` | DNA sequence at defined positions; gaps shown as `-` |
| `count` | Raw occurrence counter |
| `freq` | `count / corpus_valid_windows` |
| `prevalence` | `support_records / eligible_records` (when available) |

For log-ratio matrices the `count` and `freq` columns are replaced by a single `log_ratio` column. Positive = enriched in `--src-a`; negative = enriched in `--src-b`. The flag is detected automatically from the file header for matrices produced by `imago compare`; `--log-ratio` can be used as a manual override for older files.

**BED6 output (`--positions`):**

Pass one or more FASTA/FASTQ files via `--positions` to rescan sequences and emit a BED6 file instead of the TSV table. Each line reports one occurrence of a selected word:

| Column | Content |
|---|---|
| chrom | Sequence name |
| start | 0-based start position |
| end | End position (start + pattern length) |
| word | Canonical spaced word string |
| score | Word frequency (or log-ratio for compare output) |
| strand | `.` for single-strand; `+`/`-` for double-strand |

Combine with `--top` to restrict rescanning to the highest-scoring words only.

```bash
# Top 20 most frequent words from a matrix directory
imago words matrices/ --top 20

# With prevalence filter: words present in ≥10 % of corpus records
imago words matrices/ --top 50 --min-prev 0.1

# Log-ratio table from compare output — flag auto-detected
imago words logratio/ --top 100 --min-score 1.0

# Export occurrence coordinates as BED (top 50 words)
imago words matrices/ --top 50 --positions genome.fa > hits.bed

# BED output piped into bedtools for peak/flank validation
imago words fg_mat/ --top 50 --positions peaks.fa \
  | bedtools intersect -a - -b flank.bed

# Show reverse-complement partner for each canonical word
imago words matrices/OO----OO.imago --top 20 --expand-rc

# Pipe into sort for custom ordering
imago words matrices/ --no-header | sort -k4,4gr | head -20
```

---

### `imago enrich`

Test foreground vs background enrichment for every spaced word across all patterns. For each word, computes a one-sided p-value and applies Benjamini-Hochberg FDR correction jointly across all words and patterns.

```bash
imago enrich [options] [fg: string...] --bg <file> [...]
```

**Input modes (use one):**

| Mode | Arguments | Notes |
|---|---|---|
| In-memory build | Positional FASTA + `--bg` | Builds matrices on the fly; no prior `build` step needed |
| Pre-built matrices | `--mat-fg <dir>` + `--mat-bg <dir>` | Loads saved `.imago` files |

| Option | Default | Description |
|---|---|---|
| `--bg` | — | Background FASTA/FASTQ file(s) (required for FASTA mode) |
| `--matFg` | — | Foreground matrix directory (pre-built mode) |
| `--matBg` | — | Background matrix directory (pre-built mode) |
| `--def` | `8` | Defined positions |
| `--undef` | `4` | Gap positions |
| `--maxUndef` | `-1` | Sweep gap sizes 0..N (overrides `--undef`) |
| `--strand` | `single` | `single` or `double` |
| `--top` | `0` | Emit only the top N rows (0 = all) |
| `--minLog2` | `-∞` | Minimum log₂ enrichment to report |
| `--maxPadj` | `1.0` | Maximum adjusted p-value to report |
| `--presence` | `true` | Use presence/absence per sequence (Fisher exact); disable for occurrence counts (z-test) |
| `--noHeader` | `false` | Suppress header lines |

**Statistical test:**

With `--presence` (default), each sequence contributes a binary observation (word present/absent). The 2×2 contingency table is tested with a one-sided Fisher's exact test. With `--no-presence`, occurrence counts and total windows are used in a two-proportion z-test — appropriate for genome vs genome comparisons.

> **Note:** Overlapping spaced words within a sequence are not independent. Presence mode reduces but does not eliminate this dependence. Treat p-values as a ranking heuristic; use `padj` to control FDR.

**Output columns:**

| Column | Description |
|---|---|
| `pattern` | Spaced-word pattern |
| `word` | DNA sequence at defined positions |
| `fg_count` | Foreground sequences (or windows) containing the word |
| `fg_total` | Total foreground sequences (or windows) |
| `bg_count` | Background sequences (or windows) containing the word |
| `bg_total` | Total background sequences (or windows) |
| `log2_enrichment` | log₂(fg_freq / bg_freq); `Inf` when bg_freq = 0 |
| `pval` | One-sided p-value (Fisher exact or z-test) |
| `padj` | BH-adjusted p-value |

```bash
# In-memory: build and test against a background in one step
imago enrich bound_promoters.fa --bg genome.fa --top 50

# Filter by FDR and enrichment direction
imago enrich chip.fa --bg input.fa --max-padj 0.05 --min-log2 1.0

# Sweep multiple gap sizes
imago enrich fg.fa --bg bg.fa --def 6 --max-undef 6 --top 100

# Pre-built matrices (saves rebuild time for repeated testing)
imago build bound.fa --def 6 --undef 4 --count-mode both -o fg_mat/
imago build genome.fa --def 6 --undef 4 --count-mode both -o bg_mat/
imago enrich --mat-fg fg_mat/ --mat-bg bg_mat/ --max-padj 0.01

# Genome-scale comparison (occurrence counts, z-test)
imago enrich repeat_rich.fa --bg unique.fa --no-presence --top 200
```

---

### `imago match`

Rank all spaced words in one or more matrix files by compatibility with an IUPAC consensus motif. Useful for validating discovered words against a known binding site, or for finding which pattern and word best captures a motif of interest.

```bash
imago match [options] <file-or-dir> [...]
```

| Option | Default | Description |
|---|---|---|
| `--motif` | — | IUPAC consensus string (required) |
| `--top` | `0` | Emit only the top N rows (0 = all) |
| `--minCompat` | `0.0` | Minimum compatibility score (0–1) to report |
| `--minScore` | `0.0` | Minimum word score (frequency or log-ratio) |
| `--minPrev` | `0.0` | Minimum prevalence (requires `--count-mode presence` or `both`) |
| `--logRatio` | `false` | Force float32 interpretation (auto-detected for v4 matrices) |
| `--bothOrient` | `true` | Also score RC of each word against RC of motif; report best |
| `--noHeader` | `false` | Suppress the TSV header line |

**How compatibility is scored:**

The motif's non-gap characters are matched one-to-one against the word's defined bases in order. Gaps (`-`, `N`) in the motif are treated as wildcards. Compatibility is the fraction of defined positions where the word's base falls within the IUPAC set at that position (0 = no match, 1 = perfect match).

Standard IUPAC codes are supported: `R` (A/G), `Y` (C/T), `S` (C/G), `W` (A/T), `K` (G/T), `M` (A/C), `B` (C/G/T), `D` (A/G/T), `H` (A/C/T), `V` (A/C/G), `N` (any).

With `--both-orient` (default), the reverse complement of each word is also scored against the reverse complement of the motif, and the higher of the two compatibility values is reported. This correctly handles palindromic motifs and double-strand matrices.

**Output columns:**

| Column | Description |
|---|---|
| `pattern` | Spaced-word pattern |
| `word` | DNA sequence at defined positions |
| `compatibility` | Fraction of positions matching the IUPAC motif (0–1) |
| `score` | Word frequency or log-ratio from the matrix |
| `prevalence` | Fraction of corpus records containing the word (when available) |

Rows are sorted by compatibility descending, then score descending.

```bash
# Find words matching the Cra binding site consensus
imago match matrices/ --motif CGGNNNNNNNNNNNCCG --top 50

# Strict match: only words with ≥80 % compatibility
imago match matrices/ --motif TGASTCAG --min-compat 0.8 --top 20

# Against log-ratio matrices (flag auto-detected for v4)
imago match logratio/ --motif ACGT --top 50

# Single orientation only (e.g. oriented promoter sequences)
imago match matrices/ --motif TATAAA --no-both-orient --top 20

# Combine with enrichment: validate top enrich hits against known motif
imago enrich chip.fa --bg input.fa --top 100 \
  | awk 'NR>2{print $2}' \
  | grep -Ff - <(imago match matrices/ --motif CGGNNNNNCCG --no-header)
```

---

### `imago sweep`

Sweep over a grid of `(def, undef)` parameter combinations and apply a **single joint Benjamini-Hochberg FDR correction** across all results. This ensures adjusted p-values are comparable across the sweep, unlike running `imago enrich` separately for each setting and combining results afterwards.

```bash
imago sweep [options] [fg: string...] --bg <file> [...]
```

| Option | Short | Default | Description |
|---|---|---|---|
| `--bg` | `-b` | — | Background FASTA file(s) |
| `--defs` | `-d` | `6,8` | Defined-position values to sweep (append multiple) |
| `--max-undef` | `-m` | `= def` | Maximum gap positions; sweep undef from 2 to this value in steps of 2 |
| `--locked` | `-l` | `true` | Only full-length patterns |
| `--strand` | `-s` | `single` | `single` or `double` |
| `--top` | `-t` | `0` | Emit only the top N rows (0 = all) |
| `--min-log2` | | `-Inf` | Minimum log₂ enrichment to report |
| `--max-padj` | | `1.0` | Maximum adjusted p-value to report |
| `--presence` | `-p` | `true` | Use sequence presence/absence (Fisher exact); `--no-presence` uses occurrence counts (z-test) |
| `--dedup` | | `false` | Keep only the best row per `(def, word)` pair |
| `--no-header` | `-n` | `false` | Suppress TSV header line |

**Output columns** (TSV):

| Column | Description |
|---|---|
| `def` | Defined-position count for this row |
| `undef` | Gap-position count for this row |
| `pattern` | Spaced-word pattern string |
| `word` | Defined bases of the spaced word |
| `fg_count` | Foreground presence/occurrence count |
| `fg_total` | Foreground total (sequences or windows) |
| `bg_count` | Background presence/occurrence count |
| `bg_total` | Background total |
| `log2_enrichment` | log₂(fg freq / bg freq) |
| `pval` | Raw one-sided p-value |
| `padj` | BH-adjusted p-value (joint across all sweep combinations) |

**Parameter sweep logic:**

For each `d` in `--defs` and each even `u` from 2 to `--max-undef` (default = `d`):
- Builds foreground and background matrices in-memory from the provided FASTA files
- Collects enrichment rows for all patterns at `(d, u)`
- Reports progress per combination to stderr

After all combinations are processed, a single BH step-up correction is applied to the pooled p-values from every combination, so the `padj` column reflects FDR control over the full search.

**`--dedup`:** After BH correction the results are sorted by `padj` ascending, so the first occurrence of each `(def, word)` key is already the best-supported one. `--dedup` then collapses duplicate defined-base words, reducing output size when many gap arrangements detect the same underlying sequence motif.

```bash
# Default sweep: def ∈ {6,8}, undef ∈ {2,4,...,def}
imago sweep bound.fa --bg upstream.fa

# Narrow sweep, strict FDR, top 50
imago sweep chip.fa --bg input.fa --defs 6 --max-undef 8 --max-padj 0.05 --top 50

# Wide sweep across two def values, dedup by defined bases
imago sweep bound.fa --bg genome.fa --defs 6 8 --max-undef 8 --dedup --top 100

# Double-strand with min log₂ filter
imago sweep chip.fa --bg input.fa --strand double --min-log2 1.0 --max-padj 0.1

# Occurrence-count mode (genome vs genome)
imago sweep promoters.fa --bg intergenic.fa --no-presence --top 200
```

> **Choosing parameters:** Start with `--defs 6 8 --max-undef 8` as a broad first pass. If a signal is detected, narrow to the `(def, undef)` with the most significant hits and run `imago match` to compare against known IUPAC motifs.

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
