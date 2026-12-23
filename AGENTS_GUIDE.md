# imago — Agent Guide

This document is written for an AI agent that needs to run imago autonomously. It covers the conceptual model, every subcommand and flag, file formats, decision logic, composable pipelines, and common failure modes. Read this in full before issuing any imago commands.

---

## 1. What imago does

imago builds **spaced-word frequency models** from DNA sequences and uses them to score, compare, or enrich sequences. The core output is a floating-point **image vector**: one value per base position in a query sequence, where each value encodes how frequently the local sequence context appears in a reference corpus.

Three concepts underlie everything:

**Spaced word.** A spaced word is defined by a *pattern* of `O` (defined position) and `-` (gap). The pattern `OO--OO` reads bases at positions 0, 1, 4, 5 and ignores 2 and 3. Two sequences that differ only at gap positions produce the same spaced word — giving tolerance for substitutions and indels in those positions.

**Frequency matrix.** For each pattern, imago slides the pattern across every sequence in a corpus and counts how often each distinct spaced word occurs. The result is a 2D array: `4^(def/2) × 4^(def/2)` cells. Each cell stores the total count across the corpus. Scoring a new sequence means looking up each position's spaced word in this matrix.

**Image vector.** Scoring a sequence produces one float per base: the (normalized) corpus frequency of the spaced word centered at that position, averaged across all patterns. High values = frequently seen context. Low values = rare or novel context.

---

## 2. Parameters you will choose on every run

### `def` and `undef`

`--def N` sets the number of defined positions (must be even, minimum 4).
`--undef N` sets the number of gap positions (must be even, minimum 2).
Pattern length = `def + undef`. Matrix size = `4^(def/2) × 4^(def/2)`.

| def | undef | Patterns | Matrix cells | Use case |
|-----|-------|----------|--------------|----------|
| 4   | 2     | 3        | 4×4 = 16     | Toy / testing |
| 6   | 4     | 6        | 64×64 = 4096 | Short motifs, fast |
| 6   | 6     | 10       | 64×64        | Good default for TF motifs |
| 8   | 4     | 6        | 256×256      | Medium specificity |
| 8   | 8     | 35       | 256×256      | High sensitivity |
| 10  | 6     | 21       | 1024×1024    | Long patterns, more RAM |

**Rule of thumb:** start with `def=6 undef=6`. If the signal is too noisy, increase `def` for higher specificity. If you are missing hits, increase `undef` for more positional tolerance.

Number of patterns for given `def` and `undef`:
```
C(def/2 + undef/2 - 1,  def/2 - 1)
```

### `--strand`

`single` (default) — counts words on the forward strand only.
`double` — folds each word with its reverse complement; the canonical word (the lexicographically smaller of the two) is counted. Use for most genomic applications. Roughly halves matrix storage.

### `--count-mode`

`occurrences` (default) — counts total word occurrences. Use for scoring / image vectors.
`presence` — counts how many sequences contain each word (binary per sequence). Use for `enrich`.
`both` — stores both counts. Required to use `--metric prevalence` or `--metric multiplicity` at score time, and to use presence-based `enrich`.

---

## 3. File formats

### Input sequences
Any FASTA or FASTQ file, plain or gzip-compressed. All subcommands accept multiple input files as positional arguments; they are concatenated into a single corpus. Non-ACGT bases are silently skipped (windows containing them yield no word).

### `.imago` matrix files
Binary format. Magic bytes identify the version:
- `IMAGO\x01\x00\x00` — v1: occurrence counts only
- `IMAGO\x02\x00\x00` — v2: adds per-word presence counts and nRecords
- `IMAGO\x03\x00\x00` — v3: adds provenance (imago version string, input paths)
- `IMAGO\x04\x00\x00` — v4 (current): adds `isLogRatio` flag for log-ratio matrices from `compare`

All versions are backward-compatible. `imago info` reads any version. Files are named `<patternString>.imago`, e.g., `OOO------OOO.imago`.

**Important:** matrices produced by `imago compare` store `float32` values bit-cast to `uint32`. They are auto-detected via the `isLogRatio` flag in v4 format. Do not mix compare-output matrices and regular matrices in the same `--matrix-dir`.

### Output formats (`--out-fmt`)

| Value | Extension | Description |
|-------|-----------|-------------|
| `float` | `.float` | Raw binary array of float32 values, one per base position. No header. |
| `tsv` | `.tsv` | Tab-separated: column 0 = `pos`, column 1 = sequence name, then one float per line. Header included. |
| `bedgraph` | `.bedgraph` | UCSC bedGraph: `chrom start end value`. Requires `--chrom`. |

Float files are compact (~4 bytes/base) and required by `imago regions` and `imago hist`. TSV is easier for downstream Python/R work. bedGraph loads directly into IGV.

---

## 4. Subcommand reference

### `imago list`

Enumerate patterns. No files needed.

```
imago list --def 6 --undef 6
```

| Flag | Default | Notes |
|------|---------|-------|
| `--def` / `-d` | 8 | Defined positions |
| `--undef` / `-u` | 4 | Gap positions |
| `--maxUndef` / `-m` | -1 | If ≥ 0, enumerate all undef from 2 to this value |
| `--maxPat` | 0 | Limit to N patterns (0 = all) |
| `--locked` / `-l` | true | Only full-length patterns (undef = exactly N) |
| `--patFile` / `-p` | — | Load custom patterns from a file (one per line) |
| `--lengths` | false | Print total pattern length alongside each pattern |

Output: index and pattern string on each line, e.g. `0   OOO------OOO`.

---

### `imago build`

Build frequency matrices from a corpus. Writes one `.imago` file per pattern.

```
imago build corpus.fa --def 6 --undef 6 --out-dir matrices/
```

| Flag | Default | Notes |
|------|---------|-------|
| `--def` / `-d` | 8 | |
| `--undef` / `-u` | 4 | |
| `--maxUndef` / `-m` | -1 | Sweep undef 2..maxUndef |
| `--maxPat` | 0 | |
| `--locked` / `-l` | true | |
| `--strand` / `-s` | `single` | `single` or `double` |
| `--patFile` / `-p` | — | Custom pattern file |
| `--count-mode` / `-c` | `occurrences` | `occurrences`, `presence`, or `both` |
| `--out-dir` / `-o` | `matrices` | Output directory (created if absent) |
| `--max-seqs` | 0 | Subsample corpus to N sequences (0 = no limit) |
| `--seed` | 0 | Random seed for subsampling |
| `--jobs` / `-j` | 0 | Thread count (0 = use pool default) |
| `--verbose` / `-v` | false | Print progress |

**When to use `--count-mode both`:** any time you will later run `imago enrich` (presence mode) or use `--metric prevalence`/`--metric multiplicity` at score time. It costs roughly 2× memory and negligible extra time.

---

### `imago score`

Score sequences against existing matrices on disk.

```
imago score query.fa --matrix-dir matrices/ --out-fmt tsv --out-dir vectors/
```

| Flag | Default | Notes |
|------|---------|-------|
| `--matrix-dir` / `-m` | `matrices` | Directory of `.imago` files |
| `--out-dir` / `-o` | `vectors` | Output directory |
| `--out-fmt` | `float` | `float`, `tsv`, or `bedgraph` |
| `--average` / `-a` | 0 | Centered moving average window (0 = off) |
| `--chrom` / `-c` | `chr1` | Chromosome name for bedgraph output |
| `--min-len` | 0 | Skip sequences shorter than N bases |
| `--normalize` / `-n` | true | Divide by validWindows count |
| `--metric` | `abundance` | `abundance`, `prevalence`, or `multiplicity` |
| `--log-scale` | false | Apply log1p to scores |
| `--min-prevalence` | 0.0 | Zero out positions where word prevalence < threshold |
| `--verbose` / `-v` | false | |

`--metric prevalence` and `--metric multiplicity` require matrices built with `--count-mode both` (or `presence`). imago will warn and fall back to abundance if support data is absent.

---

### `imago run`

In-memory combined build + score. No matrices written to disk. Equivalent to `build` + `score` in one command.

```
imago run corpus.fa --def 6 --undef 6 --out-fmt bedgraph --out-dir bg/
```

Accepts all flags from both `build` and `score`. Use when you do not need to reuse the matrices.

---

### `imago info`

Print metadata for one or more `.imago` files.

```
imago info matrices/*.imago
```

No flags. Output includes: pattern, def/undef, strand, valid windows, matrix dim, row storage (square/triangular), count mode, nRecords, provenance (version, input paths), isLogRatio flag.

Use this to verify a matrix directory before scoring, to check whether presence data is available, and to confirm whether a matrix is a log-ratio matrix.

---

### `imago estimate`

Estimate RAM usage before building. No files needed.

```
imago estimate --def 8 --undef 8 --strand double --count-mode both
```

| Flag | Default | Notes |
|------|---------|-------|
| `--def` / `-d` | 8 | |
| `--undef` / `-u` | 4 | |
| `--maxUndef` / `-m` | -1 | |
| `--strand` / `-s` | `single` | |
| `--count-mode` / `-c` | `occurrences` | |
| `--genome-len` / `-g` | 0 | Corpus size in bases (for Poisson λ estimate) |

Always run this before building with `def ≥ 10` or `--strand double`. Matrix storage scales as `4^def` for single-strand and `~4^def / 2` for double-strand.

---

### `imago compare`

Build log-ratio matrices from two corpora. Output is a set of `.imago` files whose cell values are `float32` log-ratios stored as bit-cast `uint32`.

```
imago compare --srcA mat_a/ --srcB mat_b/ --out-dir logratio/
```

| Flag | Default | Notes |
|------|---------|-------|
| `--srcA` / `-s` | — | Matrix directory for corpus A |
| `--srcB` | — | Matrix directory for corpus B |
| `--out-dir` / `-o` | `logratio` | Output directory |
| `--pseudo` / `-p` | 0.1 | Pseudocount fraction (applied relative to max freq) |
| `--verbose` / `-v` | false | |

Cell value formula:
```
score(w) = log( (freq_A(w) + floor) / (freq_B(w) + floor) )
```
where `floor = pseudo × max(freq_A, freq_B)`, or `pseudo` itself if both are zero.

Output matrices are tagged with `isLogRatio=true` (v4 format). `imago score`, `imago words`, and `imago match` all auto-detect this flag and interpret values correctly. The `--log-ratio` flag on those commands is still accepted for older v1–v3 compare outputs.

Positive values in the resulting image vector → sequence looks more like corpus A.
Negative values → looks more like corpus B.

---

### `imago words`

Decode matrix cells into a ranked word table.

```
imago words matrices/ --top 50
imago words matrices/ --top 20 --positions genome.fa > hits.bed
```

| Flag | Default | Notes |
|------|---------|-------|
| `--top` / `-t` | 0 | Emit top N rows (0 = all) |
| `--min-score` / `-m` | 0.0 | Minimum frequency/log-ratio to include |
| `--min-prev` | 0.0 | Minimum prevalence to include (requires support data) |
| `--log-ratio` / `-l` | false | Treat cell values as float32 bit-patterns (auto-detected for v4) |
| `--expand-rc` / `-e` | false | Also print the reverse-complement word as a separate column |
| `--no-header` / `-n` | false | Suppress TSV header |
| `--positions` / `-p` | — | FASTA file(s) to rescan for BED6 coordinate export (repeatable) |

**Output columns (TSV):**
`pattern`, `word`, `count`, `freq`, `prevalence` (if support data present)

**BED6 output (with `--positions`):**
`chrom  start  end  word  score  strand`
Strand is `.` for single-strand matrices; `+`/`-` for double-strand canonical orientation.

Coordinates are 0-based half-open (`[start, end)`), following the BED convention.

---

### `imago enrich`

One-sided enrichment test: which words are more common in foreground than background?

```
# In-memory FASTA build (most common):
imago enrich fg.fa --bg bg.fa --def 6 --undef 6 --max-padj 0.05 --top 50

# Pre-built matrices:
imago enrich --mat-fg fg_matrices/ --mat-bg bg_matrices/ --max-padj 0.05
```

| Flag | Default | Notes |
|------|---------|-------|
| `--bg` / `-b` | REQUIRED | Background FASTA file(s) |
| `--mat-fg` / `-m` | — | Pre-built fg matrix directory (alternative to positional fg) |
| `--mat-bg` | — | Pre-built bg matrix directory |
| `--def` / `-d` | 8 | (FASTA mode only) |
| `--undef` / `-u` | 4 | (FASTA mode only) |
| `--max-undef` | -1 | Sweep undef 2..N (FASTA mode) |
| `--max-pat` | 0 | |
| `--locked` / `-l` | true | |
| `--strand` / `-s` | `single` | |
| `--pat-file` / `-p` | — | |
| `--top` / `-t` | 0 | |
| `--min-log2` | -Inf | Minimum log₂ enrichment |
| `--max-padj` | 1.0 | Maximum BH-adjusted p-value |
| `--no-header` / `-n` | false | |
| `--presence` | true | Use Fisher exact (presence mode). `--no-presence` → z-test on counts |

**Statistical model:**

Presence mode (default, `--presence`):
- Each sequence is a binary observation: does it contain word `w` at least once?
- 2×2 contingency table: `a` = fg sequences with word, `b` = fg without, `c` = bg with, `d` = bg without
- One-sided Fisher's exact test: P(X ≥ a | marginals)
- Requires matrices built with `--count-mode both` or `presence`. In-memory builds use `both` automatically.

Occurrence mode (`--no-presence`):
- Uses raw occurrence counts as numerators; total valid windows as denominators
- Two-proportion z-test: P(fg proportion > bg proportion)
- Appropriate for genome-vs-genome comparisons

BH FDR is applied jointly across all words from all patterns. The comment line above the TSV header reports the test type and sequence/window counts.

**Output columns (TSV):**
`pattern`, `word`, `fg_count`, `fg_total`, `bg_count`, `bg_total`, `log2_enrichment`, `pval`, `padj`

---

### `imago sweep`

Parameter sweep: runs `enrich` for every `(def, undef)` combination and applies a **single joint BH correction** across all results.

```
imago sweep fg.fa --bg bg.fa --defs 6 8 --max-undef 8 --max-padj 0.05 --dedup --top 50
```

| Flag | Default | Notes |
|------|---------|-------|
| `--bg` / `-b` | — | Background FASTA file(s) |
| `--defs` / `-d` | `6,8` | Def values to sweep (append multiple: `-d 6 -d 8 -d 10`) |
| `--max-undef` / `-m` | -1 (= def) | Maximum undef; sweeps from 2 to this in steps of 2 |
| `--locked` / `-l` | true | |
| `--strand` / `-s` | `single` | |
| `--top` / `-t` | 0 | |
| `--min-log2` | -Inf | |
| `--max-padj` | 1.0 | |
| `--presence` / `-p` | true | |
| `--dedup` | false | Keep only the best row per `(def, word)` key |
| `--no-header` / `-n` | false | |

**Why joint BH matters:** running `imago enrich` separately for each `(def, undef)` and then combining results inflates the false-discovery rate — you are effectively running multiple tests and picking the best without accounting for multiplicity across the grid. `sweep` pools all words before correction, giving valid FDR control over the entire search.

**`--dedup` logic:** after sorting by `padj` ascending, the first occurrence of each `(def, word)` key is kept. Because sorting is done before dedup, the surviving row is always the best-supported gap arrangement for that defined-base word.

**Output columns (TSV):** `def`, `undef`, `pattern`, `word`, `fg_count`, `fg_total`, `bg_count`, `bg_total`, `log2_enrichment`, `pval`, `padj`

---

### `imago match`

Score every word in a matrix directory against an IUPAC consensus motif.

```
imago match matrices/ --motif CGGNNNNNNNNNNNCCG --top 20
imago match logratio/ --motif TGASTCAG --min-compat 0.8
```

| Flag | Default | Notes |
|------|---------|-------|
| `--motif` / `-m` | — | IUPAC string (must equal pattern length) |
| `--top` / `-t` | 0 | Emit top N rows |
| `--min-compat` | 0.0 | Minimum compatibility score |
| `--min-score` | 0.0 | Minimum word frequency/log-ratio |
| `--min-prev` | 0.0 | Minimum prevalence |
| `--log-ratio` / `-l` | false | Treat cells as log-ratios (auto-detected for v4) |
| `--both-orient` / `-b` | true | Test both forward and RC orientations, report maximum |
| `--no-header` / `-n` | false | |

**Compatibility formula:**
```
compatibility(w, motif) = (number of defined positions where base satisfies IUPAC code) / def
```

IUPAC codes recognized: A C G T U R Y S W K M B D H V N (case-insensitive). N = wildcard (always matches). The motif string must be at least as long as the pattern; only the positions corresponding to the pattern's defined positions are compared.

**Output columns (TSV):** `pattern`, `word`, `compatibility`, `score`, `prevalence` (if available)

---

### `imago regions`

Extract or mask high-scoring regions from a binary float image vector.

```
imago regions --vector-file vectors/seq.float --fasta-file corpus.fa \
  --threshold 0.0004 --min-len 50 --gap-max 10 --mode repeat
```

| Flag | Default | Notes |
|------|---------|-------|
| `--vector-file` / `-v` | — | Binary `.float` file from `imago score` |
| `--fasta-file` / `-f` | — | Original FASTA (for sequence extraction) |
| `--threshold` / `-t` | 0.5 | Score threshold for a position to be "high" |
| `--min-len` / `-m` | 50 | Minimum region length in bases |
| `--gap-max` / `-g` | 5 | Maximum gap of low-scoring bases within a region |
| `--edge` / `-e` | 0 | Extend region by N bases on each side |
| `--purity` / `-p` | 80.0 | Minimum % of positions above threshold within a merged region |
| `--mode` | `repeat` | `repeat` = extract high-scoring regions; `filter` = mask them with `--mask-char` |
| `--mask-char` | `N` | Character used in filter mode |

Output in `repeat` mode: FASTA records with header `>name:start-end  len=N`.
Output in `filter` mode: the full FASTA with high-scoring bases replaced by `--mask-char`.

---

### `imago hist`

Print a histogram of values in a binary `.float` image vector.

```
imago hist --vector-file vectors/seq.float --bins 20 --max-val 0.001
```

| Flag | Default | Notes |
|------|---------|-------|
| `--vector-file` / `-v` | — | Binary `.float` file |
| `--bins` / `-b` | 20 | Number of histogram bins |
| `--max-val` / `-m` | 1.0 | Upper bound of histogram range |

Use this to choose a `--threshold` for `imago regions` before committing to a run.

---

### `imago poisson`

Print a theoretical Poisson distribution of word counts for a random genome.

```
imago poisson --genome-len 3000000000 --def 8 --strand double --steps 20
```

| Flag | Default | Notes |
|------|---------|-------|
| `--genome-len` / `-g` | 0 | Genome size in bases |
| `--def` / `-d` | 8 | |
| `--strand` / `-s` | `single` | |
| `--steps` | 50 | Number of k values to tabulate |

The Poisson mean λ = genomeLen / 4^def (single-strand) or / 2^def (double-strand). Use this to estimate what count is "normal" before interpreting image vector values.

---

## 5. Decision trees

### I want to find repeat regions in a genome

```
1. imago estimate --def 6 --undef 6              # check RAM
2. imago build genome.fa --def 6 --undef 6 --out-dir matrices/
3. imago score genome.fa --matrix-dir matrices/ --out-fmt float --out-dir floats/
4. imago hist --vector-file floats/<name>.float --bins 30 --max-val 0.001
5. imago regions --vector-file floats/<name>.float --fasta-file genome.fa \
     --threshold <chosen> --min-len 100 --mode repeat > repeats.fa
```

### I want to find enriched words in ChIP-seq peaks vs background

```
1. imago sweep peaks.fa --bg background.fa \
     --defs 6 8 --max-undef 8 --max-padj 0.05 --dedup --top 50
   # Identify best (def, undef) from the output's leading rows.

2. imago enrich peaks.fa --bg background.fa \
     --def <best_d> --undef <best_u> --max-padj 0.05 --top 100

3. # Optional: validate against a known motif
   imago match matrices/ --motif <IUPAC> --top 50 --min-compat 0.7

4. # Optional: get genomic coordinates of top words
   imago words matrices/ --top 20 --positions genome.fa > top_words.bed
```

### I want to compare two species / two conditions positionally

```
1. imago build speciesA.fa --def 6 --undef 6 --out-dir matA/
2. imago build speciesB.fa --def 6 --undef 6 --out-dir matB/
3. imago compare --srcA matA/ --srcB matB/ --out-dir logratio/
4. imago score query.fa --matrix-dir logratio/ --out-fmt bedgraph --chrom chrX
   # Positive = looks like A; negative = looks like B
```

### I want to know which words are most prevalent across sequences (not just frequent)

```
1. imago build corpus.fa --def 6 --undef 6 --count-mode both --out-dir matrices/
2. imago words matrices/ --top 50 --min-prev 0.5
   # Shows words present in ≥50% of corpus sequences
3. imago score query.fa --matrix-dir matrices/ --metric prevalence --out-fmt tsv
   # Image vector values = fraction of corpus sequences containing the word
```

---

## 6. Composable pipeline patterns

### Filter enriched words to motif-compatible hits

```bash
imago enrich fg.fa --bg bg.fa --top 200 --no-header \
  | awk '{print $2}' \
  | sort -u > candidates.txt

imago match matrices/ --motif CGGNNNNNNNNNNNCCG --no-header \
  | awk 'NR==FNR{w[$1]=1; next} ($2 in w)' candidates.txt - \
  | sort -k3,3rn | head -20
```

### BED output → bedtools intersection

```bash
imago words matrices/ --top 50 --positions genome.fa \
  | bedtools intersect -a stdin -b peaks.bed -wa \
  | sort -k5,5rn | head -20
```

### bedGraph → bigWig for UCSC / IGV

```bash
imago score genome.fa --matrix-dir matrices/ --out-fmt bedgraph \
  --chrom chr4 --out-dir bg/
bedGraphToBigWig bg/seq.bedgraph chrom.sizes seq.bw
```

### Reuse matrices for multiple query files

```bash
imago build corpus.fa --def 8 --undef 6 --count-mode both --out-dir matrices/
for f in queries/*.fa; do
  imago score "$f" --matrix-dir matrices/ --out-fmt tsv --out-dir vectors/
done
```

---

## 7. Flag aliases and shorthand

cligen supports unambiguous prefix matching on flag names. These all work:

```
--def           -d
--undef         -u
--out-dir       -o
--matrix-dir    -m (score/run)
--strand        -s
--verbose       -v
--top           -t
--no-header     -n
```

Multi-value flags (like `--bg` in `enrich` and `--defs` in `sweep`) are appended by repeating the flag:
```
imago enrich fg.fa --bg bg1.fa --bg bg2.fa
imago sweep fg.fa --defs 6 --defs 8 --defs 10
```

---

## 8. Common mistakes and how to avoid them

| Mistake | Symptom | Fix |
|---------|---------|-----|
| Running `enrich` with matrices built in `--count-mode occurrences` and `--presence` | Warning: "Foreground matrices have no presence data; falling back to z-test" | Rebuild with `--count-mode both`, or use `--no-presence` deliberately |
| Scoring with a log-ratio matrix directory and not expecting signed values | Vector values look wrong (very large or negative) | Verify with `imago info`: `isLogRatio: true` means v4 auto-detection will handle it; for older compare outputs use `--log-ratio` |
| Mixing single-strand and double-strand matrices in one directory | `imago score` loads matrices silently; results are wrong | Never mix strands in a single `--matrix-dir` |
| Using `--metric prevalence` with no support data | Returns all zeros | Check `imago info` for `count mode: both` before scoring |
| `sweep --defs` with an odd value | Error: "must be even; got N" | Only even values for `--def` and `--defs` |
| Forgetting `--bg` on `enrich` | Error at startup | `--bg` is REQUIRED in FASTA mode |
| `--max-undef` smaller than 2 | No patterns generated | Minimum meaningful undef is 2 |
| Running `imago words --positions` without enough positional FASTA | BED output is empty | The `--positions` FASTA must contain the sequences used to build the matrices |

---

## 9. Output interpretation

### Image vector values
- Near zero: the spaced word at this position is rare in the corpus (novel or unique region)
- High: frequently seen word (repetitive, conserved, or high-copy region)
- After `imago compare`: positive = looks like corpus A; negative = looks like corpus B

### `enrich` / `sweep` output
- `log2_enrichment`: log₂(fg\_freq / bg\_freq). Positive = enriched in fg. `Inf` = word absent from bg.
- `pval`: raw one-sided p-value from Fisher exact (presence mode) or z-test (occurrence mode)
- `padj`: BH-corrected FDR. Use this for all threshold decisions, not raw `pval`. Values > 0.05 are generally not significant.

### `match` compatibility
- 1.0: every defined base satisfies the IUPAC code — a perfect motif hit
- 0.5–0.9: partial match — may still be biologically relevant depending on the degenerate positions
- < 0.5: low compatibility — word is likely unrelated to the motif

---

## 10. Versioning and format stability

The current version is **0.3.0**. The `.imago` format is at **v4**. All prior versions (v1–v3) load correctly. New releases will add new magic versions if the format changes; v4 files will continue to load in future releases.

The `IMAGO_VERSION` string is embedded in every matrix file at build time and reported by `imago info`. Use it to verify that matrices in a directory were built with a consistent version of imago.
