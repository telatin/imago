---
layout: default
title: Tutorial
---

# Tutorial

This walkthrough takes you from a raw FASTA file to annotated repeat regions, covering every major subcommand along the way. We use the bundled `test.fa` — three *Arabidopsis thaliana* chromosome 4 regions — but every command works identically on any FASTA or FASTQ input, plain or gzip-compressed.

---

## Prerequisites

Build imago and confirm it runs:

```bash
nimble install cligen readfx malebolgia
nim c -d:release -o:imago imago.nim
./imago --help
```

Expected output:

```
imago — spaced-word image vectors for DNA sequences v1.0.0
Usage:
  imago {SUBCMD}  [sub-command options & parameters]
where {SUBCMD} is one of:
  help     print comprehensive or per-cmd help
  list     Enumerate reverse-symmetric spaced-word patterns
  build    Build frequency matrices from FASTA/FASTQ corpus
  score    Score sequences → image vectors using saved matrices
  run      Combined count + score pipeline (in-memory matrices)
  info     Show metadata of .imago matrix files
  regions  Find over-represented regions from image vectors
  compare  Log-ratio comparison of two matrix sets
  hist     Histogram of image-vector values
  poisson  Theoretical Poisson word-count distribution
```

---

## Step 1 — Understand your patterns

Before counting anything, it is worth seeing the pattern ensemble you will be working with. `imago list` prints every reverse-symmetric gapped pattern for a given `def` and `undef`:

```bash
imago list --def 6 --undef 6
```

```
0   OOO------OOO
1   OO-O----O-OO
2   OO--O--O--OO
3   OO---OO---OO
4   O-OO----OO-O
5   O-O-O--O-O-O
6   O-O--OO--O-O
7   O--OO--OO--O
8   O--O-OO-O--O
9   O---OOOO---O
```

Ten patterns, each 12 bases long, each reading 6 bases and skipping 6. Notice they all start and end with `O`, and they are all palindromes (reversing the string gives the same pattern). This is the reverse-symmetry property: each pattern has the same structure as its reverse complement, so double-strand counting needs no deduplication.

The count of 10 follows from the combinatorics: `C(def/2 + undef/2 − 1, def/2 − 1)` = `C(5, 2)` = 10.

Add `--lengths` to confirm every pattern is 12 bases:

```bash
imago list --def 6 --undef 6 --lengths
```

```
0   OOO------OOO   12
1   OO-O----O-OO   12
...
```

---

## Step 2 — Build frequency matrices

Now count how often each spaced word appears across the entire corpus. All three sequences in `test.fa` contribute to a **shared** model — the matrix is corpus-level, not per-sequence.

```bash
imago build test.fa --def 6 --undef 6 --out-dir matrices/ --verbose
```

```
• 10 pattern(s)  strand=single  def=6  undef=6  seqs=3
• Building 10 pattern(s) in parallel [pool≤8 threads]…
• Done. 10 matrices → matrices/  (6 ms, 0 ms/pattern)
```

All ten patterns are counted simultaneously. The `seqs=3` line confirms imago read all three sequences before dispatching any work. Each matrix is saved as `matrices/<pattern>.imago`.

<div class="tip">
<p>The parallel speedup is most visible on larger inputs. On a 10 MB synthetic genome with <code>def=8 undef=4</code>, imago processes 10 patterns in 192 ms vs 921 ms sequentially — a ~5× speedup on 8 cores.</p>
</div>

---

## Step 3 — Inspect the matrices

`imago info` reads the metadata stored in each `.imago` file:

```bash
imago info matrices/*.imago
```

```
matrices/OOO------OOO.imago
  pattern      : OOO------OOO
  def / undef  : 6 / 6
  total length : 12
  strand       : single
  valid windows: 169857
  matrix dim   : 64 × 64  (4^3)
  row storage  : square (single-strand)

matrices/OO-O----O-OO.imago
  ...
  valid windows: 169857
  ...
```

A few things to notice:

- **valid windows** is identical across all patterns (169 857). Every pattern has the same length (12), so the number of complete windows in the corpus is the same for all of them. This is a quick sanity check.
- **matrix dim** is 64 × 64 because `def/2 = 3` defined positions on each half → `4^3 = 64` possible half-words.
- **row storage: square** means single-strand mode. Double-strand mode would show *triangular* and roughly half the row count.

---

## Step 4 — Score sequences

With matrices on disk, score any FASTA file against them:

```bash
imago score test.fa \
  --matrix-dir matrices/ \
  --out-dir vectors/ \
  --out-fmt tsv \
  --verbose
```

```
• Loading 10 matrix file(s)…
• wrote vectors/NC_003076_region1.tsv
• wrote vectors/NC_003076_region2.tsv
• wrote vectors/NC_003076_region3.tsv
```

Each TSV has one row per sequence position. Open `vectors/NC_003076_region1.tsv`:

```
pos     NC_003076_region1
0       0.00000000
1       0.00000000
2       0.00000000
3       0.00000000
4       0.00000000
5       0.00000000
6       1.7643e-05
...
52849   0.00000000
```

Positions 0–5 are zero because the 12-base pattern needs at least 12 positions to place its first window center at position 6. The sequence has 52 850 positions; the vector is 52 851 lines (including header).

---

## Step 5 — Explore the value distribution

Before deciding on a threshold for region detection, look at the histogram of vector values:

```bash
# Score to binary float first
imago score test.fa --matrix-dir matrices/ --out-dir floats/ --out-fmt float

# Then histogram
imago hist -v floats/NC_003076_region1.float --bins 20 --max-val 0.001
```

```
# floats/NC_003076_region1.float  n=52850  bins=20  range=[0.000,0.001]
# bin_lo    bin_hi    count   freq
0.000000  0.0000500  51423   0.97291
0.0000500 0.000100   839     0.01588
0.000100  0.000150   362     0.00685
0.000150  0.000200   118     0.00223
0.000200  0.000250   67      0.00127
...
```

Most positions have very low scores (the corpus is a mixture of coding and non-coding sequence, so no single spaced word dominates). The long tail at higher values marks positions whose local sequence context is unusually frequent in the corpus.

---

## Step 6 — Use the Poisson model to pick a threshold

Before looking at the data, the Poisson distribution gives a theoretical expectation for word counts in a random genome:

```bash
imago poisson --genome-len 172000 --def 6 --strand single --steps 15
```

```
# genome=172000  def=6  strand=single  λ=41.99
# k          (k+1)/genome    P(k)
0            5.81e-06        5.79e-19
...
42           2.50e-04        6.11e-02   ← near-peak
60           3.57e-04        5.85e-04
80           4.71e-04        1.07e-07
```

λ ≈ 42 is the expected count for a uniformly random genome of this size. A score far above the mean (say, > 2λ normalized by window count) is a signal of genuine repetitiveness. For this small corpus, that translates to a threshold around `0.0002` to `0.0005` after normalization.

---

## Step 7 — Extract repeat regions

```bash
imago regions \
  -v floats/NC_003076_region1.float \
  -f test.fa \
  --threshold 0.0004 \
  --min-len 50 \
  --gap-max 10 \
  --mode repeat
```

```
>NC_003076_region1:12340-12620  len=280
ACGTACGTACGT...
>NC_003076_region1:34110-34290  len=180
TTAGGGTTAGGG...
```

Each output record shows the source sequence name, coordinates (0-based), and length. Switch `--mode filter` to output the whole sequence with repeat regions replaced by `N`:

```bash
imago regions \
  -v floats/NC_003076_region1.float \
  -f test.fa \
  --threshold 0.0004 \
  --mode filter \
  --mask-char N > NC_003076_region1.masked.fa
```

---

## Step 8 — All in one with `run`

For exploratory work, `imago run` does everything in a single command without touching the disk for matrices:

```bash
imago run test.fa \
  --def 6 \
  --undef 6 \
  --out-fmt bedgraph \
  --out-dir bg/
```

```
• 10 pattern(s)  strand=single  out-fmt=bedgraph  seqs=3
• Phase 1/2: counting [pool≤8 threads]…
•   3 sequences counted in 5 ms
• Phase 2/2: scoring…
• Done. 11 ms total
```

Load the resulting `.bedgraph` files directly in IGV or convert with `bedGraphToBigWig`.

---

## Step 9 — Double-strand mode

For genomes where both strands carry signal (almost always), enable double-strand counting:

```bash
imago build test.fa \
  --def 6 --undef 6 \
  --strand double \
  --out-dir matrices_ds/

imago info matrices_ds/OOO------OOO.imago
```

```
matrices_ds/OOO------OOO.imago
  pattern      : OOO------OOO
  strand       : double
  valid windows: 169857
  matrix dim   : 64 × 64  (4^3)
  row storage  : triangular (double-strand, ≈half size)
```

The *triangular* row storage reflects canonical-word folding: for each pair `(w, rc(w))`, only the smaller index is stored. Memory usage is roughly halved and counting is unbiased with respect to strand.

---

## Step 10 — Prevalence and multiplicity profiles

By default imago records total occurrence counts. To also track how many sequences contain each word, rebuild with `--count-mode both`:

```bash
imago build test.fa \
  --def 6 --undef 6 \
  --count-mode both \
  --out-dir matrices_prev/
```

`imago info` now shows the extra data stored in each matrix:

```
matrices_prev/OOO------OOO.imago
  pattern      : OOO------OOO
  ...
  valid windows: 169857
  records      : 3
  count mode   : both
  prevalence   : yes
  ...
```

Score with `--metric prevalence` to get a vector where each position holds R/M — the fraction of corpus sequences containing the word centered at that position:

```bash
imago score test.fa \
  --matrix-dir matrices_prev/ \
  --metric prevalence \
  --out-fmt tsv \
  --out-dir prev_vectors/
```

Or use `--metric multiplicity` to get C/R, the mean number of copies per carrier sequence. High multiplicity identifies words that are tandemly repeated within individual sequences rather than spread across the corpus.

```bash
imago score test.fa \
  --matrix-dir matrices_prev/ \
  --metric multiplicity \
  --out-fmt tsv \
  --out-dir mult_vectors/
```

The same `--metric` flag works with `imago run` for a single-command workflow:

```bash
imago run test.fa \
  --def 6 --undef 6 \
  --count-mode both \
  --metric prevalence \
  --out-fmt tsv
```

<div class="tip">
<p>Use <strong>abundance</strong> to find frequently occurring words in the corpus. Use <strong>prevalence</strong> to find words shared across many sequences. Use <strong>multiplicity</strong> to identify tandem-repeat hotspots within individual sequences.</p>
</div>

---

## Step 11 — Comparative analysis

Suppose you have two corpora — one repeat-rich, one unique-sequence — and you want to highlight positions in a query that look like repeats relative to unique sequence:

```bash
# Build matrices from each corpus
imago build repeats.fa  --out-dir mat_repeats/
imago build unique.fa   --out-dir mat_unique/

# Compute log-ratio matrices
imago compare --srcA mat_repeats/ --srcB mat_unique/ --out-dir logratio/

# Score the query with log-ratio matrices
imago score query.fa --matrix-dir logratio/ --out-fmt bedgraph --chrom chr4
```

Positive bedGraph values → positions that look more like repeats.
Negative values → positions that look more like unique sequence.

---

## Next steps

- Run `imago <subcommand> --help` for the full option list of any command.
- See the [Concepts](../concepts/) page for the mathematics behind the method, including the abundance / prevalence / multiplicity framework.
- See the [Usage](../usage/) page for a complete reference of every option.
- For large genomes, compile with a larger thread pool: `nim c -d:release -d:ThreadPoolSize=24 -o:imago imago.nim`.
