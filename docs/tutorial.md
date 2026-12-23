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
imago — spaced-word image vectors for DNA sequences v0.3.0
Usage:
  imago {SUBCMD}  [sub-command options & parameters]
where {SUBCMD} is one of:
  help     print comprehensive or per-cmd help
  list     Enumerate reverse-symmetric spaced-word patterns
  build    Build frequency matrices from FASTA/FASTQ corpus
  score    Score sequences → image vectors using saved matrices
  run      Combined count + score pipeline (in-memory matrices)
  info     Show metadata of .imago matrix files
  estimate Estimate memory requirements before building
  regions  Find over-represented regions from image vectors
  compare  Log-ratio comparison of two matrix sets
  words    Decode matrix cells → ranked word table (TSV)
  enrich   Test spaced-word enrichment: fg vs bg corpus (Fisher/z-test + BH FDR)
  sweep    Sweep (def,undef) parameter space; joint BH FDR across all combinations
  match    Rank spaced words by compatibility with an IUPAC motif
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

---

## Step 12 — Decode top words from a matrix

The `imago words` subcommand reads a matrix directory and prints the most frequent canonical spaced words as a ranked TSV — useful for understanding what your corpus model has learned before you run any enrichment test.

```bash
imago words matrices/ --top 10
```

```
pattern         word          count    freq          prevalence
OOO------OOO    ACG---ACG     14823    8.72e-05      .
OO-O----O-OO    AT----ATAT    11042    6.50e-05      .
...
```

The `prevalence` column is `.` here because the matrices were built without `--count-mode both`. Rebuild with that flag and prevalence is filled in automatically. Add `--log-ratio` to decode a log-ratio matrix from `imago compare` — scores are then in log₂ units rather than frequencies.

To export the genomic coordinates of every occurrence of the top 20 words as a BED file:

```bash
imago words matrices/ --top 20 --positions test.fa > top_words.bed
```

```
NC_003076_region1   342   354   ACG---ACG   8.72e-05   .
NC_003076_region1   891   903   ACG---ACG   8.72e-05   .
...
```

The BED file is ready for `bedtools intersect`, IGV, or any downstream genomics tool.

---

## Step 13 — Test enrichment: foreground vs background

`imago enrich` answers: *which spaced words are significantly more common in a foreground set of sequences than in a background?*

For this walkthrough, imagine `bound.fa` contains ChIP-seq peaks and `upstream.fa` contains unbound upstream regions. imago builds matrices in-memory, runs a one-sided Fisher's exact test per word (presence/absence mode: each sequence contributes at most one observation), and applies Benjamini-Hochberg FDR jointly across all words and all patterns.

```bash
imago enrich bound.fa \
  --bg upstream.fa \
  --def 6 --undef 6 \
  --max-padj 0.05 \
  --top 20
```

```
# test=fisher_exact  fg_seqs=250  bg_seqs=1000
pattern         word        fg_count  fg_total  bg_count  bg_total  log2_enrichment  pval      padj
OO---OO---OO    CGCG          218       250        312      1000      1.84            1.2e-14   3.8e-11
OOO------OOO    CGCCGC        197       250        297      1000      1.70            4.1e-12   6.5e-09
...
```

Each row is one canonical spaced word. `fg_count` is the number of foreground sequences containing the word at least once; `padj` is the BH-adjusted p-value. Words at the top are the most statistically overrepresented in the bound set.

If you have pre-built matrices already (e.g., from a previous `imago build` run), skip the FASTA rebuild:

```bash
imago enrich --mat-fg fg_matrices/ --mat-bg bg_matrices/ --max-padj 0.05
```

---

## Step 14 — Sweep the parameter space

A single `(def, undef)` choice may miss signal that is clearer at a different pattern size. `imago sweep` runs every combination you specify and applies **one joint BH correction** across all results, so adjusted p-values are comparable across the grid:

```bash
imago sweep bound.fa \
  --bg upstream.fa \
  --defs 6 8 \
  --max-undef 8 \
  --max-padj 0.05 \
  --dedup \
  --top 30
```

```
def  undef  pattern         word        fg_count  fg_total  bg_count  bg_total  log2_enrichment  pval      padj
6    4      OO--OO--OO--    CGCG          218       250        295      1000      1.90            3.1e-15   9.8e-12
6    6      OO---OO---OO    CGCG          218       250        312      1000      1.84            1.2e-14   2.5e-11
8    6      OO----OO----OO  CGCACGTG      143       250        110      1000      2.70            2.4e-13   3.4e-10
...
```

`--dedup` keeps only the best row for each `(def, word)` pair, collapsing redundant gap arrangements. The `def` and `undef` columns tell you which parameter setting was most informative for each word. Here, `CGCG` is robustly enriched across multiple `(def, undef)` settings — a sign of genuine signal rather than a pattern-specific artefact.

> **Workflow tip:** run sweep first as a broad screen, then focus `imago enrich` on the winning `(def, undef)` for a full ranked output, and finally use `imago match` to relate the top words to known biology.

---

## Step 15 — Match words to a known IUPAC motif

Once you have candidate enriched words — from `imago enrich`, `imago sweep`, or `imago words` — `imago match` scores each word against an IUPAC consensus. This is a quick sanity check: do the top enriched words actually look like the motif you expect?

```bash
imago match matrices/ \
  --motif CGGNNNNNNNNNNNCCG \
  --top 20
```

```
pattern         word              compatibility  score
OOO------OOO    CGG---CCG         1.000          8.72e-05
OO-O----O-OO    CGG--CCG-         0.833          6.50e-05
OO--O--O--OO    CGG-C-CG--        0.833          5.11e-05
...
```

**Compatibility** is the fraction of defined positions whose base is permitted by the corresponding IUPAC code. A value of `1.0` means every defined base is consistent with the motif; `0.5` means half are. Both orientations of each word are tested and the higher compatibility is reported.

You can combine this with the enrichment pipeline: pipe the top words from `imago enrich` directly into `imago match` to filter the enriched list to motif-compatible hits only:

```bash
imago enrich bound.fa --bg upstream.fa --top 100 --no-header \
  | awk '{print $2}' \
  | sort -u > top_words.txt

imago match matrices/ --motif CGGNNNNNNNNNNNCCG --no-header \
  | awk 'NR==FNR{w[$1]=1; next} $2 in w' top_words.txt - \
  | sort -k3,3rn | head -20
```

This prints words that are both statistically enriched (top 100 by padj) and structurally compatible with the IUPAC motif (sorted by compatibility descending).

---

## Next steps

- Run `imago <subcommand> --help` for the full option list of any command.
- See the [Concepts](../concepts/) page for the mathematics behind the method, including the abundance / prevalence / multiplicity framework and parameter sweep guidance.
- See the [Usage](../usage/) page for a complete reference of every option.
- For large genomes, compile with a larger thread pool: `nim c -d:release -d:ThreadPoolSize=24 -o:imago imago.nim`.
