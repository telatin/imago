---
layout: default
title: Introduction
---

<div class="hero">
  <img src="{{ '/logo-imago.svg' | relative_url }}" alt="imago logo" width="420" style="margin-bottom:1rem">
  <p class="hero-eyebrow">sequence analysis · bioinformatics</p>
  <h1 class="hero-title">imago</h1>
  <p class="hero-lead">Comparative positional profiling of DNA sequences</p>
  <p class="hero-body">
    imago builds corpus-level frequency models from DNA using gapped patterns,
    then encodes each sequence position as a weighted score — turning biology
    into navigable signal for repeat detection, comparative genomics, and more.
    Score positions by occurrence frequency, sequence prevalence, or per-record
    multiplicity.
  </p>
  <div class="cta-row">
    <a href="tutorial/" class="btn btn-primary">Get started →</a>
    <a href="concepts/" class="btn btn-ghost">Learn the concepts</a>
  </div>
</div>

## What is imago?

**imago** is a command-line tool for building *spaced-word image vectors* from DNA sequence data. Where a plain k-mer counter treats each contiguous window of bases as an indivisible unit, imago uses **gapped patterns** — strings of defined positions (`O`) and gaps (`-`) such as `OO--O--O--OO` — to capture signal across non-adjacent bases simultaneously. This makes the resulting frequency models more sensitive to biologically meaningful structure, particularly in repetitive DNA.

For each sequence in a corpus, imago slides every pattern across every position and accumulates how often each combination of bases at the defined positions is seen. The resulting **frequency matrix** is a corpus-level model of spaced-word usage. Any new sequence can then be scored against this model: position _i_ of the output vector holds the average corpus frequency of the spaced words centered at _i_, aggregated over all patterns. The output is a floating-point **image vector** — one value per base, ready for downstream visualisation, peak calling, or comparative analysis.

<div class="feature-grid">
  <div class="feature-card">
    <div class="feature-icon">◈</div>
    <h3>Spaced-word models</h3>
    <p>Capture signal across non-contiguous base positions using gapped patterns, avoiding information loss from homopolymer runs and low-complexity regions.</p>
  </div>
  <div class="feature-card">
    <div class="feature-icon">⚡</div>
    <h3>Parallel by default</h3>
    <p>Each pattern's counting pass is fully independent. imago runs all patterns simultaneously using a thread pool, with near-linear speedup on multi-core machines.</p>
  </div>
  <div class="feature-card">
    <div class="feature-icon">⬡</div>
    <h3>Modern output</h3>
    <p>Write raw binary float vectors, TSV tables, or UCSC bedGraph files ready for IGV, deepTools, and standard bioinformatics pipelines.</p>
  </div>
  <div class="feature-card">
    <div class="feature-icon">↔</div>
    <h3>Double-strand aware</h3>
    <p>Canonical-word folding collapses a word and its reverse complement to a single matrix cell, halving storage and counting each biological event once.</p>
  </div>
  <div class="feature-card">
    <div class="feature-icon">◉</div>
    <h3>Abundance, prevalence, multiplicity</h3>
    <p>Beyond raw occurrence counts: track how many sequences contain each word (prevalence) and copies per carrier (multiplicity). Decode any matrix back to a ranked word table with <code>imago words</code>.</p>
  </div>
</div>

## Install

imago is written in [Nim](https://nim-lang.org) and distributed as source. Build it in one step with Nimble:

```bash
# Install dependencies
nimble install cligen readfx malebolgia

# Build
nim c -d:release -o:imago imago.nim
```

To control the thread-pool size at compile time (default is 8):

```bash
nim c -d:release -d:ThreadPoolSize=16 -o:imago imago.nim
```

## Quick example

```bash
# See all available patterns for def=6, undef=6
imago list --def 6 --undef 6

# Build frequency matrices from a FASTA corpus (parallel)
imago build corpus.fa --def 6 --undef 6 --out-dir matrices/

# Score query sequences → TSV image vectors (occurrence frequency)
imago score query.fa --matrix-dir matrices/ --out-fmt tsv --out-dir vectors/

# Track prevalence (fraction of corpus sequences containing each word)
imago build corpus.fa --def 6 --undef 6 --count-mode both --out-dir matrices/
imago score query.fa  --matrix-dir matrices/ --metric prevalence --out-fmt tsv

# Or do everything in a single command (in-memory, no disk matrices)
imago run corpus.fa --def 6 --undef 6 --out-fmt bedgraph

# Decode a matrix to a ranked word table (for enrichment / TFBS analysis)
imago words matrices/ --top 20

# Export occurrence coordinates as BED (for peak/flank validation)
imago words matrices/ --top 50 --positions genome.fa > hits.bed

# Compare two corpora and find enriched words
imago compare --src-a fg/ --src-b bg/ --out-dir lr/
imago words lr/ --top 50 --min-score 1.0

# Statistically test enrichment: foreground vs background (Fisher exact + BH FDR)
imago enrich bound.fa --bg upstream.fa --top 50 --max-padj 0.05

# Sweep (def, undef) parameter grid with joint BH FDR (find best pattern size)
imago sweep bound.fa --bg upstream.fa --defs 6 8 --max-undef 8 --dedup --top 100

# Rank words by compatibility with a known IUPAC motif
imago match matrices/ --motif CGGNNNNNNNNNNNCCG --top 50
```

<div class="nav-cards">
  <a href="concepts/" class="nav-card">
    <h3>Concepts →</h3>
    <p>Spaced words, reverse-symmetric patterns, frequency matrices, image vectors, and applications.</p>
  </a>
  <a href="usage/" class="nav-card">
    <h3>Usage →</h3>
    <p>Complete CLI reference for all subcommands: <code>build</code>, <code>score</code>, <code>run</code>, <code>compare</code>, <code>words</code>, <code>enrich</code>, <code>match</code>, and more.</p>
  </a>
  <a href="tutorial/" class="nav-card">
    <h3>Tutorial →</h3>
    <p>Step-by-step walkthrough from raw FASTA to repeat-annotated output.</p>
  </a>
</div>
