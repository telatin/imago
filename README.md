<p align="center">
  <img src="docs/logo-imago.svg" alt="imago logo" width="260">
</p>

# imago

Spaced-word frequency matrices for DNA sequences.

Full documentation: **<https://telatin.github.io/imago/>**

## Install

```bash
nimble install
```

Or download a pre-built binary from the [releases page](../../releases).

## Quick start

```bash
# Build frequency matrices from a corpus
imago build --def 6 --undef 4 corpus.fa -o matrices/

# Score sequences → image vectors
imago score matrices/ query.fa -o vectors.tsv

# One-step pipeline (in-memory)
imago run --def 6 --undef 4 corpus.fa query.fa
```

## Subcommands

| command | description |
|---------|-------------|
| `build` | build frequency matrices from FASTA/FASTQ |
| `score` | score sequences → image vectors |
| `run` | combined count + score pipeline |
| `compare` | log-ratio comparison of two matrix sets |
| `words` | decode matrix cells → ranked word table |
| `enrich` | foreground vs background enrichment test (Fisher/BH) |
| `sweep` | parameter sweep over (def, undef) with joint BH FDR |
| `match` | rank spaced words by IUPAC motif compatibility |
| `regions` | find over-represented regions |
| `info` | show matrix file metadata |
| `estimate` | estimate memory before building |
| `list` | enumerate spaced-word patterns |
| `hist` | histogram of image-vector values |
| `poisson` | theoretical Poisson word-count distribution |



## License

MIT
