# gyrase

Fast tools for DNA, RNA and protein sequence files, written in [Blood](https://blood-lang.org). One 0.8 MB program and a library you can build on.

Named after the enzyme that takes the twist out of DNA so it can be copied at speed.

Against [seqkit](https://github.com/shenwei356/seqkit), a fast and widely used toolkit written in Go, on an M4 Pro:

| Job, same output | gyrase | seqkit | Faster |
|---|---|---|---|
| Reverse complement 200 million bases | 0.14 s | 0.23 s | 1.7x |
| Translate 200 million bases | 0.97 s | 1.55 s | 1.6x |

File statistics run about 4x faster, but seqkit computes a few more columns there. How it was measured, and the
rest of the numbers, are in [docs/findings.md](docs/findings.md).

```sh
export PATH="$HOME/.blood/bin:$PATH"     # Blood 0.0.19
blood test
blood build gyrase.main -o bin/gyrase
bin/gyrase align examples/hba_human.fa examples/globins.fa
```

| Command | What it does |
|---|---|
| `gyrase stats FILE...` | count, lengths, N50, GC, Q20 and Q30 |
| `gyrase revcomp FILE` | reverse complement, IUPAC codes and case kept |
| `gyrase translate -f 6 FILE` | one reading frame or all six, standard genetic code |
| `gyrase kmers -k 21 -n 20 FILE` | count k-mers on both strands, k up to 31 |
| `gyrase align QUERY TARGETS` | best local match; `--global` for end to end, `--dna` for DNA |
| `gyrase protein FILE` | mass, pI, charge at pH 7, hydropathy, absorbance at 280 nm |

FASTA and FASTQ, plain or gzipped, or `-` for standard input.

## Using it as a library

| Module | Contents |
|---|---|
| `gyrase.fastx` | the reader |
| `gyrase.dna` | complement, GC, translation |
| `gyrase.kmer` | the k-mer table |
| `gyrase.align` | affine-gap alignment, BLOSUM62 |
| `gyrase.protein` | protein properties |
| `gyrase.stats` | file summaries |

## How it is checked

`blood test` runs the unit and random-input tests. `tools/crosscheck.py` compares every command with
Biopython, seqkit or a direct count on seeded random data, and re-scores each alignment from its CIGAR:

```sh
uv run --with biopython python tools/crosscheck.py bin/gyrase /path/to/seqkit
```

## Limits

- The whole file, unzipped, is held in memory. A 200 GB FASTQ will not work yet.
- Alignment is exact and uses one byte per cell, capped at 2 billion cells (about 44,000 by 44,000
  letters). It is for genes and proteins, not whole genomes.
- Multi-line FASTQ is refused. Qualities are read as Phred+33.
- `protein` prints `NA` for sequences with anything outside the 20 standard residues.
- Blood is pre-alpha and changes without notice. Do not use this for clinical work.
