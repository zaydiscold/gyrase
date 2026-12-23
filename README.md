# gyrase

Fast tools for DNA, RNA and protein sequence files, written in [Blood](https://blood-lang.org). One 1.3 MB program and a library you can build on.

Named after the enzyme that takes the twist out of DNA so it can be copied at speed.

Finding the most similar proteins among all 576,073 in Swiss-Prot, on an M4 Pro laptop:

| Tool | Checks every alignment | Hemoglobin (142 letters) | EGFR (1,210 letters) |
|---|---|---|---|
| **gyrase search --gpu** | yes | **0.19 s** | **0.84 s** |
| **gyrase search** | yes | **0.25 s** | **1.97 s** |
| Parasail 2.6.2 | yes | 1.84 s | 4.81 s |
| ssearch36 (FASTA 36.3.8i) | yes | 2.64 s | 4.56 s |
| BLAST 2.17.0 | no, it takes shortcuts | 0.34 s | 0.88 s |

So 2.3 to 10 times faster than the other exact tools on the processor, and 5 to 14 times on the GPU. BLAST needs an
index built beforehand; the others read the plain FASTA file.

Dropping the badly aligned sequences from an alignment, by the rule of [trimAl](https://github.com/inab/trimal)'s
`-resoverlap 0.75 -seqoverlap 80`, 5,000 letters per sequence:

| Sequences | gyrase prune | pytrimal 0.8.5 | trimAl 1.5.1 |
|---|---|---|---|
| 1,000 | **0.01 s** | 1.8 s | 12 s |
| 4,000 | **0.02 s** | 12 s | 194 s |
| 200,000 | **0.7 s** | about 8 hours (estimate) | over 5 days (estimate) |

That gain comes from a better method, not from the language: see [the findings](docs/findings.md#alignment-filter).

Against [seqkit](https://github.com/shenwei356/seqkit), a fast and widely used toolkit written in Go, with identical output:

| Job | gyrase | seqkit | Faster |
|---|---|---|---|
| Reverse complement 200 million bases | 0.11 s | 0.25 s | 2.2x |
| Translate 200 million bases | 0.94 s | 1.55 s | 1.6x |

File statistics run 2 to 5x faster, but seqkit computes a few more columns there. How it was all measured, and
where gyrase loses, is in [docs/findings.md](docs/findings.md).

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
| `gyrase search QUERIES LIBRARY` | the most similar proteins in a library, exactly, on every core; `--gpu` on a Mac |
| `gyrase prune ALIGNMENT` | drop sequences that line up badly with the rest, then columns left empty |
| `gyrase protein FILE` | mass, pI, charge at pH 7, hydropathy, absorbance at 280 nm |

FASTA and FASTQ, plain or gzipped, or `-` for standard input. Files are read a piece at a time, so a file
larger than memory is fine: `stats` needs 4 MB for short reads, whatever the size.

Damaged files are refused with the record number and the reason, never half read: gzip data cut short,
a sequence and quality of different lengths, bytes that cannot be data, a `+` name that does not match,
old Mac line ends. A bgzip file without its end marker gets a warning.

## Using it as a library

| Module | Contents |
|---|---|
| `gyrase.stream` | reads files, pipes and gzip of any size |
| `gyrase.fastx` | the FASTA and FASTQ parser |
| `gyrase.dna` | complement, GC, translation |
| `gyrase.kmer` | the k-mer table |
| `gyrase.align` | affine-gap alignment, BLOSUM62 |
| `gyrase.search` | exact protein search, 16 targets per instruction |
| `gyrase.gpu` | the same search on an Apple GPU, through Metal |
| `gyrase.prune` | the alignment filter |
| `gyrase.protein` | protein properties |
| `gyrase.stats` | file summaries |

## How it is checked

`blood test` runs the unit and random-input tests. `tools/crosscheck.py` compares every command with
Biopython, seqkit or a direct count on seeded random data, and re-scores each alignment from its CIGAR:

```sh
uv run --with biopython python tools/crosscheck.py bin/gyrase /path/to/seqkit [/path/to/trimal]
uv run --with biopython python tools/awkward.py bin/gyrase /path/to/seqkit
```

Which slow tools are worth rewriting next, with the evidence, is in [docs/candidates.md](docs/candidates.md).

## Limits

- `--gpu` pays off above about 10 million letters; opening the GPU costs about 50 ms. A package that depends on
  `gyrase` has to allow its native calls (`allow_ffi: true`), because of Metal.
- `search` holds the library in memory (about 700 MB for Swiss-Prot) and gives scores, not alignments; run
  `align` on the hits for those. Its E-values skip BLAST's length correction, so they are a little larger.
  `U` (selenocysteine) and `O` count as `X`.
- `prune` holds the alignment in memory, so it needs about the size of the file. It is one of trimAl's filters, not
  a replacement for trimAl.
- `align` is exact and uses one byte per cell, capped at 2 billion cells (about 44,000 by 44,000
  letters). It is for genes and proteins, not whole genomes.
- Qualities are read as Phred+33.
- `protein` prints `NA` for sequences with anything outside the 20 standard residues.
- Blood is pre-alpha and changes without notice. Do not use this for clinical work.
