# Benchmarks

One laptop: a MacBook Pro with an M4 Pro (10 fast and 4 slow processor cores, 20 graphics cores), macOS 27.2.1, 22 and 23 December 2026. Every rival is a build for ARM from Bioconda, PyPI or its own authors. Rounds are interleaved, so each tool meets the same background noise, and every time includes starting the program and reading its input. "Best" is the fastest round and "median" the middle one.

Other machines will give other numbers. Intel processors were not tested, and two of the rivals (SWIPE, ssearch36) were written for them.

## Search

The library is Swiss-Prot: 576,073 proteins, 209,202,719 letters. BLASTP 2.17.0, SWIPE 2.3.0 and gyrase each read a library they prepared before; ten best hits, gaps of 11 + length, BLOSUM62, 14 threads. Twelve rounds.

| Protein (letters) | gyrase | BLAST | BLAST, no composition adjustment | SWIPE |
|---|---:|---:|---:|---:|
| Insulin (110) | **0.031 s** | 0.102 | 0.089 | 0.127 |
| Hemoglobin alpha (142) | **0.029 s** | 0.179 | 0.092 | 0.151 |
| p53 (393) | **0.032 s** | 0.250 | 0.243 | 0.387 |
| EGFR (1,210) | **0.108 s** | 0.611 | 0.434 | 1.153 |
| Spike of SARS-CoV-2 (1,273) | **0.081 s** | 0.432 | 0.409 | 1.235 |

The second BLAST column is `-comp_based_stats 0 -seg no`, which leaves out a correction that gyrase does not have either. The first is what you get when you just run BLAST.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="images/long-dark.svg" />
  <img src="images/long-light.svg" alt="Search time for EGFR: gyrase 0.11 seconds, BLAST 0.61, SWIPE 1.2" width="80%" />
</picture>

What it costs, for hemoglobin and EGFR:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="images/work-dark.svg" />
  <img src="images/work-light.svg" alt="Processor time for EGFR: gyrase 1 second, BLAST 5.2, SWIPE 14" width="80%" />
</picture>

| | Processor time | Memory |
|---|---|---|
| gyrase | 0.18 s, 1.00 s | 309 MB, 355 MB |
| gyrase, FASTA file instead of a prepared library | 0.34 s, 1.18 s | 387 MB, 423 MB |
| BLAST | 1.03 s, 5.16 s | 224 MB, 225 MB |
| SWIPE | 1.77 s, 14.4 s | 28 MB, 30 MB |

Straight from the FASTA file, gyrase takes 0.044 s and 0.122 s. Two other exact tools also read FASTA. They were timed earlier that day on a busier machine, so take these as an upper limit: Parasail 2.6.2 took 1.84 s and 4.81 s, ssearch36 36.3.8i 2.64 s and 4.56 s.

### When the lead shrinks

The five proteins above have plenty of relatives. Ten good hits are found at once, and nearly everything else can be ruled out before it is compared. Two things take that away.

**A protein with hardly any relatives.** Twenty proteins drawn from Swiss-Prot at random, ten best hits each. These are processor cycles, because the machine was busy, and cycles hardly notice:

| | gyrase needs fewer cycles | How many times fewer: lowest, median, highest |
|---|---|---|
| than SWIPE | 20 of 20 | 1.2, 2.4, 24 |
| than BLAST | 12 of 20 | 0.75, 1.3, 10.7 |

So for a short, lonely protein BLAST can be a third faster, and gyrase then does what SWIPE does: compare everything, for about a third less work.

**A long list.** With 500 hits instead of 10, the 500th best sets the bar, and it is low. Best of a few rounds, the machine 50 to 67% idle:

| Hits asked for | Hemoglobin: gyrase, BLAST | p53: gyrase, BLAST | EGFR: gyrase, BLAST |
|---|---|---|---|
| 10 | 0.033, 0.188 | 0.113, 0.264 | 0.147, 0.633 |
| 100 | 0.089, 0.192 | 0.266, 0.434 | 0.507, 0.684 |
| 500 | 0.176, 0.207 | 0.373, 0.421 | 0.735, 0.719 |

BLAST does not promise the best hits in return. gyrase does.

```sh
gyrase search -n 10 hba.fa sprot.gyr
blastp -query hba.fa -db sprot -num_threads 14 -outfmt 6 -max_target_seqs 10
swipe -i hba.fa -d sprot -a 14 -G 11 -E 1 -M BLOSUM62 -v 10 -b 10 -m 8
parasail_aligner -a sw_striped_profile_neon_128_sat -x -e 1 -o 12 -m blosum62 -t 14 -f sprot.fasta -q hba.fa -g /dev/null
ssearch36 -q -s BL62 -f -11 -g -1 -T 14 -m 8 -b 10 -d 0 hba.fa sprot.fasta
```

### Do the exact answers matter?

A little. For hemoglobin, counting the proteins named as globins that rank above the Nth unrelated one:

| | 1st | 10th | 50th |
|---|---:|---:|---:|
| gyrase | 968 | 981 | 991 |
| BLAST | 961 | 974 | 979 |

One family, judged by name. It is a hint, not a study.

## Cleaning alignments

**Misfit sequences**, by trimAl's rule `-resoverlap 0.75 -seqoverlap 80`, on DNA alignments 5,000 letters wide:

| Sequences | gyrase prune | pytrimal 0.8.5 | trimAl 1.5.1 |
|---:|---:|---:|---:|
| 500 | 0.01 s | 0.42 s | 2.7 s |
| 1,000 | 0.014 s | 1.8 s | 11.5 s |
| 2,000 | 0.014 s | 4.4 s | 45.5 s |
| 4,000 | **0.019 s** | 12.1 s | 193 s |
| 200,000 | 0.73 s | about 8 hours (estimate) | over 5 days (estimate) |

trimAl and pytrimal compare every sequence with every other, so twice the sequences take four times as long. gyrase counts each column once. The two estimates carry that on; for Matthieu Vilain, [16 hours were not enough](https://github.com/inab/trimal/issues/127). The Python version in that report, which also counts each column once, took about 5 minutes.

**Columns that say little**, 2,000 proteins by 5,000 columns, four rounds:

| | Best, median | Processor time | Memory |
|---|---:|---:|---:|
| gyrase trim -m gappyout | **0.028 s, 0.031 s** | 0.026 s | 19 MB |
| trimAl -gappyout | 0.552 s, 0.561 s | 0.518 s | 32 MB |
| pytrimal | 0.688 s, 0.694 s | 0.640 s | 31 MB |
| gyrase trim (smart-gap) | | **0.042 s** | |
| ClipKIT 2.17.0 (smart-gap) | | 0.458 s | |

ClipKIT was timed once on a busy machine, so only its processor time is worth printing.

## All against all

Proteins of 300 letters, end to end, with identity:

| | Threads | Pairs a second |
|---|---:|---:|
| gyrase all-pairs | 4 | **130,701** |
| Parasail (scores only) | 4 | 55,306 |
| EMBOSS needleall 6.6.0 | 1, it has no more | 1,523 |

1,000 proteins, which is 499,500 pairs, took 3.8 s. By processor time, needleall costs 27 times as much.

## Antibodies

300 chains, IMGT numbering, four rounds. All 300 come out the same as from ANARCI, down to the residue:

| | Threads | Best, median | Processor time | Memory |
|---|---:|---:|---:|---:|
| gyrase antibody | 4 | **0.043 s, 0.049 s** | 0.12 s | 8 MB |
| ANARCI 2026.2.13 | 3 | 3.07 s, 3.56 s | 2.47 s | 49 MB |
| AntPack 0.3.8 | 1 | 0.084 s, 0.100 s | 0.08 s | 39 MB |

Most of ANARCI's time goes to starting HMMER and reading back its files. AntPack is the one to beat: it needs less processor time, and once Python has loaded it, it is faster than our whole command. It does not name a species.

## Duplicate reads

120,798 read pairs with barcodes, simulated. Same reads kept, in the same order, as UMI-tools 1.1.6:

| | Best, median | Processor time | Memory |
|---|---:|---:|---:|
| gyrase dedup --paired | **0.085 s, 0.099 s** | 0.18 s | 19 MB |
| umi_tools dedup --paired | 4.44 s, 4.57 s | 4.23 s | 209 MB |
| gyrase, with the statistics tables | **0.123 s, 0.226 s** | 0.20 s | 28 MB |
| umi_tools, with the statistics tables | 5.00 s, 6.26 s | 4.86 s | 247 MB |

Over four such inputs the median is 28 to 53 times shorter, and 19 to 37 times if you forgive Python its start. UMICollapse, in Java, sits between them (2.5 s on the pairs, with 298 reads more).

## Plain files

Against seqkit 2.14.0, four rounds, on a very busy machine. 700,000 reads of 150 bases, and 200 million bases of FASTA:

| | gyrase | seqkit | Faster | Processor time |
|---|---:|---:|---:|---:|
| stats, FASTQ, 222 MB | 0.178 s | 0.669 s | 3.8x | 4.8x |
| stats, gzipped FASTQ, 93 MB | 0.488 s | 0.987 s | 2.0x | 3.0x |
| stats, FASTA, 203 MB | 0.060 s | 0.281 s | 4.7x | 5.0x |
| reverse complement | 0.114 s | 0.254 s | 2.2x | 5.2x |
| translate | 0.943 s | 1.545 s | 1.6x | 1.7x |

`seqkit stats -a` works out quartiles and a few more columns, so those three rows are not equal work. The other two are: the output is the same byte for byte. Statistics take 4 MB of memory for a file of any size.

`align`, `kmers` and `protein` have not raced anybody yet.

## Since 0.4.0

The same output in less time: version 0.4.0 against the version after it, on the same laptop, 2 January 2027. Rounds are interleaved, and the numbers are medians of five (fewer for `kmers` and for `all-pairs` without a limit). The machine was busy, so processor cycles say more than seconds. The tables above were not timed again.

| Command | Input | Fewer cycles | Time | Memory |
|---|---|---:|---:|---:|
| kmers | 60 million random letters | **25x** | 40 s to 0.62 s | 5,323 to 976 MB |
| kmers | yeast, 12 million letters | **19x** | 5.7 s to 0.15 s | 1,263 to 242 MB |
| kmers | *E. coli*, 4.6 million letters | **15x** | 1.7 s to 0.067 s | 388 to 160 MB |
| kmers -k 31 | 200,000 reads, bgzip | 3.9x | 2.2 s to 0.13 s | 386 to 381 MB |
| all-pairs --at-least 90 | 1,000 proteins in 40 families | **88x** | 0.31 s to 0.012 s | 10 to 7 MB |
| all-pairs --at-least 80 | the same | **22x** | 0.69 s to 0.037 s | 12 to 8 MB |
| all-pairs --dna --at-least 90 | 360 pieces of DNA, 600 to 1,400 letters | 7.0x | 0.96 s to 0.14 s | 9 to 9 MB |
| all-pairs | the 1,000 proteins, every pair | 1.0x | 1.2 s to 1.2 s | 24 to 25 MB |
| protein | 40,000 pieces of real proteins | **9.9x** | 0.23 s to 0.026 s | 6 to 6 MB |
| align | one protein against 500 | 5.0x | 0.40 s to 0.017 s | 4 to 18 MB |
| align --dna | 1,000 letters against 2,000 reads | 5.0x | 1.05 s to 0.033 s | 3 to 8 MB |
| translate | 60 million letters, a quarter of the codons with an `N` | 5.3x | 0.18 s to 0.038 s | 108 to 68 MB |
| translate -f 6 | yeast | 2.4x | 0.044 s to 0.020 s | 15 to 10 MB |
| translate | 60 million random letters | 1.9x | 0.048 s to 0.027 s | 108 to 69 MB |
| trim -m strict | 2,000 proteins by 400 columns | 3.2x | 0.083 s to 0.038 s | 7 to 31 MB |
| trim -m strict | 600 proteins by 1,500 columns | 2.9x | 0.034 s to 0.018 s | 7 to 12 MB |
| revcomp | 60 million random letters | 1.4x | 0.049 s to 0.032 s | 189 to 68 MB |
| revcomp | reads, FASTQ | 1.3x | 0.058 s to 0.046 s | 6 to 5 MB |
| antibody | 2,390 chains | 1.2x | 0.17 s to 0.13 s | 16 to 16 MB |
| stats | reads, FASTQ packed with bgzip | 1.5x | 0.092 s to 0.031 s | 11 to 22 MB |
| stats | 60 million letters, gzip | 1.1x | 0.087 s to 0.077 s | 171 to 72 MB |

Where the time shrinks by more than the cycles, the work now runs on every core. `search`, `index`, `prune`, `dedup` and the other methods of `trim` take as long as before.
