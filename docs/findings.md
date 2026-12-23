# Findings, 22 December 2026

Blood 0.0.19 (macOS arm64), Biopython 1.89, seqkit 2.14.0.

## Biopython cannot report a pI below 4.05

`IsoelectricPoint.pi()` searches between pH 4.05 and 12, so very acidic proteins all come out as 4.05.

    from Bio.SeqUtils.IsoelectricPoint import IsoelectricPoint as I
    p = I("DDEEDDEE"); p.pi(), p.charge_at_pH(p.pi())   # 4.0500, -2.306

A pI is the pH where net charge is zero, so that answer is wrong by its own charge function. `gyrase`
uses the same pK values and searches 0 to 14. `crosscheck.py` tests the definition instead of the number.

Someone else had already reported it: [biopython#5312](https://github.com/biopython/biopython/issues/5312),
10 September 2026, still open. Three fixes were proposed (#5324, #5356, #5408) and all were closed unmerged.

## Blood: a tuple variant in a subcommand enum gives an internal error

    @derive(cli.Command) pub struct A { @cli.Command(positional: true) file: str }
    @derive(cli.Command) pub enum Cmd { One(A), Two(A) }

`blood check` says `generator ...: encode: malformed at 594`. Named fields work: `One { args: A }`.
Cause: the derive always writes a struct literal, so a tuple variant gets a field called `0`, which cannot
be encoded. Reported with a fix and tests as [blood#428](https://github.com/anomalyco/blood/issues/428).
Blood takes issues, not outside pull requests.

## Exact protein search

`gyrase search` scores the query against every sequence with Smith-Waterman, BLOSUM62 and gaps of 11 + length.
Sixteen targets are scored at once with one byte per cell (Rognes 2011, doi:10.1186/1471-2105-12-221). Scores
past 254 are redone eight at a time in 16 bits, and past 65,534 one at a time.

### Is it right

- 7,110 pairs against Biopython in `crosscheck.py`, among them scores on both sides of 254 and 65,534.
- Every score of three real proteins against all of Swiss-Prot (576,073 sequences, 209,202,719 letters,
  downloaded 22 December 2026) against native Parasail 2.6.2: 1,728,143 of 1,728,219 are equal. The other 76 are
  all proteins holding `U` or `O`, which Parasail scores by another convention. Biopython, given `X` for those
  letters, agrees with `gyrase` on all 76.

### Speed

M4 Pro (10 fast and 4 slow cores), macOS 27.2.1, every rival a native ARM build (Bioconda, NCBI). Best of 5
interleaved runs for hemoglobin (P69905) and of 4 for EGFR (P00533). Load average 35 and 72, so the
machine was busy. Times include start-up and reading the library.

| Tool | Hemoglobin: clock, processor | EGFR: clock, processor | Memory |
|---|---|---|---|
| gyrase | 0.40 s, 2.15 s | 2.22 s, 15.2 s | 542 MB |
| gyrase, 1 thread | 1.81 s, 1.81 s | not run | 528 MB |
| Parasail, 14 threads | 2.05 s, 9.21 s | 6.80 s, 37.1 s | 565 MB |
| ssearch36, 10 threads | 2.68 s, 11.5 s | 5.37 s, 39.3 s | 384 MB |
| blastp, 14 threads | 0.36 s, 1.03 s | 1.13 s, 5.12 s | 229 MB |

Not quite equal work: ssearch36 also fits its own statistics and aligns the hits it prints. Parasail writes a line
for every pair (here to /dev/null). blastp skips most of the library and reads a prebuilt index (7 s, 336 MB). ssearch36
runs vector code written for Intel and translated to ARM when it was compiled (SIMDe). Intel machines were not tested,
and the comparison may come out differently there.

    gyrase search -n 5 hba.fa uniprot_sprot.fasta
    ssearch36 -q -s BL62 -f -11 -g -1 -T 10 -m 8 -b 5 -d 0 hba.fa uniprot_sprot.fasta
    parasail_aligner -a sw_striped_profile_neon_128_sat -x -e 1 -o 12 -m blosum62 -t 14 -f uniprot_sprot.fasta -q hba.fa -g /dev/null
    blastp -query hba.fa -db sp -num_threads 14 -outfmt 6 -max_target_seqs 5 -comp_based_stats 0 -seg no

### Does checking everything find more

Slightly. Hemoglobin against Swiss-Prot, counting proteins named as globins that rank above the Nth unrelated one:

| | 1st | 10th | 50th |
|---|---|---|---|
| gyrase | 968 | 981 | 991 |
| blastp, default | 961 | 974 | 979 |
| blastp, no composition adjustment | 967 | 971 | 975 |

One family, one query, judged by protein name. It is a hint, not a benchmark.

## Damaged files

The 45 awkward files in `tools/awkward.py` through `gyrase stats`, `seqkit stats` 2.14.0 and Biopython 1.89. Where they part:

| File | gyrase | seqkit 2.14.0 | Biopython |
|---|---|---|---|
| gzip cut near its end | refused | can print a lower count, no message, exit 0 | refused |
| spaces inside or after sequence lines | not counted | counted as letters | not counted |
| old Mac line ends | refused | 1 empty record | reads them |
| a quality below `!` | refused | crashes with `stats -a` | refused |
| `+` name differs from `@` name | refused | accepted | refused |
| zero bytes in a sequence | refused | counted as letters | counted as letters |
| zero padding after gzip data | read | refused | read |
| bgzip end marker missing | read, with a warning | read | read |
| blank lines or a byte order mark first | read | read | refused |

The cut gzip file: 20,000 reads, 51,818 bytes, last 3,000 bytes removed. seqkit reports 18,804 reads and success.
Larger cuts do give an error. Both seqkit faults were already known and are fixed in its source since October 2026
([#610](https://github.com/shenwei356/seqkit/issues/610), [#598](https://github.com/shenwei356/seqkit/issues/598)), but
2.14.0 is still the newest release.

`gyrase` got five of these wrong itself until this comparison: spaces, old Mac line ends, bad qualities, `+` names and
zero bytes.

## Speed against seqkit

M4 Pro, best of 4 interleaved runs, output to /dev/null, on a very busy machine (load average 254 to 316).
Synthetic data: 700,000 reads of 150 bases, and 200 megabases of FASTA.

| Task | gyrase | seqkit | Clock | Processor time |
|---|---|---|---|---|
| stats, FASTQ 222 MB | 0.178 s | 0.669 s | 3.8x | 4.8x |
| stats, FASTQ.gz 93 MB | 0.488 s | 0.987 s | 2.0x | 3.0x |
| stats, FASTA 203 MB | 0.060 s | 0.281 s | 4.7x | 5.0x |
| reverse complement | 0.114 s | 0.254 s | 2.2x | 5.2x |
| translate, frame 1 | 0.943 s | 1.545 s | 1.6x | 1.7x |

`seqkit stats -a` also computes quartiles, gaps and average quality, so the stats rows are not equal
work. Reverse complement and translate are: their output was byte-identical. Counting 21-mers in the FASTQ
took 5.4 s and 322 MB, with no rival measured.

Reading a file a piece at a time cut memory from 231 MB to 4 MB for the plain FASTQ. It made gzip slower:
about 0.46 s of processor time against 0.21 s when the whole file was unpacked at once, because Blood 0.0.19's streaming
gzip decoder has a slower inner loop than its one-shot one. Memory won: 11 MB against 310 MB.
