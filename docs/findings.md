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
be encoded. Reported with a fix and tests as [blood#428](https://github.com/anomalyco/blood/issues/428); a maintainer has picked it up.
Blood takes issues, not outside pull requests.

## Blood 0.0.19: its GPU package only simulates

`blood pkg add gpu` works and a program using it builds and runs, but its only device is `Gpu.Sim`, which logs calls and
never runs the shader. One that should double `1 2 3 4` gave back `1 2 3 4` without an error. Blood can send
Objective-C messages itself (`@objc`), and the same shader through Metal gave `2 4 6 8`. `gpu.blood` works that way.

## Blood 0.0.19: a Mac-only call must be guarded in its own function

An `extern service` marked `@target(os: "macos")` keeps a Linux build from linking Mac code. But guarding the caller is not
enough: with `if std.os.target() is .MacOs { g() }`, `blood build --target x86_64-unknown-linux-gnu` still says `foreign
symbol ... is reachable` when the native call is inside `g`. The check has to stand in the function that makes the call.

## Blood 0.0.19: a C result of `Option<Handle>` needs a private field, and the error does not say so

    @derive(Copy) @repr(transparent) pub struct Handle { raw: u64 }         // has to be `priv raw: u64`
    extern service C { fn get() -> Option<Handle> = "getpid" }

Calling `get` fails with only `[lower] unsupported effects`, although plain `-> Handle` is fine. The compiler has a clear message
for this and shows it for exported functions, not for imported ones. Reported as
[blood#634](https://github.com/anomalyco/blood/issues/634).

## Exact protein search

`gyrase search` scores the query against every sequence with Smith-Waterman, BLOSUM62 and gaps of 11 + length.
Sixteen targets are scored at once with one byte per cell (Rognes 2011, doi:10.1186/1471-2105-12-221). Scores
past 254 are redone eight at a time in 16 bits, and past 65,534 one at a time.

`--gpu` does the same on the graphics processor. The query is cut into strips of 16 rows, and up to 32 GPU threads
form a chain in which each hands its strip's bottom edge straight to the next, so little goes through memory. Scores
are 16-bit floats, exact up to 2,048; from 2,016 up they are redone in 32-bit integers. Sequences over 262,144 letters
go to the processor, so that no single step can freeze the screen.

### Is it right

- 7,110 pairs against Biopython in `crosscheck.py`, among them scores on both sides of 254 and 65,534.
- Every score of three real proteins against all of Swiss-Prot (576,073 sequences, 209,202,719 letters,
  downloaded 22 December 2026) against native Parasail 2.6.2: 1,728,143 of 1,728,219 are equal. The other 76 are
  all proteins holding `U` or `O`, which Parasail scores by another convention. Biopython, given `X` for those
  letters, agrees with `gyrase` on all 76.
- The GPU gives the same scores as the processor on all 1,728,219, and the same output byte for byte.

### Speed

M4 Pro (10 fast and 4 slow processor cores, 20 GPU cores), macOS 27.2.1, every rival a native ARM build (Bioconda,
NCBI). Best of 6 interleaved runs for hemoglobin (P69905) and of 4 for EGFR (P00533), medians in brackets. The machine
was busy (load average 30 and 97). Times include start-up and reading the library.

| Tool | Hemoglobin: clock, processor | EGFR: clock, processor | Memory |
|---|---|---|---|
| gyrase --gpu | 0.19 s (0.20), 0.45 s | 0.84 s (0.86), 0.46 s | 691 MB |
| gyrase | 0.25 s (0.26), 2.23 s | 1.97 s (2.40), 16.5 s | 610 MB |
| Parasail, 14 threads | 1.84 s (2.06), 9.32 s | 4.81 s (6.28), 38.2 s | 565 MB |
| ssearch36, 10 threads | 2.64 s (2.78), 11.3 s | 4.56 s (6.29), 41.0 s | 384 MB |
| blastp, 14 threads | 0.34 s (0.40), 1.00 s | 0.88 s (1.00), 5.08 s | 229 MB |

A second race of the three fastest at load 125 to 135 (best of 10 and of 8): hemoglobin 0.23 s on the GPU, 0.35 s on the
processor, 0.38 s for blastp; EGFR 0.82, 1.67 and 0.82 s.

Where the GPU starts to pay, from an earlier separate build of the same kernel: it lost to the processor below about 5
million letters and won from about 10 million, because opening the GPU takes about 50 ms.

Reading the library was the largest cost for a short query. One thread took 0.28 s for Swiss-Prot. Now each thread
reads its own 4 MB pieces, cut where a line starts with `>`, and a count replaces the sort by length: 0.12 s.

Not quite equal work between the rivals: ssearch36 also fits its own statistics and aligns the hits it prints. Parasail writes a line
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

## Alignment filter

trimAl's `-resoverlap R -seqoverlap S` keeps a sequence when at least S% of its positions are good. A position is good
when at least R of the other sequences have the same kind of thing in that column: a letter, a gap, or an unknown
(`N` or `X`). A user reported it unfinished after 16 hours on about 200,000 sequences of 5,000 letters
([trimal#127](https://github.com/inab/trimal/issues/127), 14 March 2026, open).

trimAl compares every sequence with every other one. That is not needed: how many sequences have a gap in a column is
the same number whoever asks. `gyrase prune` counts each column once, then looks each position up. `prune.blood` was
written from trimAl's documentation and its output, not its code, which is under the GPL.

### Is it right

`crosscheck.py` compares 300 random alignments with the definition in exact fractions: 300 of 300. Against trimAl 1.5.1,
1,797 of 1,800 random alignments gave the same file, byte for byte. So did 1,000, 2,000 and 4,000 sequences of 5,000
letters. The three others are the first of these differences:

| Case | trimAl 1.5.1 | gyrase |
|---|---|---|
| 26 sequences, `-resoverlap 0.6`, 15 of the other 25 agree | not enough: it stores 0.6 as 0.60000002 and asks for 16 | enough, 15 of 25 is 0.6 |
| lower case `n` or `x` (MAFFT writes DNA in lower case) | a letter | unknown, like `N` and `X` |
| `.` for a gap | a letter | a gap |
| DNA or protein | its own guess | DNA when over 70% of letters are A, C, G, T, U or N |

The first was found by trying 210 combinations of sequence count and threshold: trimAl is off by one in 3 of them.

### Speed

M4 Pro, load average 37 to 53, synthetic DNA alignments of 5,000 columns where one sequence in ten lines up badly.
gyrase: median of 8 runs, whole program, output to /dev/null. trimAl: processor time of one run. pytrimal
0.8.5, the vectorised version: one run, loading included.

| Sequences | gyrase | pytrimal | trimAl |
|---|---|---|---|
| 500 | 0.01 s | 0.42 s | 2.7 s |
| 1,000 | 0.014 s | 1.8 s | 11.5 s |
| 2,000 | 0.014 s | 4.4 s | 45.5 s |
| 4,000 | 0.019 s | 12.1 s | 193 s |
| 200,000 (1 GB) | 0.49 s, or 0.73 s written to disk | | |

Both others take about four times as long for twice the sequences. Carried on to 200,000 that is 5.6 days for trimAl and 8 hours
for pytrimal; those two are estimates, nobody waited. gyrase used 1.0 GB of memory there. With one thread it took 0.57 s, so
neither the cores nor the language explain the gain. The same method would be about as fast in C++.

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
