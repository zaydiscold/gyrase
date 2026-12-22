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
Not reported upstream yet. A search of their issues on this date found nothing matching.

## Speed against seqkit

M4 Pro, best of 4 interleaved runs, output to /dev/null, on a busy machine (load average 75 to 98).
Synthetic data: 700,000 reads of 150 bases, and 200 megabases of FASTA.

| Task | gyrase | seqkit | Clock | Processor time |
|---|---|---|---|---|
| stats, FASTQ 222 MB | 0.086 s | 0.394 s | 4.6x | 4.9x |
| stats, FASTQ.gz 93 MB | 0.225 s | 0.849 s | 3.8x | 5.6x |
| stats, FASTA 203 MB | 0.064 s | 0.275 s | 4.3x | 4.6x |
| reverse complement | 0.135 s | 0.226 s | 1.7x | 4.1x |
| translate, frame 1 | 0.968 s | 1.548 s | 1.6x | 1.6x |

`seqkit stats -a` also computes quartiles, gaps and average quality, so the stats rows are not equal
work. Reverse complement and translate are: their output was byte-identical. seqkit streams its input;
`gyrase` loads it, which costs memory. Counting 21-mers in the FASTQ took 4.2 s and 558 MB, with no
rival measured.
