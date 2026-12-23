# Files people really have

Example files always work. These are the ones that do not: each was either published by somebody, or is the way such a file usually breaks. `tools/realfiles.py` downloads the published ones (about 15 MB) and compares every answer with the one their authors give.

## Biology that breaks the textbook rule

| What | Why tools stumble | What gyrase does | Checked against |
|---|---|---|---|
| **Genes that do not start with ATG** | One *E. coli* gene in ten starts with GTG or TTG. The cell still begins with methionine, but a plain translation says V or L | `translate --genes` writes the M | NCBI's own 4,300 proteins of [*E. coli* K-12](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000005845.2/): 4,297 letter for letter. The other three hold selenocysteine, written with a stop codon |
| **Mitochondria** | Their genetic code is another one: TGA is an amino acid there, AGA is a stop | `translate -T 2`, and all 27 codes of NCBI by number | [Human mitochondria](https://www.ncbi.nlm.nih.gov/nuccore/NC_012920.1): 13 of 13. All codes with their start codons: 27 of 27 |
| **Virus genes** | Overlapping genes, one of them read with a slip | takes the genes as cut out | [SARS-CoV-2](https://www.ncbi.nlm.nih.gov/nuccore/NC_045512.2): 12 of 12 |
| **The 21st amino acid** | Selenocysteine (`U`) has no row in the scoring table. Treated as "unknown", a protein is not identical to itself, and its mass is off or missing | mass with selenium in it; a protein always finds itself at 100% | all 25 human selenoproteins in [UniProt](https://www.uniprot.org/uniprotkb?query=keyword%3AKW-0712+AND+organism_id%3A9606+AND+reviewed%3Atrue): mass 25 of 25, itself 25 of 25 |
| **Antibodies in a structure file** | One file holds a heavy chain, a light chain and what they stick to | finds the domains, says which chain, leaves the rest alone | Herceptin ([1N8Z](https://www.rcsb.org/structure/1N8Z)), two against SARS-CoV-2 ([6WAQ](https://www.rcsb.org/structure/6WAQ), [7K8M](https://www.rcsb.org/structure/7K8M)) and a T cell receptor ([1AO7](https://www.rcsb.org/structure/1AO7)) |

## Formats with dialects

| What | Why tools stumble | What gyrase does | Checked against |
|---|---|---|---|
| **PHYLIP** | The old rule gives a name exactly ten characters, spaces allowed, and no gap before the sequence. The new rule ends a name at the first space. Nothing in the file says which | tries the new rule, and the old one when the numbers do not add up | the PHYLIP files in [Biopython's tests](https://github.com/biopython/biopython/tree/master/Tests/Phylip) |
| **NEXUS** | `_` in a name stands for a space; comments sit in the middle of the data | reads both | Biopython's test file |
| **Stockholm** | Pfam and Rfam pack hundreds of notes around the letters | skips them | globins and kinases from Pfam, tRNA from Rfam: same letters as Biopython |
| **Barcodes in read names** | UMI-tools puts `_` before the barcode, fastp puts `:`, and two barcodes are joined by `+`, `-` or `_` | `dedup --umi-separator :`, and all three joiners | [the test files of UMI-tools](https://github.com/CGATOxford/UMI-tools/tree/master/tests): 7 of 7, the same reads in the same order |
| **Sequences pasted from GenBank** | position numbers and spaces between the letters | drops them | the human hemoglobin record |

## Files that broke on the way

Every one of these ends with a message that names the record and the reason, and a failing exit code. Half an answer that looks whole is the worst thing a tool can give you.

| What | gyrase | seqkit 2.14.0 | Biopython 1.89 |
|---|---|---|---|
| gzip file cut short by a full disk or a dropped line | refuses | can print a lower count and exit 0 | refuses |
| reads and qualities of different lengths, or the wrong kind of file | refuses, exit code 1 | prints an error, but exits 0, so a script carries on | refuses |
| a quality that cannot exist | refuses | crashes with `stats -a` | refuses |
| the second name of a read is another one | refuses | accepts | refuses |
| zero bytes where letters should be, after a crash | refuses | counts them as letters | counts them as letters |
| line ends of a 1990s Mac | refuses, and says so | one empty record | reads them |
| spaces inside or after the letters | does not count them | counts them as letters | does not count them |
| line ends of Windows, no line end at the end, blank lines first, a byte order mark | reads them | reads them | refuses the last two |
| bgzip file without its end marker | reads it and warns | reads it | reads it |

The first one was 20,000 reads with the last 3,000 bytes missing: seqkit reported 18,804 reads and success. Both seqkit faults were known and are fixed in its source ([#610](https://github.com/shenwei356/seqkit/issues/610), [#598](https://github.com/shenwei356/seqkit/issues/598)); 2.14.0 was still the newest release on 22 December 2026. `tools/awkward.py` runs 45 such files through all three.

## The wrong file altogether

It happens at two in the morning. gyrase looks at what it got and says what to do about it:

```text
$ gyrase stats 1N8Z.pdb
gyrase: 1N8Z.pdb: record 1: expected '>' (FASTA) or '@' (FASTQ) at the start. This is a PDB structure; the PDB has its sequence as FASTA too
$ gyrase stats reads.bam
gyrase: reads.bam: record 1: expected '>' (FASTA) or '@' (FASTQ) at the start. This is a BAM file; `samtools fastq` turns it into FASTQ
```

It knows GenBank, EMBL and UniProt records, PDB and mmCIF, web pages (a login page saved as `genome.fa`), rich text, zipped office files, BAM, CRAM, alignments where plain sequences are wanted, and a bare sequence without a name line.

It also will not write over your input: `gyrase index a.fa b.fa`, which the shell makes of `*.fa`, is refused when `b.fa` is not a library it wrote itself. Prepared libraries carry a checksum for every part, so a damaged one is refused too.

## Mistakes this found in gyrase

All fixed before 0.4.0, and all from real files rather than from made-up ones: selenoproteins below 100% to themselves, 424 *E. coli* genes with the wrong first letter, GenBank position numbers counted as letters, `trim --cds` refusing mitochondrial genes, old PHYLIP files, NEXUS names with underscores, barcodes from fastp, and duplicate barcodes with a joiner. Before that, random damage found a crash on a broken library file.

Then come the made-up ones. `tools/fuzz.py` damages files at random and throws odd options at every command. Over 13,000 rounds, everything was either answered or refused with a message: no crash and no hang.
