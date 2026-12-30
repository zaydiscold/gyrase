[![BloodPkg](https://bloodpkg.org/badge/zaydiscold/gyrase.svg)](https://bloodpkg.org/pkg/zaydiscold/gyrase/)

<div align="center">
  <img src="docs/images/logo.svg" alt="" width="96" height="96" />
  <h1>gyrase</h1>
  <p><strong>Find a protein's closest relatives among 576,073 others in 0.03 seconds.</strong><br/>
  Search, align, translate and clean up DNA and protein files. One small program, exact answers.</p>

  <p>
    <a href="https://blood-lang.org"><img src="https://img.shields.io/badge/written_in-Blood-d9122f" alt="Written in Blood" /></a>
    <a href="https://github.com/zaydiscold/gyrase/releases/latest"><img src="https://img.shields.io/github/v/release/zaydiscold/gyrase?color=d9122f" alt="Latest release" /></a>
    <a href="https://github.com/zaydiscold/gyrase/actions/workflows/check.yml"><img src="https://github.com/zaydiscold/gyrase/actions/workflows/check.yml/badge.svg?branch=main" alt="Checks" /></a>
    <a href="LICENSE"><img src="https://img.shields.io/badge/licence-MIT-555" alt="MIT licence" /></a>
  </p>

  <p>
    <a href="https://github.com/zaydiscold/gyrase/releases/latest"><strong>Download</strong></a> &nbsp;·&nbsp;
    <a href="#what-it-does"><strong>What it does</strong></a> &nbsp;·&nbsp;
    <a href="docs/benchmarks.md"><strong>How fast?</strong></a> &nbsp;·&nbsp;
    <a href="docs/edge-cases.md"><strong>Does it survive real files?</strong></a> &nbsp;·&nbsp;
    <a href="#is-it-right"><strong>Is it right?</strong></a>
  </p>

  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/search-dark.svg" />
    <img src="docs/images/search-light.svg" alt="Time to search 576,073 proteins for relatives of hemoglobin: gyrase 0.03 seconds, SWIPE 0.15, BLAST 0.18" width="88%" />
  </picture>
</div>

---

You found a protein and have no idea what it does. So you look for known ones that resemble it, because relatives tend to do the same job. Biologists have asked BLAST that question since 1990. BLAST is quick because it skips most of the comparisons, and that means it can miss a distant relative.

gyrase never skips one that belongs on your list, and for hemoglobin it still answers in a sixth of the time. Before it compares a protein in full, it works out the highest score that protein could possibly reach. If your list is already full of better ones, the protein is out, and nothing was lost. What remains is compared letter by letter, sixteen proteins at a time, on every core and the graphics chip together.

<div align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/terminal-dark.svg" />
    <img src="docs/images/terminal-light.svg" alt="gyrase search --view drawing the alignment of the two halves of human hemoglobin, 42% identical" width="88%" />
  </picture>
</div>

## Start

Download it for a Mac with Apple silicon (macOS 15 or newer), or take `gyrase-linux-x86_64` or `gyrase-linux-arm64` instead. It is one file of about two megabytes that needs nothing else, so it also starts on the old Linux of a university cluster. An Intel or AMD processor has to know AVX2, which nearly all since 2013 do.

```sh
curl -fL https://github.com/zaydiscold/gyrase/releases/latest/download/gyrase-macos-arm64.tar.gz | tar xz
cd gyrase
./gyrase search --view -n 1 examples/hba_human.fa examples/globins.fa   # as above
```

Now the real thing: hemoglobin against Swiss-Prot, every protein that people have described by hand.

```sh
curl -fLO https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz
./gyrase index uniprot_sprot.fasta.gz sprot.gyr    # once, takes a second or two
./gyrase search -n 5 examples/hba_human.fa sprot.gyr
```

```text
query                  target                   score  bits   evalue
sp|P69905|HBA_HUMAN    sp|P69905|HBA_HUMAN      733    287.0  2.07e-100
sp|P69905|HBA_HUMAN    sp|P69906|HBA_PANPA      733    287.0  2.07e-100
sp|P69905|HBA_HUMAN    sp|P69907|HBA_PANTR      733    287.0  2.07e-100
sp|P69905|HBA_HUMAN    sp|P01923|HBA_GORGO      725    283.9  3.33e-99
sp|P69905|HBA_HUMAN    sp|Q9TS35|HBA1_HYLLA     723    283.1  6.95e-99
```

Your hemoglobin is the same, letter for letter, in a bonobo and a chimpanzee. A gorilla is one letter off.

`search` also takes the FASTA file itself. `--blast` prints the twelve columns of `blastp -outfmt 6`, so scripts that expect BLAST keep working.

## What it does

| You want to | Command | Instead of | How much faster |
|---|---|---|---|
| find the proteins most like yours | `search`, `index` | BLAST, SWIPE | **6x**, **5x** for hemoglobin |
| know how alike all the sequences in a file are | `all-pairs` | EMBOSS needleall | **86x** |
| number an antibody or T cell receptor and find its loops | `antibody` | ANARCI | **72x** |
| count molecules instead of PCR copies in a BAM file | `dedup` | UMI-tools | **28 to 53x** |
| drop the columns of an alignment that say little | `trim` | trimAl, ClipKIT | **18x**, **11x** |
| drop the sequences that do not belong in an alignment | `prune` | trimAl | **10,000x** |
| count reads, bases, N50, GC and quality | `stats` | seqkit | **2 to 5x** |
| get the other strand of DNA | `revcomp` | seqkit | **2.2x** |
| turn DNA into protein, in any of the 27 genetic codes | `translate` | seqkit | **1.6x** |
| line up one sequence with others, proteins or DNA | `align` | EMBOSS water, needle | not raced yet |
| count the short words in reads or a genome | `kmers` | Jellyfish | not raced yet |
| get mass, pI, charge and absorbance of a protein | `protein` | ProtParam | not raced yet |

`gyrase COMMAND --help` explains each one. Most of these are one kind of job on one laptop: [the benchmarks](docs/benchmarks.md) say which, with memory, processor time and the cases where the lead is smaller.

The 10,000 is not about the language. trimAl compares every sequence with every other one to find the misfits. That is not needed: how many sequences have a gap in a column is the same number whoever asks. Count each column once, and three minutes become a fiftieth of a second. Matthieu Vilain [proposed this to trimAl](https://github.com/inab/trimal/issues/127) first.

<div align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/clean-dark.svg" />
    <img src="docs/images/clean-light.svg" alt="Time to find the misfits in an alignment of 4,000 sequences: gyrase 0.02 seconds, pytrimal 12, trimAl 193" width="88%" />
  </picture>
</div>

A few to paste:

```sh
gyrase antibody -s kabat herceptin.fa               # chain, loops, every residue numbered
gyrase dedup --paired -I reads.bam -S unique.bam    # one copy of each molecule
gyrase trim proteins.aln --cds genes.fa             # trim on the protein, get the codons
gyrase translate -T 2 --genes mitochondria.fna      # mitochondria have a code of their own
gyrase all-pairs --matrix family.fa                 # a square table of percent identity
samtools fastq reads.bam | gyrase stats -           # a dash reads from a pipe
```

## Files people really have

Tools like this rarely fail on the example file. They fail on yours. So gyrase is tried on published files with known answers, and on the damage that files pick up on the way:

- **The genetic code is not the same everywhere.** All 13 proteins of human mitochondria and all 4,300 of *E. coli* come out as NCBI lists them, including the genes that start with GTG.
- **Barcodes come in dialects.** `_` from UMI-tools, `:` from fastp, two barcodes joined by `+`. On the test data of UMI-tools itself, the output is the same read for read.
- **Alignments come in dialects too.** FASTA, Clustal, Stockholm, NEXUS, and PHYLIP both old and new, plain or gzipped, straight from Pfam or Rfam.
- **Some proteins hold a 21st amino acid.** Human selenoproteins get their right mass, and find themselves at 100% instead of a little less.
- **A copy that was cut short is an error, not a smaller file.** gyrase says which record broke and why, and never hands you half an answer as if it were whole.
- **Wrong kind of file?** It tells you that you gave it a GenBank record, a PDB file or a zipped spreadsheet, and what it wanted.

The whole list, with what other tools do in the same spot, is in [docs/edge-cases.md](docs/edge-cases.md).

## Is it right?

Fast and wrong is easy. Every command is compared with the tool people trust, or with a slow and obvious count:

| | Compared with | Agreement |
|---|---|---|
| search scores, all of Swiss-Prot, three proteins | Parasail | 1,728,143 of 1,728,219; the other 76 hold a rare letter that Parasail scores by another rule, and Biopython sides with gyrase |
| skipping against not skipping, 200 random proteins | gyrase with every shortcut off | the same lists |
| identities of all pairs | Biopython | 4,160 of 4,160 |
| antibody numbering | ANARCI | 2,988 of 2,988 chains, 99.8% of residues; [who is right about the rest](docs/findings.md#antibodies) |
| duplicate removal | UMI-tools | 300 of 300 random files, 7 of 7 of its own tests |
| trimmed columns | trimAl, ClipKIT | 840 of 840, 160 of 160 |
| translation, reverse complement, statistics | Biopython, seqkit | every one |

The scripts are in [tools](tools) and run on Python with [these packages](tools/requirements.txt). If you find a file that gyrase gets wrong, [open an issue](https://github.com/zaydiscold/gyrase/issues) with it. Those are the best kind.

## What it does not do

- **The lead over BLAST depends on the protein.** With plenty of relatives, a good list fills at once and nearly everything else is ruled out early. Without them there is little to rule out. Of twenty proteins picked at random, gyrase needed less work than SWIPE for all twenty and less than BLAST for twelve, from ten times less to a third more. A list of hundreds of hits narrows the gap too. [The numbers](docs/benchmarks.md#when-the-lead-shrinks).
- **It wants more memory than its rivals for a search:** 309 MB for Swiss-Prot, where BLAST takes 224 and SWIPE 28.
- **`align` is for genes and proteins,** not for whole genomes. It is exact, and exact takes quadratic time.
- **`dedup` reads barcodes from the read name only,** not from a BAM tag, and does not count per gene or per cell.
- **The graphics chip is used on Macs only.** Linux searches on the processor.
- **Blood is young** and changes without notice, and so may this. Do not use it to decide about a patient.

## Build it, or build on it

You need [Blood](https://blood-lang.org) 0.0.19.

```sh
git clone https://github.com/zaydiscold/gyrase && cd gyrase
blood test
blood build gyrase.main --release -o bin/gyrase
```

Every command is a thin layer over a module you can call from your own Blood program:

| Module | What is in it |
|---|---|
| `gyrase.fastx`, `gyrase.stream` | FASTA and FASTQ from files, pipes and gzip, of any size |
| `gyrase.formats` | alignments in five formats, both ways |
| `gyrase.search`, `gyrase.library`, `gyrase.hunt` | exact protein search and prepared libraries |
| `gyrase.gpu` | the same search in Metal |
| `gyrase.align`, `gyrase.view`, `gyrase.pairs` | alignments, drawn alignments, all against all |
| `gyrase.trim`, `gyrase.prune` | cleaning alignments |
| `gyrase.antibody` | antibody and T cell receptor numbering |
| `gyrase.umi` | BAM files and barcodes |
| `gyrase.dna`, `gyrase.kmer`, `gyrase.protein`, `gyrase.stats` | the small stuff |

A package that uses gyrase has to set `allow_ffi: true`, because of Metal.

What we learned on the way, dead ends included, is in [docs/findings.md](docs/findings.md). What could come next is in [docs/ideas.md](docs/ideas.md).

## Name and thanks

Gyrase is the enzyme that takes the twist out of DNA ahead of the copying machinery, so that it can run at full speed.

The ideas underneath are other people's: Smith and Waterman's alignment, Rognes' way of scoring sixteen proteins at once in [SWIPE](https://doi.org/10.1186/1471-2105-12-221), the early exit of [Itoh, Goto, Akutsu and Kanehisa](https://pubmed.ncbi.nlm.nih.gov/15509606/), and the rules of [trimAl](https://github.com/inab/trimal), [ClipKIT](https://github.com/JLSteenwyk/ClipKIT) and [UMI-tools](https://github.com/CGATOxford/UMI-tools). The antibody tables come from [IMGT](https://www.imgt.org) by way of [ANARCI](https://github.com/oxpig/ANARCI): see [sources and licences](docs/antibody-data.md).

[MIT licence](LICENSE).
