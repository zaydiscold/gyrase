# Tools worth rewriting

Checked on 22 December 2026. Downloads are Bioconda totals from api.anaconda.org; they count automatic installs too, so
read them as a rough size, not as users.

A slow tool gains in one of three ways, and it pays to know which before starting:

1. **A better method.** trimAl's overlap filter went from days to under a second because it no longer compares every pair. The
   language hardly mattered.
2. **Using the processor fully.** Protein search does the same sums as its rivals, 16 at a time on every core: 2 to 10 times faster.
3. **The GPU.** Another 1.3 to 2.3 times on the same laptop, when the work is large and regular.

## Done

| Tool | What was slow | Now |
|---|---|---|
| [trimAl](https://github.com/inab/trimal) (C++, 190,059 downloads) | the overlap filter: [unfinished after 16 hours](https://github.com/inab/trimal/issues/127) on 200,000 sequences | `gyrase prune`, 0.7 s |

## Next, best first

| Tool | Evidence that it is slow | What would help | What stands in the way |
|---|---|---|---|
| [EMBOSS needleall](https://emboss.sourceforge.net) (C, 308,392) | [10,000 sequences, all against all: over 10 hours](https://www.biostars.org/p/402368/) | `gyrase search` already does this kind of sum at about 130 billion cells a second. 10,000 proteins of 300 letters would take about half a minute, by arithmetic, not measured | end-to-end scoring and percent identity on 16 targets at once; VSEARCH covers the DNA case |
| [UMI-tools](https://github.com/CGATOxford/UMI-tools) (Python, 300,159; its paper has 2,719 citations) | [`dedup` on 76.9 million read pairs: about 8 hours, 24 GB, one core](https://github.com/CGATOxford/UMI-tools/issues/711) (10 June 2026, open) | grouping barcodes with compact numbers instead of Python objects | reading and writing BAM files, which nothing in Blood does yet. The maintainer says most of the time goes to the statistics, so profile first |
| [ANARCI](https://github.com/oxpig/ANARCI) (Python, 415,248) | it writes files and starts HMMER for every batch | one program that holds the antibody models in memory | a profile search that agrees with HMMER on every residue number |
| [US-align and TM-align](https://github.com/pylelab/USalign) (C++, 286,550 together) | [one number at a time in double precision](https://github.com/pylelab/USalign/blob/23f14ffcf8647f2dc1c0e01043db3a7f3a661c28/NW.h#L2); the Foldseek paper calls itself over 4,000 times faster | the best fit for a GPU on this list: many small, equal, heavy jobs | Foldseek is already the fast answer when an approximate one will do |
