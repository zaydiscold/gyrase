# What could come next

Have a slow tool in your day? [Tell us](https://github.com/zaydiscold/gyrase/issues), with a file that shows it.

A slow tool gets faster in one of three ways, and it pays to know which before starting:

1. **A better method.** The alignment filter went from days to a second because it stopped comparing every pair.
2. **Using the whole processor.** Sixteen numbers at a time, on every core.
3. **The graphics chip,** when the work is large and regular.

## Done

| Tool | What was slow | Now |
|---|---|---|
| [trimAl](https://github.com/inab/trimal) | the overlap filter: [unfinished after 16 hours](https://github.com/inab/trimal/issues/127) on 200,000 sequences | `prune`, 0.7 s, by the method proposed in that report |
| [EMBOSS needleall](https://emboss.sourceforge.net) | [10,000 sequences, all against all: over 10 hours](https://www.biostars.org/p/402368/) | `all-pairs`, about 6 minutes by the measured rate |
| [UMI-tools](https://github.com/CGATOxford/UMI-tools) | [77 million read pairs: about 8 hours and 24 GB](https://github.com/CGATOxford/UMI-tools/issues/711) | `dedup`, 28 to 53 times faster on smaller files |
| [ANARCI](https://github.com/oxpig/ANARCI) | starts HMMER and writes files for every batch | `antibody`, 72 times faster |

## Next

**Comparing the shapes of proteins.** [TM-align and US-align](https://github.com/pylelab/USalign) lay one protein structure over another, one number at a time. A version in Blood exists and agrees with both on all 2,220 pairs we tried, 2 to 6 times faster. It still needs to become a command.

**The rough round on the graphics chip.** It already saves the processor half the work. The chip still scores exactly. By our estimate that is worth another 1.4 to 2 times on long proteins.

**Things people ask for every day,** counted in published workflows:

- pick sequences by a list of names, and say which names were not found
- fetch a region from a large file through its `.fai` index
- check that two files of paired reads really pair up
- draw a random sample of reads, the same one every time
- choose the columns of a hit table
- cut out or mask the regions of a BED file

**Questions no tool answers yet,** or only a paper from the nineties does:

- *How sure is this pair of residues?* What the alignment would lose if these two were not opposite each other. Zero means that another alignment is just as good. (Chao, Hardison and Miller, 1993; Mevissen and Vingron, 1996)
- *Does this pair really pass 30% identity?* Two alignments with the same score can have different identities. Say whether all, some or none of the best ones pass.
- *Which repeat makes a sketch go blind?* The shortest sequence that a minimizer index cannot see, for your exact settings.
- *Searching with a hundred near-identical proteins* should cost little more than with one.
