# What we found out

Notes from building gyrase, 22 and 23 December 2026. Timings are in [benchmarks.md](benchmarks.md), strange files in [edge-cases.md](edge-cases.md).

- [How the search skips without missing](#how-the-search-skips-without-missing)
- [What did not work](#what-did-not-work)
- [An alignment filter that need not compare](#an-alignment-filter-that-need-not-compare)
- [Trimming: where trimAl and gyrase differ](#trimming)
- [Antibodies: where ANARCI and gyrase differ](#antibodies)
- [All pairs: where EMBOSS scores too low](#all-pairs)
- [A pI below 4.05](#a-pi-below-405)
- [Making the rest as fast as the search](#making-the-rest-as-fast-as-the-search)
- [Blood 0.0.19](#blood-0019)
- [Blood 0.0.30](#blood-0030)

## How the search skips without missing

The honest way to find the best matches is to line up the query with every protein in the library and score each one (Smith and Waterman, 1981). BLAST avoids that by looking for short words the two have in common. It is a good guess, but a guess.

gyrase drops a protein only when it can show that the protein cannot make the list:

1. **Guess first, but only to set the bar.** The proteins that share the most short words with the query are scored in full. If you want ten hits, the tenth best score so far is the bar.
2. **What could it earn at best?** Every letter earns at most a known number of points. If all letters of a protein together stay below the bar, it is out.
3. **What would it have to share?** Each difference costs points and breaks at most five words of five letters. To reach the bar a protein must keep a certain number of words. Fewer, and it is out.
4. **Try a part.** Score some rows of the query, or the first letters of a short protein, and add the most that the rest could earn. Below the bar means out.
5. **Score roughly, but never too low.** Eight columns share one gap, as if a gap opened anywhere among them reached all of them at the lowest price. That takes 4 steps a cell instead of 9, and the result is never below the true score. Most strangers still end up below the bar.
6. **Score exactly** what is left.

Everything that was dropped has ten better ones above it, so the list is what a full search gives. We checked: 200 proteins drawn at random from Swiss-Prot, for 1, 10 and 100 hits, on the graphics chip, the processor and both. All lists were identical to those of version 0.3.0, which scored everything.

Steps 5 and 6 work on sixteen proteins at once in one-byte numbers, as in [SWIPE](https://doi.org/10.1186/1471-2105-12-221). Scores past 254 are done again in 16 bits, and past 65,534 one at a time. Skipping by upper bounds is an idea of [Itoh, Goto, Akutsu and Kanehisa](https://pubmed.ncbi.nlm.nih.gov/15509606/) from 2005.

On a Mac the graphics chip starts with the longest proteins and the processor with the shortest, and they work towards each other until they meet. The chip pays off from about 10 million letters, because opening it takes 50 ms.

**Is the score right?** 7,110 pairs agree with Biopython, on both sides of 254 and 65,534. Three proteins against all of Swiss-Prot agree with Parasail 2.6.2 on 1,728,143 of 1,728,219 scores. The other 76 proteins hold a `U` or an `O`, which Parasail scores by another rule. Biopython, given `X` for those letters, agrees with gyrase on all 76.

**The E-value** uses NCBI's constants and the length correction of BLAST (Park and others, 2012). It is what BLAST prints when its composition adjustment is off.

**The prepared library** is the sequences in the form the search needs, which the system maps into memory instead of reading. Each part has a checksum. Random damage to such a file once crashed the program, and that is how the checksums got there.

## What did not work

Ideas that sounded good and lost. If you are about to try one of them, here is a head start:

- **A tighter bound from tables of three, six or nine letters of the query.** Hardly tighter than step 2, and slower to compute than it saved.
- **Counting the longest common subsequence with bit tricks.** Very fast, but unrelated proteins share far too long a subsequence for the bound to rule them out.
- **A bound from amino acid composition alone.** Proteins resemble each other in composition more than you would think.
- **Lining up blocks of letters first.** Safe blocks are so generous that nearly everything passes.
- **Asking for significant hits only, to save time.** With `-e 0.001` the bar never falls into the noise, yet for a short protein even that bar is too low for the bounds to bite.

What did help at the end was dull: for a protein of 64 letters, three quarters of the instructions were bookkeeping around the scoring and not scoring. Removing it nearly halved them.

## An alignment filter that need not compare

trimAl's `-resoverlap R -seqoverlap S` keeps a sequence when at least S% of its positions are good. A position is good when at least R of the other sequences have the same kind of thing there: a letter, a gap, or an unknown.

trimAl asks every sequence about every other. But how many sequences have a gap in a column is the same number whoever asks. `gyrase prune` counts each column once and looks every position up. It would be about as fast in C++. The method makes the difference and not the language. The idea is not new: Matthieu Vilain [proposed it to trimAl](https://github.com/inab/trimal/issues/127) after 16 hours were not enough for 200,000 sequences, and wrote a Python version that took about 5 minutes and 36 GB. `gyrase prune` keeps only three counts per column. On a made-up alignment of that size it takes less than a second and 1.05 GB, about the size of the file.

It was written from trimAl's documentation and output, not from its code, which is under the GPL. 1,797 of 1,800 random alignments gave the same file as trimAl 1.5.1, byte for byte. The other three are the first line here:

| | trimAl 1.5.1 | gyrase |
|---|---|---|
| 15 of 25 others agree, `-resoverlap 0.6` | not enough: 0.6 is stored as 0.60000002, so it asks for 16 | enough, 15 of 25 is 0.6 |
| lower case `n` or `x` | a letter | unknown, like `N` and `X` |
| `.` for a gap | a letter | a gap |

## Trimming

`gyrase trim` follows the rules in the papers of [trimAl](https://doi.org/10.1093/bioinformatics/btp348) and [ClipKIT](https://doi.org/10.1371/journal.pbio.3001007). On random alignments, 840 of 840 agree with trimAl and 160 of 160 with ClipKIT. A larger set with odd corners has 137 of 2,762 that differ from trimAl:

- 100 times trimAl kept fewer columns than its own `-cons` asks for. With four columns and `-cons 60` it kept two, which is 50%. gyrase keeps three.
- 18 times several columns were equally good, and the two chose different ones.
- The rest is about dots, lower case and the letters `B` and `Z`.

**pytrimal is not trimAl** when similarity counts. Of 120 alignments trimmed at a similarity threshold, 52 lost other columns than with trimAl 1.5.1. If your pipeline switched from one to the other, look at that.

## Antibodies

2,988 chains, from the PDB and joined from germline genes. gyrase and ANARCI find the same chains in every record. They give the same number to 99.8% of the residues, and exactly the same numbering to 2,969 chains. Where they part:

- For 8 chains the profiles of two species fit equally well, and the two chose different ones.
- On chains with a very long third loop, ANARCI gives up the end of the domain. gyrase keeps it.
- On some shortened chains ANARCI loses two or three residues that it had already placed. A run of 104 matched residues comes back as 102.

Agreement is not truth. Where the answer is known, because the chain was put together from known genes, **both** tools misplace some residues in the framework: each gets 1,634 of 2,100 whole V segments right. `gyrase antibody --germline` looks unmutated V segments up instead and gets 2,096.

## All pairs

EMBOSS `needleall` 6.6.0 reports a lower score than is possible for 338 of 7,675 random pairs, most of them with a sequence of a single letter. `W` against `WA` scores 11 with free ends; EMBOSS says 1. All of gyrase's scores equal the best that Biopython finds. On 703 pairs of real proteins, all three agree.

## A pI below 4.05

The pI of a protein is the pH at which its charges cancel out. Biopython 1.89 looks for it between 4.05 and 12, so every very acidic protein comes out as 4.05, and every very basic one as 12:

```python
from Bio.SeqUtils.IsoelectricPoint import IsoelectricPoint as I
p = I("DDEEDDEE"); p.pi(), p.charge_at_pH(p.pi())   # 4.05, and a charge of -2.3 there instead of 0
```

gyrase uses the same constants and looks from 0 to 14. In Biopython, starting `pi()` with `min_=0, max_=14` does it. It was reported in [biopython#5312](https://github.com/biopython/biopython/issues/5312).

## Making the rest as fast as the search

After 0.4.0 we went through the other commands, with one rule: every byte of the output stays. The numbers are in [benchmarks.md](benchmarks.md#since-040). What paid off:

- **Counting k-mers by sorting.** A hash table misses the cache at every letter, and sixty million random letters needed 5 GB. Dealing the k-mers out into 256 heaps by their first letters, and sorting each heap in the cache, takes a twentieth of the cycles and a fifth of the memory.
- **Aligning eight rows at a time.** Each row of a strip lies one column behind the one above. So the eight cells of a step do not depend on each other, and every cell gets the value and the mark that it would get alone. Ties break as before.
- **Ruling pairs out for `all-pairs --at-least`.** The letters that two proteins share limit how many columns can be identical. Words of three letters say more: each column that differs breaks at most three of them. At 80% the letters alone rule out few strangers, and the words nearly all.
- **Newton instead of halving for the pI.** The charge just below and just above the answer must have the right sign, by much more than rounding can change. If the three decimals agree in between, they are the ones that halving gives. If not, in one protein of 2,500, halving decides.
- **Looking codons up.** A table of all 4,096 triples of base sets replaced a loop over 64 codons for each codon with an `N`, and plain codons go sixteen at a time.

And what did not, or not as much as hoped:

- **Keeping the compiled kernel for the graphics chip.** We took the 40 ms at the start of a search for compiling. Of 36 ms, 32 go to `MTLCreateSystemDefaultDevice`, before any kernel is involved. macOS remembers the compiled kernel itself, and hands it over in 1 to 2 ms. A library compiled beforehand opens no faster.
- **Sums that have to keep every bit.** `trim` and `antibody` add up fractions, and a sum in another order differs in its last bits. So the order is fixed, and each addition has to wait for the one before. Independent columns can still go side by side, which made `trim` three times faster. In `antibody` half of the instructions went, but only a fifth of the time.
- **K-mers of a single letter repeated.** Fifteen million times `A` is the one input that got slower, 0.12 s of processor time instead of 0.04: the table had only one slot to go to, and sorting does not know that.
- **Plain DNA in `translate`, and `stats`.** What is left is reading the file and copying the lines.

Ideas that we measured or worked out, and left alone because each is worth less than a third:

- In `all-pairs`, packing the two counters of a cell into one number. It only works when the shorter sequence has up to 255 letters, and saves a fifth of the instructions there.
- In `antibody`, summing over the paths of several profiles at a time. That is a quarter of the work.
- Loading Metal only for a search. Every command spends about 3 ms on it at the start.

## Blood 0.0.19

Blood is pre-alpha, and this was a real program for it to chew on. What we met:

- **Two commands in a tuple variant crash the generator.** `enum Cmd { One(A), Two(A) }` gives `encode: malformed at 594`; `One { args: A }` works. Reported with a fix as [blood#428](https://github.com/anomalyco/blood/issues/428).
- **`Option<Handle>` as the result of a C function** needs a private field in `Handle`, and the error does not say so. Reported as [blood#634](https://github.com/anomalyco/blood/issues/634).
- **The `gpu` package only pretends.** Its one device logs the calls and never runs the shader, without an error. gyrase talks to Metal through `@objc` instead.
- **Mac-only calls must be guarded in the function that makes them,** not in its caller, or a Linux build says `foreign symbol ... is reachable`.
- **A struct that borrows a slice passes `blood check`, but not `blood build`,** once it goes into a `Vec`: `function returns a borrowed register as owned`. Owning a copy avoids it.
- **A rotation by a variable goes through memory.** `alignr(a, b, k)` is one instruction when `k` is known beforehand. In a loop over `[8, 4, 2, 1]` it was a sixth of our running time.

- **A call inside a hot loop is dear, even one that never happens.** Writing to a `Vec` in a field checks each time whether the buffer may be written to, and that check is a call. All vectors are then saved around it. Passing plain slices to a function of its own, and making its first and last steps elsewhere, halved the instructions of `align`.

What we liked: vectors, threads and tests on random input all come with the language, and the hot loops come out as tight as we could have written them by hand.

## Blood 0.0.30

Every command gives the same bytes as before. What changed on the way from 0.0.19:

- **Our reports are in.** Commands in a tuple variant and `Option<Handle>` from a C function were both fixed. So was the struct that borrows a slice and goes into a `Vec`.
- **A large buffer costs more to grow on a Mac.** In 0.0.24 and later a buffer above 2 MB is copied when it grows, and for a moment both copies count. [That is on purpose](https://github.com/anomalyco/blood/pull/3591): growing it in place left memory behind when a program read many files. A sequence of 60 million letters took `kmers` from 66 MB to 164 MB. gyrase now asks for room once, from the size of the file, and is back at 68 MB. A gzipped file does not say how large it gets, so there gyrase goes by how much the first part grew. That brings 165 MB down to 71. From a gzipped pipe it still takes 165, because nobody knows how much is to come.
- **Tests that use `Tasks.Deterministic` run in Blood's test VM,** which stops at 64 MB. In 0.0.30 there is no way to raise that ([blood#9310](https://github.com/anomalyco/blood/issues/9310)); a later version [gets one](https://github.com/anomalyco/blood/pull/14165). Five of ours loaded a library hundreds of times, and were refused. They run on `PoolTasks` now, with every case they had.
