---
license: cc-by-4.0
task_categories:
  - zero-shot-classification
tags:
  - biology
  - genomics
  - eDNA
  - 18S
  - 16S
  - benchmark
  - novelty-detection
pretty_name: Dark taxa novelty, v1.0
size_categories:
  - 1K<n<10K
---

# Dark taxa novelty, v1.0

**Can a model recognise a taxon it has never seen?**

Below five hundred metres, most of what you sequence from seawater matches no
named species. A reference database answers that with silence, because a
catalogue can only return what is in it. A model that reads sequence can in
principle say "this looks like nothing I know" without knowing what it is
instead. This set measures whether it actually can.

There was no fixed set for that question, so everyone reported it on their own
data and no two numbers could be compared. This one is frozen and versioned, so
a number measured today still means something next year.

## What is in it

| file | what |
|---|---|
| `reference.fasta` | 960 sequences, 16 from each of 60 reference groups |
| `reference.groups` | the group label for each, one per line, same order |
| `known.fasta` | 400 queries from those same groups, not in the reference set |
| `novel.fasta` | 400 queries from 35 of the 40 held-out taxa |
| `benchmark.json` | the held-out taxa, the counts, and the exact split |
| `baseline.py` | the floor below, in one file, numpy and nothing else |
| `sintax_baseline.py` | the bar below, the same files through `vsearch --sintax` |

Every sequence carries its accession, its source database and its taxon in the
FASTA header. 1,665 of 1,760 could be traced back to an accession; the rest
carry a positional identifier instead.

## How to use it

Score each query with your model, in whatever way gives one number per sequence
where higher means more expected. Then compute the AUC: how often a sequence
from `known.fasta` outranks one from `novel.fasta`. 0.5 is guessing.

Report a bootstrap interval with it. An AUC without one invites reading noise as
progress.

Two things to keep the comparison fair. Give every model the same sequences and
the same length, because more context is easier and that advantage has nothing
to do with the model. And compare rankings, not likelihoods: the log-likelihoods
of two models sit on different scales.

## The baselines to beat

Counting four-letter words. Take the 4-mer profile of a query, compare it to one
centroid per reference group, and keep the nearest. No training, no weights, no
GPU, and it runs in under three seconds on a laptop.

`baseline.py` in this repository is that method, in one file, with numpy as its
only dependency. The 4-mer rows below came out of it, measured on the files
beside it on 24 November 2026, so you can reproduce the row you want to beat
before you try to beat it.

`sintax_baseline.py` is the second method, the same files through
`vsearch --sintax` at the one rank this set has. It needs vsearch as well as
numpy, and it borrows `baseline.py`'s own AUC and interval functions, so its
rows are computed the same way as the 4-mer rows and the two can be read
side by side. Those rows were measured on 17 December 2026 with vsearch 2.32.0.

| method | length | AUC | 95% over rows | 95% over taxa |
|---|---|---|---|---|
| one centroid per group | 300 bases | **0.7329** | [0.6976, 0.7674] | [0.6249, 0.8369] |
| one centroid per group | 512 bases | **0.7578** | [0.7225, 0.7910] | [0.6426, 0.8680] |
| one centroid per group | full read | **0.7741** | [0.7389, 0.8075] | [0.6578, 0.8874] |
| nearest single sequence | full read | 0.8022 | [0.7690, 0.8350] | [0.6727, 0.9174] |
| `vsearch --sintax` | 300 bases | 0.8200 | [0.7893, 0.8486] | [0.6817, 0.9366] |
| `vsearch --sintax` | 512 bases | 0.8571 | [0.8305, 0.8824] | [0.7279, 0.9565] |
| `vsearch --sintax` | full read | **0.8957** | [0.8728, 0.9205] | [0.7749, 0.9818] |

Guessing is 0.5000. The median sequence here is about 1,450 bases, so "full
read" is roughly three times the longest crop.

**More context helps, and it helps monotonically**: 0.7329, 0.7578, 0.7741 as
the crop goes from 300 to 512 to the whole read, with nothing else changed. That
is why a model read at one length may only be compared with a baseline measured
at that same length. An extra 212 bases is worth about 0.025 AUC here, which is
larger than the gap between several published models.

**One centroid per group, not the nearest single reference sequence.** Taking the
nearest single sequence rewards a query that happens to resemble one odd record,
and gives a large group more chances to win simply by being large. Measured, that
choice is worth 0.0281 and it goes *up*, not down: 0.8022 against 0.7741. So the
row we ask you to beat is the more conservative of the two, and `--nearest` runs
it the other way if you want to see that for yourself.

**Two baselines, because they answer different questions.** The 4-mer rows are a
floor: they ask whether a model has learned anything a word count does not
already carry. The SINTAX rows are a bar: SINTAX is what a practitioner runs
today, its bootstrap confidence is the field's standard signal for "this read is
not in the database", and it reads the same reference group labels the 4-mer
centroid reads. Paired on the same queries at full read length, SINTAX is
+0.1216 above the 4-mer centroid, [+0.0901, +0.1560] over rows and [+0.0477,
+0.1972] over taxa, with 100.0% and 99.8% of resamples positive. Clearing the
floor is not the same as being useful; clearing the bar is.

The contrast above is paired, and that is the point of stating it. Read as two
independent intervals, the SINTAX and 4-mer taxa ranges overlap heavily while
the row ranges do not. When both methods score the same queries, overlapping
independent intervals are not evidence of no difference.

**SINTAX has a seed, and it is worth 0.004.** Seeds 1 to 5 give 0.8957, 0.8916,
0.8926, 0.8929 and 0.8947 on the whole sequence, a span of 0.0041 around a mean
of 0.8935. Each run is bit-stable and `--threads` does not move it. The row
above is seed 1, the default. A gap under 0.004 against this row is not a gap.

An earlier version of this file said 0.755 for this baseline and put the centroid
choice at "about 0.09". Neither survived being measured on the published files.
The number was close to the 512-base crop and the 0.09 was three times too large.
Both are corrected above.

## How the split was made

Whole taxa are held out, never random rows. Sequences within one taxon are not
independent of each other, so a random split lets a model answer from memory and
call it recognition.

The forty held-out taxa are listed in `benchmark.json`. They were chosen by seed
from the groups with between 30 and 4,000 records, so every one has enough
sequences to measure with and none is so large that holding it out reshapes the
rest.

Forty are held out of the reference set; the 400 novel queries were then drawn
from them and landed on 35. Five contributed none at all - AKIW781,
Acanthocephala, Acidaminobacteraceae, Mollicutes and Pelagophyceae:plas - and
seven are represented by a single sequence. Count the `group=` labels in
`novel.fasta` and you get 35, not 40. This paragraph is the correction; the
files themselves are frozen and unchanged.

## Sources and licence

Sequences come from:

- [SILVA](https://www.arb-silva.de), CC-BY 4.0
- [PR2](https://pr2-database.org), MIT

Both permit redistribution and commercial use with attribution, which is given
here and in the FASTA headers. This set is released under CC-BY 4.0 on the same
terms.

## Versioning

A benchmark that changes is not a benchmark. This set is frozen at v1.0. If a
second version is ever needed it will sit beside this one, not replace it.

---

Built by [Silent Operon](https://silentoperon.com). Code:
[github.com/silentoperon/eh14x](https://github.com/silentoperon/eh14x)
