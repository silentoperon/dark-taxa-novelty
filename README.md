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
  - CO1
  - benchmark
  - novelty-detection
pretty_name: Dark taxa novelty
size_categories:
  - 10K<n<100K
---

# Dark taxa novelty

**Can a model recognise a taxon it has never seen?**

Two tracks. The rRNA track (v1.0, 18S and 16S, in the root) is frozen and
unchanged. The CO1 track (v2.0, in `co1/`) asks the same question on 400 held-out
families instead of 40, and varies reference depth instead of read length.

Below five hundred metres, most of what you sequence from seawater matches no
named species. A reference database answers that with silence, because a
catalogue can only return what is in it. A model that reads sequence can in
principle say "this looks like nothing I know" without knowing what it is
instead. This set measures whether it actually can.

There was no fixed set for that question, so everyone reported it on their own
data and no two numbers could be compared. This one is frozen and versioned, so
a number measured today still means something next year.

## What is in it: the rRNA track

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

## A second track: CO1, and reference depth

The rRNA track above has 40 held-out taxa, of which 35 carry queries. The taxon
is the unit of resampling, so 35 of them is what sets its resolution: the SINTAX
row at full read length spans 0.207 over taxa. That is enough to separate a
model from a word count and not enough to separate two good instruments, which
sit a few hundredths apart. This track answers the same question on 400 held-out
families, where the same measurement spans 0.019.

It is a second track, not a second version. The rRNA files above are frozen and
unchanged.

| file | what |
|---|---|
| `co1/reference.fasta` | 20,000 sequences, 40 from each of 500 reference families |
| `co1/reference.groups` | the family label for each, one per line, same order |
| `co1/known.fasta` | 3,623 queries from those same families, not in the reference set |
| `co1/novel.fasta` | 3,999 queries from 400 families held out whole |
| `co1/benchmark.json` | the held-out families, the counts, and the exact split |

Every sequence is the first 512 clean bases of its record and carries its MIDORI
identifier, so the full record can be looked up. Bases other than A, C, G and T
are dropped rather than guessed, which means a row can be a splice across an N in
the source record.

Run the same two scripts with `--dir co1`, and `--depth` to set how deep the
reference set is:

```
python baseline.py --dir co1 --depth 40
python sintax_baseline.py --dir co1 --depth 40
```

`--depth N` keeps the first N rows of each group in file order, so everyone gets
the same subset without sharing a seed. Without `--depth` the full 40 per family
are used.

### Depth is the axis here, not length

Every sequence in this track is 512 bases, so `--crop` has nothing to vary.
What varies instead is how deep the reference set is, because thin coverage is
what the dark taxa question is actually about, and because the instruments
behave differently along it.

| method | depth 5 | depth 10 | depth 20 | depth 40 |
|---|---|---|---|---|
| one centroid per group | 0.6849 | 0.7074 | 0.7167 | 0.7208 |
| nearest single sequence | 0.7209 | 0.7783 | 0.8341 | 0.8807 |
| `vsearch --sintax` | 0.8321 | 0.8798 | 0.9168 | 0.9421 |

Measured on 17 December 2026 with vsearch 2.32.0, on 3,623 known against 3,999
novel queries at every depth. At depth 40, the 95% intervals over rows and over
taxa: centroid [0.7095, 0.7324] and [0.6943, 0.7470]; nearest single sequence
[0.8729, 0.8886] and [0.8661, 0.8944]; SINTAX [0.9361, 0.9478] and
[0.9325, 0.9515].

**That is what the 400 held-out families buy.** The taxon interval on the rRNA
track spans 0.207 for the same SINTAX measurement; here it spans 0.019. The unit
of resampling is the held-out taxon, so going from 35 of them to 400 narrows the
interval by about eleven times, and only then do two good instruments become
distinguishable.

**The floor's readout matters more here than on the rRNA track.** One centroid
per group saturates: eight times as many reference sequences buy it 0.0359.
The nearest single sequence does not saturate: the same eight times buy it
0.1598. On the rRNA track the nearest readout was worth 0.0281; here it is worth
0.1599 at depth 40. A model compared against the centroid row alone is compared
against a floor that cannot use the data it was given.

### What exposure means on this track

The rRNA track is the clean novelty test: its held-out taxa are held out of
everything.

This track is not that, and the difference has to be stated. The sequences come
from MIDORI, which is also a pretraining corpus for sequence models. SINTAX and
the 4-mer baselines see nothing but `co1/reference.fasta`, so for them the
held-out families are genuinely unseen. A pretrained model may have read them.

We measured that for our own model, because asking others to declare it and not
declaring it ourselves would be worthless.

**Corrected 17 December 2026.** This section previously reported twelve of
twelve novel queries present with 300 or more contiguous identical bases. That
sample was drawn wrong. The held-out side carries ten queries per family in
family order, so the first twelve rows are two families, and twelve rows of two
taxa are not twelve observations. The figure below replaces it.

One novel query from each of twelve randomly drawn held-out families (seed
20261217), searched byte for byte in our pretraining corpus: **nine of the
twelve** are in it with 300 or more contiguous identical bases, median longest
stretch 398, quartiles 238 and 512. Three are not: Macrouridae at 0 bases, with
none of its five 32-mer probes found anywhere in the corpus, and Anthiadidae and
Diomedeidae at 47 each. Per family the longest stretches are 512, 301, 0, 512,
47, 512, 315, 512, 477, 512, 320, 47.

The same search on four novel queries from our rRNA hold-out, where whole taxa
were excluded from pretraining by construction, returns longest stretches of 0,
41, 65 and 74 bases against 320 to 512 on the known side, so the search does
report absence when the data is absent.

So for a model pretrained on MIDORI, including ours, this track largely does not
measure novelty: three families in twelve are genuinely unseen and nine are not.
What it measures instead is whether a query whose family is **absent from the
reference database** can be told from one whose family is present — which is the
question a practitioner actually faces, and the question SINTAX and the 4-mer
baselines answer here on equal terms. If you report a number, say whether
your pretraining data includes MIDORI, GenBank mitochondrial records or BOLD. On this track that
is part of the result, not a footnote to it.

How that holds up as the reference database thins is the depth axis above, and
it is clean for every instrument.

### How the split was made

Whole families are held out, never random rows. 500 families with at least 60
usable records keep 40 reference rows and give 8 queries each; 400 further
families are held out entirely and give 10 queries each. Drawn on seed
20261217 from MIDORI2 UNIQ NUC SP GB274 CO1.

127 genus names that occur in more than one family — real homonyms across
kingdoms — were dropped whole rather than assigned to one of them.

378 queries were dropped before publication because they are byte-identical to
a row in the reference set. MIDORI deduplicates on the whole record, and cutting
every record to 512 bases makes rows equal again: 377 known queries were a free
point for any nearest-neighbour method, and one novel query was simply present
in the reference while the set called it unseen. That is why the known side is
3,623 and not 4,000. The reference set keeps its own duplicates — 18,855
distinct rows of 20,000 — because each is a real record that happens to share a
prefix, and the depth axis needs an exact count per family.

## Sources and licence

Sequences come from:

- [SILVA](https://www.arb-silva.de), CC-BY 4.0 (rRNA track)
- [PR2](https://pr2-database.org), MIT (rRNA track)
- [MIDORI2](https://www.reference-midori.info), CC-BY 4.0 (CO1 track), release
  GB274, version DOI [10.5281/zenodo.24122066](https://doi.org/10.5281/zenodo.24122066),
  described in Leray, Knowlton & Machida 2022, *Environmental DNA* 4(4):894-907,
  [10.1002/edn3.303](https://doi.org/10.1002/edn3.303)

All three permit redistribution and commercial use with attribution, which is
given here and in the FASTA headers. This set is released under CC-BY 4.0 on the
same terms.

The underlying records come from GenBank and ENA. Neither places reuse
restrictions on submissions, but an individual submitter may claim rights that
the archive cannot assess or waive, so a record used commercially is worth
checking at its accession.

## Versioning

A benchmark that changes is not a benchmark. The rRNA track is frozen at v1.0
and nothing in it has changed. The CO1 track sits beside it at v2.0, as that
promise said a second version would. The two scripts gained `--dir` and
`--depth`; with no flags they still print exactly the rows above.

---

Built by [Silent Operon](https://silentoperon.com). Code:
[github.com/silentoperon/eh14x](https://github.com/silentoperon/eh14x)
