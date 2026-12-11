# E. coli integration profiling (`apps/ecoli_profiling`)

Where does an RNA-guided element integrate across an *E. coli* genome? Give the
pipeline a donor sequence, a reference genome, a guide and paired FASTQs, and
it reports insertion sites **per unique molecule**, with the quality control
needed to tell signal from artifact.

Validated on three systems with no per-system settings: a synthetic CAST
(NovoCAST), a natural CAST (IF3A, Tn6677-derived) and a bridge recombinase
(IS621). Those datasets live in [`examples/`](examples).

## How to run it

```bash
conda env create -f ../../environment.yml   # first time only
conda activate seqsuite
```

```bash
python3 map_junction_insertions.py \
    --donor  donor.gb \
    --ref    genome.fasta \
    --guide  guide.txt \
    --r1     sample_R1.fastq.gz \
    --r2     sample_R2.fastq.gz \
    --outdir out/
```

That is the whole interface. `--donor` takes SnapGene `.dna`, GenBank `.gb` or
FASTA, and **only its sequence is read** — no `Cargo` feature, no annotation of
any kind. `--guide` takes the sequence or a file containing it, and is
optional. There is no `--donor-seq`, no `--donor-side` and no `--min-overlap`.
`--primer` exists but is only needed when the primer audit below says the
detected primer is wrong.

## Why the interface changed

The old pipeline asked you for a junction-proximal donor sequence and which end
of the alignment to call. Both were guesses, and both failed silently.
cutadapt ran with `--discard-untrimmed` and an overlap requirement equal to the
pasted sequence's length, so a paste that was too long, reverse-complemented or
from the wrong end discarded every read. A paste shaped like the PCR primer did
something worse: it trimmed the primer off mispriming products and reported
whatever followed as insertions.

On the IF3A dataset that is not a hypothetical. Its end-specific primer sits 72
bp inside the transposon's left end and the reads are 76 nt, so R1 physically
cannot reach the genome — it stops about 18 bp short. The old pipeline reported
841 "insertion sites", **none of them within 5 bp of a real junction**, while
missing the actual site entirely. The real signal is carried by R2, and sits at
one locus: `contig_1:1,442,15x`, with 96.9% of donor-containing molecules.

## How it works

**1. The junction site is discovered, not supplied** ([`junction.py`](junction.py)).
Every junction read switches from donor sequence to genomic sequence at one
position; projecting that switch onto donor coordinates piles the reads onto
the site itself. Discovery recovers each donor's annotated site exactly,
having read no annotation:

| system | called site | annotated | distance from primer | junction carried by |
|---|---|---|---|---|
| NovoCAST FLIT03 | donor **2343** | `misc_feature …2343` | 34 bp | R1 and R2 |
| IF3A (Tn6677) | donor **1010** | LE tip 1010 | 72 bp | **R2 only** |
| IS621 (recombinase) | donor **2963** | `misc_feature 2961..2974` | 61 bp | R1 and R2 |

IS621's junction sits across the plasmid origin, which is why the donor is
indexed doubled when circular.

**2. Priming is separated from transposition.** A PCR primer is synthetic, so a
read that is *primer then genome* proves nothing about the template — only
donor sequence **beyond** the primer shows the molecule ever contained the
donor. Reads failing that test are counted as `primer_only` and discarded. On
NovoCAST 89% of reads carry donor past the primer; on IF3A only 32%, and the
priming pile outnumbers the real site 40 to 1 before filtering.

**3. Both mates are kept and classified** ([`molecules.py`](molecules.py)).
Every pair lands in exactly one class — `junction`, `bounded`, `donor_only`,
`primer_only`, `backbone`, `genome_only`, `unassignable` — and every class is
reported. `bounded` is for molecules that contain donor *and* genome without
either mate crossing the boundary: no exact coordinate, but a real molecule.
That is 19% of IF3A and would otherwise be thrown away. Backbone rejection
falls out of the same step, decided against the discovered site rather than a
hand-annotated `Cargo` feature.

**4. The donor side is cut off before alignment** ([`trim.py`](trim.py)).
<a name="trimming-the-donor-side"></a>
Donor and genome are in one index, so the aligner reports whichever explains
more of the read — and that is the donor whenever the donor side is longer than
the genomic remainder. The read lands on the `DONOR` contig, classification
asks for a mate on a genome contig, and a good junction is thrown away.

The AcCAST libraries are built exactly that way: an 80 nt end-specific primer
whose 3' end sits at the transposon tip, and at most 70 bp of genome after it.
The aligner sent **100% of their junction reads to the donor**, and the pipeline
found one junction read in five of what was there.

The donor side carries no genomic information — its sequence is known and
identical in every read. Once a read's boundary has been located in sequence
space, which needs only the donor index and no aligner, the donor side is cut
away and the genomic remainder aligned alone. The insertion is then simply the
end of that alignment, with no extrapolation through a soft clip and no
competition from the donor contig. Reads with no donor, reads stopping short of
the site, and reads whose boundary is elsewhere are passed through untouched.
`--no-trim-junctions` restores the old whole-read behaviour, for reproducing an
earlier run.

Recovery on the three example libraries, junction reads before → after:
NovoCAST 2,902 → 4,200; IF3A 2,381 → 2,720; IS621 7,895 → 33,963.

**5. Reads collapse into molecules.** A unique molecule is
`(ref, insertion, strand, Tn5 cut site)`. Tn5 cuts at random, so pairs agreeing
on all four are PCR duplicates of one founding molecule — which is how
molecules are counted without a UMI. It matters: IF3A's 2,720 junction reads
are 46 molecules, a 98.3% duplication rate.

**6. On-target metrics assume nothing** ([`core/targeting.py`](../../core/targeting.py)).
Offsets are measured from where the guide matches the genome, in the guide's
own frame. The preferred offset is *fitted from the data* rather than taken
from a constant, so:

| system | measured offset | note |
|---|---|---|
| NovoCAST | **+75 ± 28 bp** | `predict_insertion.py` hard-codes 71 |
| IS621 | **−5 bp** | no PAM; inserts inside its target site |

Headline on-target is the fraction within ±500 bp, reported beside the full
window curve, the fitted mode with its *n*, fold enrichment over genome-wide
density, and the guide's genomic match count. A guide matching many places
makes a pooled percentage meaningless, so that count is reported first.

<a name="checking-the-primer"></a>
## Which end the library reads out through

A donor has more than one place where donor sequence can stop and something
else begin, and the pipeline has to decide which of them the library actually
amplifies. It ranks the candidates by **reads that could be placed on the
genome** -- those carrying at least `MIN_MAPPABLE_TAIL` (20 bp) of non-donor
sequence past the boundary -- and only falls back to raw read count to break
ties or when nothing anywhere is placeable.

Ranking by raw read count is the obvious thing and it is wrong. On ShCAST:

```
donor        span  body   reads from primer   overlap  tail
 3006   3003-3009  down   14456     1322 bp     14-64    13   <- chosen on read count
 1709   1706-1712  down    5056       25 bp     14-49    29   <- the real end
```

The 3006 cluster has nearly three times the reads, but its tails are 13 bp:
over `--min-tail` and under bwa's 19 bp seed, so adapter and low-quality
run-off that can never become a junction call. It is also 1,322 bp from the
primer, which no 151 bp read can span. Picking it gave **54 junction reads and
0% on target**; the real end 24 bp past the primer gives **32,263 reads, 907
molecules and 87% on target at 4,028x enrichment**.

The tell in the QC file is the trimming line: `at the site but keeping <20 bp
of genome` was 148,944 of 826,166 reads against the wrong end and 5,639
against the right one. A large number there means the called end is not the
one the reads can reach.

Read count is not the only trap. A candidate can have long, perfectly
placeable tails and still be impossible, if it is further from the primer than
one read:

```
donor        span  body   reads from primer   overlap  tail  mates
 1684   1681-1687  down    4439        0 bp     14-31    38  R1=995,R2=3444   <- priming artifact
 2937   2934-2940    up    3584     1253 bp     14-64    34  R2=3584
 1708   1705-1711  down    1047       24 bp     14-48    22  R1=495,R2=552    <- the real end
```

This is ShCAST sample 30. The 2937 cluster has 34 bp tails, so the placeable-
reads rule above does not touch it, and it outnumbers the real end three to
one. But a junction read has to carry the primer *and* the junction, and 2937
is 1,253 bp from the primer -- no 151 bp read can span that. It is supported
entirely by the tagmentation mate, which has no primer and can start anywhere
on the plasmid. Picking it gave **7 junction reads**; the real end gives
**9,306 reads, 728 molecules, 74.9% on target**.

So candidates further from the primer's 3' end than the longest read in the
sample are labelled `out of reach` and skipped. The bound comes from the data
rather than a constant, and if it would rule out *everything* the labels are
left alone -- an unreachable end beats no end at all. Sample 4 hid this bug:
there the real end happened to outrank 2937 on read count anyway.

`--site` overrides the choice if it is ever still wrong.

## Checking the primer

Two of the pipeline's safety nets hang off the donor primer. `judge_clusters`
treats a breakpoint at the primer's 3' end as mispriming rather than a
transposon end, and `--min-beyond-primer` refuses to believe a molecule
carried the donor unless there is donor sequence past the primer. Both are
only as good as the primer, and the primer is detected, not supplied.

Detection can return a prefix of the real oligo. It grows the primer one base
at a time and stops at the first base where the carriers disagree, which on a
library with two oligos sharing a 5' handle happens about twenty bases in --
while the reads go on agreeing for another sixty. Checked against the six real
libraries in and around this repo, **five report a primer of 18-21 bp whose
reads carry a constant block three to four times longer.**

The damage is not a wrong coordinate, it is a dead safety net. When the
reported primer stops 60 bp short of the oligo's real 3' end, every read --
genuine junction and mispriming alike -- has donor sequence "beyond the
primer", so `--min-beyond-primer` passes everything and discriminates nothing.
Nobody is told.

### The opposite failure, which is worse

Detection can also run *past* the oligo, and that does not merely blunt the
safety net -- it inverts it. Growing the primer stops where the carriers
disagree, so it is blind to template every carrier shares. Consider what a
junction read is: the oligo, then the donor between the oligo and the element
end, then target DNA. Every junction read in a library carries that middle
stretch identically.

On the in vitro psP3 library, of 78,499 reads carrying the 18 bp oligo:

```
donor 1711:  30,486  (38.8%)   27 bp past the oligo   <- junction reads
donor 1813:  11,243  (14.3%)
donor 1708:   7,397  ( 9.4%)
diverging within 6 bp of the oligo's 3' end:  1,216  (1.5%)
```

98.5% agree from the oligo's end to the element end, so at a 0.9 agreement bar
the primer grew 24 bp and its 3' end landed *on the element end itself*. There
was then no donor beyond the primer for any read, so `--min-beyond-primer`
rejected all 24,208 junction reads as "no evidence", filed them as
`primer_only`, and the mispriming diagnostic reported them as 107 mispriming
sites -- 94.4% of them at one position, which was the real on-target insertion
site. The library read 0.6% junctions instead of 27.3%.

Note which reads sustain this: the junction reads. Discarding the unreacted-
donor background first does not help -- removing all 37,584 such reads (47% of
the sample) moved the call from donor 1708 to 1707. The only population that
reveals where the oligo ends is that 1.5% of genuine primer-genome reads, and
a majority vote cannot see them.

Hence `EXTEND_AGREEMENT = 0.99`. A real oligo is constant by construction, so
near-unanimity is the honest bar, and the two errors are not symmetric: erring
short leaves more donor beyond the primer, which is what the junction test
wants, while erring long erases the test. At 0.99 the five working libraries
lose 1-5 bp off primers sitting 26-70 bp inside their element ends, and every
class count on both in vivo datasets is unchanged.

It remains a frequency cutoff sitting above one library's mispriming rate, not
a general solution. A library with fewer such reads could still over-extend.
Distinguishing structured divergence -- tails that place onto the target --
from sequencing noise would be the durable fix. The primer audit reports the
longer candidate either way, and `--primer LABEL=SEQ` overrides detection.

So every run now prints a primer audit, and writes it into the QC file. It
re-derives the constant block independently of detection, without stopping at
the first disagreement, and reports each place where a population of reads
leaves. Those are the candidate 3' ends:

```
primer checks
     R1 primer in use: CTGAAAAACAACCACCAC (18 bp, donor 3' end 399)
     R1 candidate 3' ends: 21 bp -> donor 396 (10,125 reads diverge),
                           81 bp -> donor 336 (1,462 reads diverge)
     R1 best supported: 21 bp, donor 396
  !! R1 WARNING: 1,462 reads diverge at 81 bp, donor 336, which is the called
     junction at 336. That is a second oligo reading out to the transposon
     tip. The pipeline is using a 18 bp primer instead, so those reads are
     scored with --min-beyond-primer measured from the wrong place.
```

"Best supported" is the longest candidate that still stops short of the
junction. Longest, because a longer primer is a more specific anchor and
leaves less of the oligo to be miscounted as donor evidence. Short of the
junction, because a primer that reaches it leaves no donor between primer and
insertion at all -- a legal design, and the one IF3A uses, but it costs the
beyond-primer check entirely, which is the second thing the audit says out
loud.

The checks are:

| Check | What it means |
|---|---|
| under-called primer | a longer candidate 3' end stops short of the junction; the primer in use is probably a prefix |
| primer at the junction | `--min-beyond-primer` cannot work on this library and should be `0` |
| a second oligo at the tip | reads diverge at the junction too, so two oligos are in the pool |
| primer not on the donor | mispriming cannot be recognised at all |
| weak support | under half the reads carry it |
| unexplained artifact | a discarded cluster outweighs the called junction and is *not* at the primer's 3' end |

A pile of mispriming at the primer's own 3' end is what the primer is there to
catch, so it is not reported. IS621, the one library of the six whose primer
is detected correctly, passes every check silently.

### When the audit cannot decide

There is a case the reads genuinely cannot settle. If an oligo stops short of
the tip and *every* read carrying it continues into donor, nothing diverges at
its 3' end and no amount of consensus will find it -- the oligo and the donor
template after it are both constant. The audit says what it can see and stops
there. That is what `--primer` is for:

```bash
python3 map_junction_insertions.py ... \
    --primer R1=CTGAAAAACAACCACCACGACATTAATTTGCGAATAACGACACT
```

The sequence is checked against the reads before anything else runs: if it is
not there, the run stops and says so, and if its reverse complement is there
instead it says that too, because that is the usual mistake. `--primer` can be
given for R2 as well, and `--no-primer-audit` turns the checks off.

The audit changes nothing about what the pipeline calls. It is a report.

## Output

| file | one row per | use |
|---|---|---|
| `*.molecules.tsv` | unique molecule | the primary result |
| `*.reads.tsv` | junction read pair | per-read detail |
| `*.sites.tsv` | insertion site | molecules and reads per site |
| `*.bounded.tsv` | bounded molecule | donor+genome pairs whose junction was not sequenced |
| `*.unused.tsv` | pair yielding no junction | why the other 95% were dropped |
| `*.unused.<class>.fasta` | read | the sequences themselves, per class |
| `*.mispriming.tsv` | priming site | where the primer fired off-target |
| `*.qc.txt` | — | class breakdown, duplication, targeting |
| `*.profile.png` | — | the genomic profile, reads and molecules together |
| `*.pileup.png` | — | fragments at one locus, one row each |
| `*.mispriming.png` | — | the off-target priming sites, genome-wide |

## Where the primer went instead

The insertion profile says where the element landed. On a library that is two
thirds primer-genome product, the more actionable figure is the other one:
where the primer fired when it missed the donor. `map_junction_insertions.py`
writes it on every run, as `*.mispriming.png` and `*.mispriming.tsv`, from the
genomic positions of the `primer_only` pairs.

It is drawn even when the run finds no insertions at all. A library that
yielded nothing is exactly the one whose priming needs looking at, and gating
the diagnostic on a successful run would withhold it precisely then.

The figure has two panels. The upper one is the genome-wide profile with the
busiest sites labelled. The lower one is the test of the mechanism: how much
of the primer's **3' end** the genome matches at each site, weighted by reads.
The oligo extends from its 3' end, so that end is what has to be held down;
the 5' end can dangle. If that histogram were flat, these reads would not be
priming events and something else would be going on.

PD3 and PD2 both put **39%** of their primer-genome reads on sites with an
8 bp or better 3' match, against **0.017% expected by chance**. The busiest:

| site | reads | 3' match |
|---|---|---|
| contig_1:2,796,872 − | 5,515 | 12 bp |
| contig_1:3,086,227 − | 4,463 | 10 bp |
| contig_1:3,303,225 + | 3,364 | 9 bp |

Two details decide whether this table says anything, and both were found by
getting them wrong first.

**It judges against the audited primer, not the one in use.** The comparison
is entirely about the 3' end, so a 3'-truncated primer destroys it: with PD3's
under-called 18 bp primer the busiest site scores 2 bp and reads "not
explained by priming", while the audited 21 bp scores 12. The annotation
therefore uses the longest primer the audit can support and says so in the QC
file. What the pipeline *classifies* with is untouched -- see
[Checking the primer](#checking-the-primer).

**The comparison slides.** The recorded boundary wobbles by a few bases, the
same smear that spreads the donor coordinate over 393-399, so the match is
taken as the best over +/-5 and the offset is reported. Pinned, PD3's second
busiest site scores 0; allowed to slide 3 bases, 10. The cost is that a site
with no real complementarity now scores a base or two by chance across the
eleven offsets tried, which is why the 2 bp bar is the tallest in the
histogram and why the headline figure is quoted against a chance baseline
rather than alone.

So: roughly 40% of the mispriming is ordinary 3' complementarity, and the
rest is not explained that way. Both samples agree closely enough that this
looks like a property of the oligo rather than of a prep.

### What `bounded` means

The other classes are self-describing; this one is not. A `bounded` pair has
donor on one mate and genome on the other, so the element and the locus are in
one molecule -- but the junction itself fell in the unsequenced gap between the
mates, so no exact insertion coordinate exists. It is evidence of an insertion
near a place, with the coordinate bounded rather than measured, which is where
the name comes from. `bounded.tsv` keeps the interval (`bound_lo`, `bound_hi`)
and the Tn5 end; `molecules.tsv` cannot hold it, because it has no `ins0`.

It is rare in tagmentation data, because the donor-side primer sits close
enough to the transposon end that the junction normally lands inside R1: 3
pairs in PD3, 0 in PD2. A library where `bounded` climbed into the thousands
would be saying the primer had drifted too far from the end, which is worth
knowing.

### The reads that yielded no junction

`*.qc.txt` says how many pairs fell in each class; `*.unused.tsv` says which
ones. Every pair that did not become a junction is there with its class, so
`reads.tsv` and `unused.tsv` together account for every pair the run saw --
the end-to-end test asserts that sum against the stated total.

It is the larger file of the two, because the junctions are the minority. PD3:

| class | pairs | share |
|---|---|---|
| `primer_only` | 127,927 | 67.0% |
| `donor_only` | 35,938 | 18.8% |
| `unassignable` | 11,620 | 6.1% |
| `genome_only` | 5,352 | 2.8% |
| `backbone` | 33 | 0.0% |
| `bounded` | 3 | 0.0% |
| *(junction)* | *10,006* | *5.2%* |

Which columns are filled depends on the class, and the blanks are honest
rather than missing: a `donor_only` pair carries nothing but its name, because
no genomic coordinate was ever established for it. `primer_only` and
`backbone` carry `donor_coord`, the donor position their boundary sat on --
useful for telling a mispriming pile from a real one. `genome_only` carries
`ref` and `pos`, so background that stacks somewhere real stands out.

```
# where does the primer-only pile sit on the donor?
cut -f2,5 out/*.unused.tsv | awk -F'\t' '$1=="primer_only"' | sort -k2n | uniq -c | sort -rn | head

# is the genome-only background flat, or piled on one locus?
awk -F'\t' '$2=="genome_only" {print $3, int($4/10000)}' out/*.unused.tsv | sort | uniq -c | sort -rn | head
```

`bounded` pairs appear both here and in `bounded.tsv`, which keeps the
interval each one bounds; this file only counts them.

### Reading the sequences

The census says which pairs were dropped; `*.unused.<class>.fasta` says what
they look like. One file per class, both mates of each pair (`>id/1`, `>id/2`),
capped at `--unused-seqs` pairs per class -- 500 by default, `0` for none, `-1`
for all of them, which is tens of MB on a real library. The sample is a seeded
reservoir, so it is spread across the whole run rather than taken from the
first tile of the flowcell, and the same input gives the same sample.

Two things about these sequences are easy to misread.

They are in **sequenced orientation**, not BAM orientation: bwa stores a
minus-strand read reverse-complemented, which would hide a 5' primer from
anyone looking for one. They are reverse-complemented back.

They are the read the **classifier saw**, which on the donor side may already
have been trimmed before alignment. On PD3, 3 of 4,000 sampled sequences
differ from the raw FASTQ, and all three are trimmed reads, each a strict
substring of the original. That is deliberate -- the question these files
answer is why the classifier dropped the pair -- but it means they are not a
substitute for the raw FASTQ if what you want is the full molecule.

A worked check on PD3. The primer in use is 18 bp, and in the `primer_only`
file it sits at offset 1-5 rather than 0, because the oligos are staggered:

```
GAGGCCTGAAAAACAACCACCACGACTGCCACCGAGGATGAGAACTGTCTT...
   CTGAAAAACAACCACCAC   <- the primer, at offset 3
```

426 of 500 sampled `primer_only` R1 reads carry it exactly. 65 of 500
`genome_only` reads carry it too, which looks like a misclassification and
needs a real explanation rather than a plausible one.

It is the `MIN_CLIP_TO_SEARCH = 6` gate. The donor index is only consulted for
a mate that bwa could not place cleanly on the genome -- specifically, one with
at least 6 bp of soft clip. Realigning all 65 of those reads shows every one
landing on the genome at mapq >= 20 with a soft clip of **5 bp or less**, so
the donor check never runs and they fall through to `genome_only`. Feeding the
same 65 reads to the donor index directly does place all of them, on 21-22 bp
of donor with a usable boundary: by sequence they are `primer_only` reads.

The reason bwa can absorb the primer into a genomic alignment is the same
reason the mispriming happened. The genome holds no exact match to the 18 bp
primer, but 374 sites matching its last 8 bases and 31 matching its last 10 --
enough 3' identity for extension to score better than clipping.

So the `primer_only` / `genome_only` boundary is partly an artifact of that
threshold, and `primer_only` is mildly under-reported: about 13% of the
`genome_only` sample, some 700 of PD3's 5,352, or 0.4% of the library. It does
not touch any insertion call, since both classes are excluded from junctions
either way -- but do not read the two counts as a clean split between
mispriming and background.

## Looking at the collapse

Reporting per molecule is what keeps a PCR-duplicated site from inflating
every number downstream, but the collapse itself leaves no trace in the
output. `molecules.tsv` gives one row per molecule and a read count;
`reads.tsv` gives one row per read and never says which molecule it joined.

Every run writes `<stem>.pileup.png` alongside the profile, drawn at the guide
target when there is one and at the busiest insertion otherwise -- the profile
says where the insertions are, the pileup says whether the busiest one looks
like an integration. `inspect_molecules.py` is the same drawing on demand, for
any locus:

```bash
python3 inspect_molecules.py --reads out/sample.reads.tsv \
    --guide guide.txt --genome genome.fasta
```

Each fragment is drawn from its insertion boundary to its Tn5 cut site, which
are the two ends the pipeline records. The insertion end carries a dot and the
cut end does not, because only one of them is biology: the cut site is where
the transposase happened to land, and it is the random end the duplicate
collapse keys on. Strands are grouped rather than interleaved, so the plot
shows a block of one strand above a block of the other.

Read the shape carefully, because two of its features say nothing. That the
minus-strand fragments point left and the plus-strand fragments point right
is not evidence of anything: the recorded strand *is* the direction the
junction read runs away from the insertion, so the side the cut site falls on
is the same fact written twice, and it would look like this for garbage
input too. The vertical split is a sorting choice, nothing more.

What the picture does tell you is on the other axis. A genuine site gives a
single sharp vertical line of insertion ends -- every molecule agreeing on
the boundary to within the microhomology smear -- and a smooth spread of
fragment lengths behind it, because Tn5 cuts at random. A boundary that
wanders, or fragment lengths that cluster at one value, is the shape of a
mapping artefact rather than an integration. The strand ratio is real as
well: PD3 is 963 minus to 177 plus, a genuine orientation bias, and it is
visible as the relative height of the two blocks.

The window is not centred on the insertion. Fragments run away from it in one
direction only -- the direction *is* the strand -- so a symmetric window gives
each strand half the width and clips the long tail of whichever strand
dominates. It is taken from the extent of the fragments at the locus instead,
with the outermost few percent trimmed so that one chimeric pair cannot
stretch the axis across the chromosome. Below twenty fragments nothing is
trimmed, because at that depth an outlier is indistinguishable from data.
`--at` picks the locus, `--span` forces a plain symmetric window.

The figure grows with the stack rather than dropping rows out of it, to about
two and a half pixels a fragment, so a thousand-deep pileup is drawn whole.

Fragments that do not fit the window end to end are left out rather than drawn
running off the edge, and the title says how many. A fragment cut off at the
axis shows a Tn5 cut that is not there, which is the one measurement the plot
exists to show. Past `--max-rows` the pileup is thinned evenly, never
truncated: the rows are strand-sorted, so cutting the stack off at a row index
would silently delete one whole strand.

`--unit reads` draws every sequenced copy instead of every molecule, so a
well-amplified molecule becomes a visibly thick stack -- the picture PCR
duplication actually makes. `--list` adds the per-molecule read listing,
`--tsv` writes one row per read for plotting elsewhere, `--window 0` switches
the boundary merge off to show raw coordinates, and `--no-plot` prints only.

The text summary is worth a glance on its own, and it checks two things the
collapse rests on:

```
1,140 molecules, 10,006 reads, 8.8 reads per molecule
fragment length: median 240 bp, range 20-810717
boundary spread: 333 molecules (29.2%) have reads that disagree on the
                 insertion coordinate; widest 6 bp
```

The Tn5 cut site **must** be identical across a molecule's reads -- agreeing
on it is the entire basis for calling them duplicates -- so any molecule with
more than one is reported as a warning. Across PD1-3, 6,003 molecules, none
is. The insertion boundary **may** differ by a base or two, the microhomology
smear `MOLECULE_WINDOW` absorbs, and the spread line says how much of the
window was actually used: 0.6% of molecules on PD1, 29.2% on PD3, nothing
wider than the window.

That fragment range is doing real work too. An 810 kb "fragment" is a chimeric
or mismapped pair, not a tagmentation product. PD3 has 16 of them, 1.4% of
molecules and 0.2% of reads, each supported by a single read -- too small to
move any result, and visible here and nowhere else.

## A plasmid target

`--ref` takes FASTA only. A GenBank target has to be converted first, and the
run stops with `no sequences read from ...` if it is not -- loudly, so there is
no chance of a GenBank file being read as a handful of garbage contigs:

```
python3 -c "from Bio import SeqIO; SeqIO.convert('target.gb','genbank','target.fasta','fasta')"
```

That part is bookkeeping. The part that matters is that a plasmid is circular
and the mapper treats the reference as linear, so a fragment whose Tn5 end
falls on the far side of coordinate 0 gets measured the long way round. On a
synthetic 5 kb plasmid with an insertion 30 bp from the origin:

| | planted | without the flag | with `--circular-ref` |
|---|---|---|---|
| insertion | 30 | 31 | 31 |
| Tn5 cut | 4850 | 4999 | 4881 |
| fragment | ~150 bp | **4969 bp** | **151 bp** |

The insertion coordinate survives either way; it is the fragment that does
not. Since the duplicate collapse keys on that far end, molecules near the
origin also merge or split wrongly without the flag.

This is the same bug on a chromosome, where it touches a few hundred bases out
of 4.6 Mb and nobody has ever noticed it. On a 5 kb plasmid it is several
percent of the sequence, which is why the flag exists.

```
map_junction_insertions.py --donor donor.gb --ref plasmid.fasta \
    --r1 R1.fastq.gz --r2 R2.fastq.gz --outdir out \
    --circular-ref --plot-bin 100
```

Set `--plot-bin` too. It defaults to 20 kb, which puts a whole plasmid in one
bar.

A note on what `--circular-ref` does *not* do. It does not double the
reference. Doubling is how the donor is handled, and trying it here was a dead
end worth recording: every read then maps to two identical places, MAPQ falls
to zero, the min-mapq filter discards the library and the run reports no
molecules at all. Nothing needs doubling, because a mate crossing the origin
still aligns to the longer of its two pieces, and that alignment already
contains the cut site. Only the arithmetic was ever wrong -- "furthest from
the insertion" has to mean furthest around the circle.

## Plotting

The mapper writes `*.profile.png` itself, so there is nothing to run for the
standard figure. `--no-plot` skips it and `--plot-bin` changes the bin width.
To redraw it differently:

```bash
python3 plot_profile.py --tsv out/sample.molecules.tsv --unit both \
    --ref genome.fasta --guide guide.txt --bin 20000 --out profile.png
```

`--unit both` (the default) draws **reads as bars against the left axis and
unique molecules as a step line against the right**. The two axes are not
scaled independently: the right one is divided by the library's overall reads
per molecule, so a locus amplified exactly as hard as the library average puts
the line level with the bar. Where the bar towers over the line, that locus is
over-amplified; where the line rises above the bar, it is under-amplified.
That makes the gap between the two series the point of the figure rather than
an artifact of two arbitrary scales.

On IS621 this is immediately legible. The library averages 16.1 reads per
molecule. The 3.07 Mb peak is the tallest bar in the figure at 4,543 reads, but
it carries 28.8 reads per molecule, so its line sits well below its bar — those
reads come from 158 founding molecules. The site at 1.04 Mb has a tenth of the
reads, 460, yet 58 molecules at 7.9 reads per molecule, so its line rises above
its bar. On reads the two differ tenfold; on molecules, under threefold. The
gap between bar and line is what tells you that, and reading only the bars would
have you believe the first site is ten times the event the second one is.

`--unit molecules` and `--unit reads` draw a single unit, split by strand.
`--zoom N` plots ±N bp around the guide; `--fraction` normalises each bin and
needs a single unit, since locked axes cannot each be a fraction of their own
total.

## Example datasets

[`examples/`](examples) tracks each system's donor map and guide, but **not**
its reads or the genome — those are ~127 MB and are git-ignored. The tests that
use them skip when they are absent. Drop the FASTQs and `cJP003_assembly.fasta`
back into the matching folder to reproduce the runs below.

```bash
python3 junction.py --donor examples/if3a/if3a_sternberg_pdonor.gb \
    --r1 examples/if3a/IF3A-D1A-TnSeq_S8_L001_R1_001.fastq.gz \
    --r2 examples/if3a/IF3A-D1A-TnSeq_S8_L001_R2_001.fastq.gz
```

`junction.py` runs standalone as a read-only diagnostic: it reports the primer,
the called site, the priming artifacts and the read budget, and writes nothing.
Run it first on a new library — it is what tells you whether your reads can
reach the junction at all.

## Legacy

`filter_donor_backbone.sh` and `plot_profile.sh` still work and are unchanged,
for scripts that call them. Neither is part of the path above: backbone
rejection is now built into classification, and the gnuplot script reads
columns by position and has no notion of a molecule.
`core/predict_insertion.py` is untouched and uncalled; its constants are
NovoCAST measurements, which is what `core/targeting.py` exists to avoid.

## Requirements

`bwa` and `samtools` on PATH, plus `pysam`, `numpy` and `matplotlib`. cutadapt
is no longer used.

## Tests

```bash
python -m unittest discover -s ../../tests
```

[`tests/test_junction_discovery.py`](../../tests/test_junction_discovery.py)
covers the units and asserts discovery finds each real dataset's annotated
site. [`tests/test_insertion_pipeline.py`](../../tests/test_insertion_pipeline.py)
runs the pipeline end to end over synthetic paired data with planted
insertions, planted PCR duplicates and planted decoys — including a donor whose
`Cargo` annotation deliberately points at the wrong place, so that anything
reading annotations fails the test.
