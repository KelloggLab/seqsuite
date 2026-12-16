# seqsuite

Kellogg Lab tools for sequence-based assays. The code is split in two: shared
functions in `core/`, and one folder per assay under `apps/`, each with its own
README explaining how to run that pipeline.

**Documentation:** [API reference](docs/API.md) for every function in `core/`.
`docs/index.html` is a landing-page version of the same links, for a browser or
GitHub Pages.

## What's in this repository

```
core/                           Functions shared across the apps
  sequence.py                     Sequence and FASTA primitives: reverse complement, A/T content, alignment
  motifs.py                       Matching a sequence against a motif: IUPAC mismatches, PWMs
  guides.py                       Locating guide RNAs, PAMs and spacers in a genome
  targeting.py                    On-target metrics measured from the data, for any guided system
  insertions.py                   Analysis of an insertion TSV: on-target %, TSD motifs
  predict_insertion.py            Where a NovoCAST is expected to insert (legacy; see below)
  plots.py                        Figures, kept apart from the analysis
  bbmap_workflow.py               The older bbmap insertion-calling workflow
  read_cbcl.py                    Reads Illumina base calls straight out of .cbcl files
  barcodes.py                     Error-tolerant barcode lookup for demultiplexing
  read_snapgene.py                SnapGene .dna -> sequence, topology and features
apps/                           One folder per assay, each with its own README
  ecoli_profiling/                Integration profiling in E. coli
  human_profiling/                UdiTaS: CAST insertion outcomes in human cells
  chipseq/                        Paired-end ChIP-seq
tests/                          Synthetic fixtures and regression tests
environment.yml                 Conda environment with all dependencies, for every app
```

That is the whole top level. Every function has exactly one definition, in
`core/`, and every pipeline step lives with the assay it belongs to.

## The apps

| App | Assay | Start here |
|---|---|---|
| [`apps/ecoli_profiling/`](apps/ecoli_profiling/README.md) | Where an RNA-guided element integrates across an *E. coli* genome, from paired tagmentation sequencing | `map_junction_insertions.py` |
| [`apps/human_profiling/`](apps/human_profiling/README.md) | UdiTaS: CAST insertion outcomes in human cells, read straight from Illumina `.cbcl` | `verify_structure.py` → `recheck_inserts.py` → `extract_salvage.py` |
| [`apps/chipseq/`](apps/chipseq/README.md) | Paired-end ChIP-seq against a bacterial genome | `chipseq_pipeline.sh --help` |

The two profiling apps both collapse reads onto unique molecules before
reporting anything, and differ in where that identity comes from:
`human_profiling` reads a UMI out of the read name, while `ecoli_profiling`
uses the Tn5 cut site, which needs no UMI because Tn5 cuts at random.

## Profiling an integration site

`ecoli_profiling` takes five inputs and nothing else — a donor, a genome, a
guide and the two read files:

```bash
cd apps/ecoli_profiling
python3 map_junction_insertions.py \
    --donor donor.gb --ref genome.fasta --guide <guideRNA string> \
    --r1 sample_R1.fastq.gz --r2 sample_R2.fastq.gz --outdir out/
```

 The donor's junction is **found in the reads** by projecting each read's donor-to-genome
 switch onto donor coordinates, and the donor's annotations are never read — 
 a map with no features, or with the wrong ones, works the same. The same code 
 and the same settings handle a synthetic CAST, a natural CAST and a bridge recombinase.

Every run also audits the primer the two safety nets depend on, because
detection can return a prefix of the real oligo and then
`--min-beyond-primer` silently passes everything. See the app's
[README](apps/ecoli_profiling/README.md#checking-the-primer).

Once the junction is known, the donor side of each junction read is **cut off
before alignment**. It has to be: the donor side is synthetic and carries no
genomic information, and if it is longer than the genomic remainder the aligner
explains the read by the donor and the insertion is lost. On a library with an
80 nt end-specific primer that happens to every single junction read. See the
app's [README](apps/ecoli_profiling/README.md#trimming-the-donor-side).

On-target metrics are measured the same way. `core/targeting.py` finds where
the guide matches, measures each insertion's signed offset in the guide's own
frame, and fits the preferred offset from the data rather than assuming one. 
See the app's [README](apps/ecoli_profiling/README.md) for the full
story, including why the previous interface failed on natural CASTs.

## Methods summary

For a paper's methods section. One paragraph, describing what the pipeline
actually does rather than what it is configured to do:

> Insertion sites were mapped using `map_junction_insertions.py` (seqsuite),
> which requires the donor sequence with its end annotated, the target
> reference, the guide spacer, and paired-end reads. The transposon end is
> taken from the donor's annotation -- a single-base feature marking the
> transferred base -- rather than inferred from the reads, because the end is a
> property of the construct and a read-derived estimate varied by several bases
> between samples of one plasmid. It is then verified independently against the
> reads: donor-derived read segments are located by 14-nt k-mer seeding and
> extended allowing up to two mismatches with a minimum anchor of 12 nt, the
> resulting donor-read breakpoints are clustered within a 3-bp window, and the
> analysis is aborted unless reads are observed terminating precisely at the
> annotated base. Each junction read is then cut at this annotated end
> -- anchored to the discovered coordinate rather than to the position at which
> that individual read's donor match happens to terminate -- and trimmed reads
> are aligned with `bwa mem` against a single index containing both the donor
> and the target reference, so that each read is attributed to whichever
> template it actually derives from rather than by pre-emptive trimming. Both
> mates are retained, as the junction may reside in either; the mate lacking
> the junction defines the Tn5 cut site and thereby bounds the fragment. Read
> pairs are classified as junction, bounded, donor-only, primer-only,
> backbone, genome-only, or unassignable, and only junction-containing pairs
> are carried forward, with the remainder tabulated as background rather than
> reported as signal. Junction pairs are collapsed into unique molecules on the
> combination of reference, insertion coordinate, strand, and Tn5 cut site, so
> that PCR duplication cannot inflate site frequencies, and insertion offsets
> are measured relative to the protospacer rather than assumed, accommodating
> systems with and without a PAM.

### Preparing a donor

The donor must be GenBank or SnapGene and must carry the end mark; a FASTA is
refused, because it cannot hold one. `annotate_donor_ends.py` is how one gets
there:

```bash
# FASTA -> GenBank, ends lifted from an annotated relative
python3 apps/ecoli_profiling/annotate_donor_ends.py donor.fa \
    --lift-from annotated_relative.gb -o donor.gb

# mark an end on a GenBank already in hand, in place
python3 apps/ecoli_profiling/annotate_donor_ends.py donor.gb --le-end 1708
```

Lifting matches the sequence either side of each marked base and refuses a
context that occurs more than once, because donor plasmids often keep a second
copy of an end -- on one 3,045 bp donor the LE appears twice and the first copy
is a base no read ever ends on. It will not guess the base from an `LE`/`RE`
*span* feature: which edge of an end repeat is transposed depends only on where
base 1 was placed when the map was drawn, so it reports both candidates and
stops.

Two settings are choices rather than properties of the method, so state them
if they differ from the defaults:

- `--molecule-window 0` keeps insertion coordinates exact. The default of 3
  merges insertions within 3 bp that share a Tn5 cut site, which is right
  where a recombinase's core site is ambiguous by design and wrong where
  adjacent integration sites a few bases apart are the measurement. Say which
  you used; with 0, add "insertion coordinates were retained exactly, without
  merging of adjacent positions".
- `--circular-ref` wraps coordinates and fragment lengths at the origin. It
  applies to plasmid targets and not to chromosomal ones, so a paper covering
  both should say which datasets used it.

## Installation

```bash
git clone https://github.com/KelloggLab/seqsuite.git
cd seqsuite
conda env create -f environment.yml
conda activate seqsuite
```

One environment serves every app. It installs the command-line tools
(cutadapt, bwa, samtools, gnuplot, bbmap) and the Python libraries, and
installs this folder as a package so `from core import sequence`
works from any directory. `apps/chipseq/` needs three extra tools — see its
README. `ecoli_profiling` needs only bwa and samtools; cutadapt remains for
`human_profiling` and the legacy shell scripts.

**Upgrading from an older checkout:** the shared modules used to live in
`seqsuite/`, and before that in a package called `tagmentation`. Re-run the
editable install once in each environment you use, so `core` resolves:

```bash
pip install -e . --no-deps
```

Notebooks import `core` directly — `from core import guides`, and so on.
Older notebooks that imported this folder through a `TagmentationAnalysis`
symlink were rewritten; nothing depends on the symlinks or on the folder's name
any more.

## Analysing results in Python

```python
import pandas as pd
from core import sequence, guides, targeting, insertions, motifs, plots

tsv = pd.read_csv("out/sample.molecules.tsv", sep="\t")
genome = sequence.load_genome("genome.fasta")
```

Each function has exactly one home, named for what it does rather than for the
workflow it came from.

Useful functions ([full API reference](docs/API.md)):

| Module | Function | What it does |
|---|---|---|
| `targeting` | `report` | The whole on-target summary for a guide: windows, fitted offset, enrichment |
| | `find_anchors` | Where a guide matches the genome, exact or within N mismatches |
| | `signed_offsets` | Each insertion's offset from the guide, in the guide's own frame |
| | `fitted_mode` | The preferred insertion distance, measured rather than assumed |
| | `window_fraction`, `window_curve` | Fraction of insertions within ±N bp |
| | `fold_enrichment` | On-target density against genome-wide density |
| `insertions` | `percent_within_distance` | % of insertions within ±N bp of a target position |
| | `top_n_insertions_frequencies` | Most frequent insertion positions |
| | `characterize_insertion_from_position` / `_from_spacer` | Relate insertions to the guide and nearby PAMs |
| | `extract_tsd_centered_motifs_5p` | Sequences around each insertion, centered on the target-site duplication |
| | `which`, `between` | Select rows at, or within, a coordinate range |
| `guides` | `map_guide_to_genome` | Find a guide RNA in the genome (either strand) |
| | `extract_spacers`, `find_pam_sites_with_optional_protospacer` | Find PAMs and candidate spacers (IUPAC motifs supported) |
| | `extract_sequence_windows` | Sequence context around a list of positions |
| `sequence` | `reverse_complement`, `load_genome`, `local_align` | The string and FASTA primitives |
| | `at_richness`, `at_sliding_window` | A/T content, whole-sequence or windowed |
| `motifs` | `build_log_odds_pwm`, `score_sequence_pwm` | Build and score position weight matrices |
| | `degenerate_hamming`, `iupac_match` | Count mismatches against an IUPAC motif |
| `plots` | `plot_insertion_profile` | Insertion histogram with the guide position marked |
| | `plot_insertion_histogram`, `plot_integration_profile` | The other two figures |

`targeting` and `predict_insertion` answer the same question in opposite
directions, and which you want depends on the system. `predict_insertion`
*predicts* a site from a spacer using NovoCAST's measured spacing, so it is
specific to that element and to elements that happen to share its geometry;
nothing in the pipeline calls it any more. `targeting` *measures* the spacing
from your data, so it works for an element whose offset you do not know, and
for one with no PAM.

Reading a sequencing run, rather than analysing its output, is
`read_cbcl`, `barcodes` and `read_snapgene`; those three import numpy at most,
so the `python3 -I` scripts in `apps/human_profiling/` can use them.

## Tests

```bash
conda activate seqsuite
python -m unittest discover -s tests -v
```

731 tests, about 30 seconds. They build a synthetic genome and donor plasmid,
plant insertions at known positions along with PCR duplicates and decoy reads,
and check that `ecoli_profiling` recovers every insertion, counts the
duplicates as one molecule each, and rejects the decoys. One fixture is built
with two oligos sharing a 5' handle, the shape that makes primer detection
stop sixty bases early; one is a 5 kb circular plasmid carrying an insertion
over its origin, which is what `--circular-ref` is for; another with its
primer deliberately longer than its
genomic remainder, the geometry
that sends a junction read to the donor contig, and asserts that the run finds
the insertions with donor-side trimming and loses them without it. The synthetic donor
carries a `Cargo` annotation that deliberately points at the wrong place, so a
pipeline that reads annotations instead of the reads fails the test. Discovery
is also asserted against the three real datasets, and those tests skip when the
data is absent. A synthetic Illumina CBCL lane covers `human_profiling` end to
end, and the rest are unit tests for `core/`.

The E. coli end-to-end tests skip cleanly if bwa and samtools are not on PATH.
The UdiTaS mapping tests need `pysam`, which builds its BAM fixtures in memory
rather than running bwa; everything else needs only numpy.
`apps/chipseq/`'s shell steps have no tests, though its plotting module does.
See [tests/README.md](tests/README.md).
