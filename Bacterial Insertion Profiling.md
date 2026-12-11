Kellogg Lab · map_junction_insertions.py

# Profiling integration across a bacterial genome

You have paired tagmentation FASTQs from a transformed bacterial strain and you want to know where your element integrated across its genome. This is the whole procedure: four inputs, one command, a genome-wide profile and a QC report out. No prior command-line experience assumed.

Validated on three systems with no per-system settings — a synthetic CAST, a natural CAST and a bridge recombinase — all against the same *E. coli* assembly.

1

## Gather four things

Put them all in one folder. That folder is where you'll work.

| What | Looks like | Where it comes from |
| --- | --- | --- |
| **Donor map** | `donor.gb`, `donor.dna` or `donor.fasta` | Your plasmid map. Export straight out of SnapGene — **only the sequence is read**, so the annotations can be missing or wrong and it makes no difference. |
| **Reference genome** | `genome.fasta` | The assembly of the strain you transformed, not a close relative — insertion coordinates are only as good as the assembly. For our *E. coli* work that's `cJP003_assembly.fasta` (one contig, 4.63 Mb). Multi-contig assemblies are fine — every contig is mapped and reported, though the automatic plot draws whichever one carries the most insertions. |
| **Guide sequence** | `guide.txt` | A plain text file holding just the spacer or bridge RNA target, one line, nothing else. Optional — but without it you get no on-target number. |
| **Your reads** | `…_R1_001.fastq.gz` and `…_R2_001.fastq.gz` | Both mates, straight from the sequencer. Leave them gzipped; don't trim them, don't merge them. |

Note

Nothing else is needed and nothing else is asked for. You do **not** supply the junction sequence, which end of the element to look at, or how much overlap to require. Those were the old questions and they were all guesses. The junction is found from your reads.

2

## Set up the software once

You do this a single time per computer. Skip to step 3 forever after.

Open **Terminal** (Mac: ⌘+Space, type "Terminal", Enter). Paste each line and press Enter, waiting for each to finish:

```
conda create -n ecoli_profiling -c conda-forge -c bioconda \
    python=3.11 numpy pysam matplotlib bwa samtools
```

Then, every time you open a new Terminal window, switch the environment on:

```
conda activate ecoli_profiling
```

Your prompt will change to start with `(ecoli_profiling)`. That's how you know it worked. Finally, get the code and install it:

```
git clone https://github.com/KelloggLab/seqsuite.git
cd seqsuite
pip install -e . --no-deps
```

Apple Silicon

On an M1/M2/M3 Mac, if `conda create` fails to find packages, put `CONDA_SUBDIR=osx-arm64` in front of the command. Conda on some of our machines is still pinned to Intel builds.

3

## Look at your reads before you map them

Thirty seconds here saves you from trusting a result that can't be right.

This diagnostic writes nothing and changes nothing. It just tells you whether your reads can physically reach the junction at all:

```
cd seqsuite/apps/ecoli_profiling

python3 junction.py \
    --donor /path/to/donor.gb \
    --r1 /path/to/sample_R1_001.fastq.gz \
    --r2 /path/to/sample_R2_001.fastq.gz
```

The one trick

**Never type a file path.** Type the flag and a space, then drag the file from Finder into the Terminal window and let go. The full path appears, spelled correctly. This works for every `--something` below, and dragging a *folder* after `cd ` moves you into it.

What you want to see: a called site, and a decent number of reads carrying donor sequence *past* the primer. If almost everything is "primer only", your primer sits too deep inside the element for these read lengths and the mapping step will have very little to work with. That is a real result about the library, not a software problem — it's exactly what happened with IF3A, where R1 stops about 18 bp short of the genome and all the signal is carried by R2.

4

## Run it

One command. Replace the five purple paths by dragging files in.

```
python3 map_junction_insertions.py \
    --donor  /path/to/donor.gb \
    --ref    /path/to/genome.fasta \
    --guide  /path/to/guide.txt \
    --r1     /path/to/sample_R1_001.fastq.gz \
    --r2     /path/to/sample_R2_001.fastq.gz \
    --outdir /path/to/results_folder
```

A few minutes on a typical library. It prints what it's doing as it goes, finishes with a one-line profile summary, and lists the files it wrote. If you want a different plot resolution add `--plot-bin 5000`; `--no-plot` skips the figure.

Backslashes

The `\` at the end of each line means "the command continues". Keep them, and make sure nothing follows them — not even a space. If you'd rather, delete every `\` and newline and write the whole thing on one long line.

5

## Read the plot

`sample.profile.png` — the whole chromosome, binned at 20 kb. Double-click it in Finder.

grey bars — **reads**, left axis

blue line — **unique molecules**, right axis

purple dashes — where your guide matches

Reads and molecules are different questions. A read is one sequencing event; PCR makes many of them from a single original molecule. A molecule is one actual integration event in one cell. **Molecules are what your experiment measured; reads are what the sequencer happened to amplify.**

The two axes on this plot are deliberately locked to each other — the right one is the left divided by the library's average reads per molecule. That means the comparison is meaningful:

| What you see | What it means |
| --- | --- |
| Bar and line at the same height | That locus amplified like everything else. Nothing unusual. |
| Bar towers over the line | **Over-amplified.** A tall peak made of few molecules. Impressive in read counts, weak as evidence. |
| Line rises above the bar | **Under-amplified.** Many independent molecules that sequenced poorly. Often more real than a taller neighbour. |

This is not hypothetical. In our IS621 library the 3.06 Mb peak is the tallest bar in the whole figure — and its molecule line sits at less than half the on-target peak's, because it carries 28 reads per molecule against the library average of 16.5. Judged on reads it's the top hit. Judged on molecules it isn't.

### Zooming in on the target

At 20 kb bins the whole chromosome fits on one axis, which is right for spotting off-target hotspots but far too coarse to see the insertion's position relative to the guide. To look closely, redraw from the TSV:

```
python3 plot_profile.py \
    --tsv results_folder/sample.molecules.tsv \
    --ref /path/to/genome.fasta \
    --guide /path/to/guide.txt \
    --unit molecules --zoom 2000 --bin 50 \
    --out zoom.png
```

Add `--contig NAME` to draw a different contig of a multi-contig assembly.

`--zoom 2000` shows ±2 kb around the guide match and `--bin 50` resolves individual sites. `--unit molecules` also splits the two strands apart, which is how you see whether the element inserts in a fixed orientation relative to the guide — the QC file's `orientation` line counts the same thing.

6

## Read the QC report

`sample.qc.txt` — open it in TextEdit, or any text editor.

It's long, but four numbers carry most of the meaning. Here they are in a real NovoCAST run:

unique molecules: **1,129** junction reads: 2,902 reads per molecule: mean 2.6, median 2 duplication rate: **61.1%** distinct insertion sites: 596 guide GATTCTCGACAACGAAAGCA (20 nt): **1 genomic match(es)** on-target within +/-500 bp: **7.6%** of 1129 measured offset: +75 +/- 28 bp (n=78, 6.9%) fold enrichment over genome-wide density: **353x**

| Line | How to think about it |
| --- | --- |
| **unique molecules** | Your real sample size. Every percentage later is out of this number, so a run with 30 molecules can't support fine distinctions no matter how many reads it had. |
| **duplication rate** | How much of the sequencing was spent re-reading the same molecules. High isn't an error — it just means you sequenced deeper than the library's complexity. It does mean read-based numbers will mislead you. |
| **genomic match(es)** | Check this first. If the guide matches many places, a pooled on-target percentage is meaningless, which is why this line is printed above it. |
| **on-target ±500 bp** | The headline specificity. Read it next to **fold enrichment**, which asks how much denser insertions are at the target than they'd be if scattered at random — 353× here, so even at 7.6% the targeting is strongly real. |
| **measured offset** | How far from the guide the element actually inserts, *fitted from your data* rather than assumed from a published constant. Works for elements with no PAM and no known spacing. |

### The other output files

| File | One row per | Use it for |
| --- | --- | --- |
| `*.molecules.tsv` | unique molecule | **Start here.** This is the primary result — open it in Excel or read it in Python. |
| `*.sites.tsv` | insertion site | Ranking loci: molecules and reads side by side per position. |
| `*.reads.tsv` | read pair | Chasing down one specific molecule. |
| `*.bounded.tsv` | bounded molecule | Real molecules containing donor *and* genome where neither mate crossed the boundary, so there's no exact coordinate. Usually small; was 19% of IF3A. |

7

## When it goes wrong

Nearly every failure is one of these.

| Message | Fix |
| --- | --- |
| `conda: command not found` | Conda isn't installed on this machine, or isn't on your path. Install Miniconda, then close and reopen Terminal. |
| `ModuleNotFoundError: pysam` *(or numpy, matplotlib)* | You forgot `conda activate ecoli_profiling` in this window. Check your prompt starts with `(ecoli_profiling)`. |
| `bwa: command not found` | Same cause. If activating doesn't fix it, `conda install -c bioconda bwa samtools`. |
| `No such file or directory` | A path is wrong. Don't retype it — delete it and drag the file in from Finder instead. |
| `ModuleNotFoundError: core` | Run `pip install -e . --no-deps` from the top of the `seqsuite` folder, inside the activated environment. |
| **It ran, but almost no molecules** | Go back to step 3. Either your reads can't reach the junction, or very little of the library actually carries donor past the primer. The QC file's class breakdown tells you which. |
| **No plot appeared** | It warns and carries on if matplotlib is missing — all the TSVs are still valid. Install matplotlib and redraw with `plot_profile.py`. |

Worth knowing

The pipeline distinguishes a read that is *primer then genome* from one carrying genuine donor sequence beyond the primer. Only the second proves the molecule ever contained the donor — a primer is synthetic, so mispriming products can look like perfect insertions. Those are counted as `primer_only` and discarded. On IF3A that pile outnumbered the real site 40 to 1 before filtering, and the old pipeline reported 841 "insertion sites", none of them within 5 bp of a real junction.

**Full documentation:** [apps/ecoli_profiling/README.md](https://github.com/KelloggLab/seqsuite/blob/main/apps/ecoli_profiling/README.md) in the repo covers how junction discovery works, why the interface changed, and the validation across all three systems (synthetic CAST, natural CAST, bridge recombinase — same code, no per-system settings).

Stuck for more than ten minutes? Post the command you ran and the last twenty lines of output in the channel. The error text is almost always enough to sort it out.