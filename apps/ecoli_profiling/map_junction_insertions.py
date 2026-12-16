#!/usr/bin/env python3
"""Map donor-genome junctions and report insertions per unique molecule.

Four inputs, nothing else required:

    python3 map_junction_insertions.py \\
        --donor donor.gb \\
        --ref   genome.fasta \\
        --guide ACGTACGTACGTACGTACGT \\
        --r1    sample_R1.fastq.gz \\
        --r2    sample_R2.fastq.gz \\
        --outdir out/

No `--donor-seq`, no `--donor-side`, no `--min-overlap`, and no annotation
needed inside the donor file. The old interface asked the user for a
junction-proximal donor sequence and which end of the alignment to call, and
got both wrong in ways that failed silently: cutadapt ran with
`--discard-untrimmed` and an overlap requirement equal to the pasted sequence's
length, so a wrong paste dropped every read, while a primer-shaped paste kept
mispriming products and reported them as insertions.

What happens instead:

1. The donor's junction site is **read from the donor's annotation** -- a
   single-base feature labelled LE_end or RE_end on the transferred base --
   and **checked against the reads** (`junction.py`). The end is a property of
   the construct, not of a sample, and discovery alone could not be trusted
   with it: its modal coordinate is a vote over breakpoints that include ones
   the mismatch-tolerant forward walk pushed past the end, and on a ShCAST
   donor that vote landed on 1708, 1709, 1711 and 1712 across ten samples of
   one plasmid. Since the called end is the trim anchor, every reported
   insertion moved with it -- 3 bp, enough to make two CAST systems look as
   though they preferred different spacings. Discovery still runs on every
   sample as an independent check: unless some read's breakpoint falls exactly
   on the annotated base, the run stops instead of reporting coordinates that
   cannot be reproduced. FASTA donors are refused; they cannot carry the mark.
   Validated on three systems with no per-system settings: NovoCAST donor 2343,
   IF3A donor 1009, IS621 donor 2963 -- each agreeing with that donor's
   annotation. The primer that steps 5 and 6 lean on is
   **audited** at the same time (`primer_audit.py`): detection can return a
   prefix of the real oligo, and when it does, --min-beyond-primer silently
   passes every read instead of discriminating. The audit reports the
   candidate 3' ends rather than letting that fail quietly, and --primer
   overrides it.
2. Donor and genome go into **one** bwa index, so a read is explained by
   whichever it actually came from, and the boundary is decided by comparing the
   two rather than by trimming a sequence the user guessed at. cutadapt is gone.
3. The **donor side of each junction read is cut off before alignment**
   (`trim.py`). This is not the old guesswork: the boundary has already been
   found from the donor index, and only reads that reach the discovered site get
   cut. It is necessary because the aligner explains a read by whichever
   reference covers more of it, which is the donor whenever the donor side is
   the longer one -- that sends a perfectly good junction to the `DONOR` contig
   and out of the results. On a library whose end-specific primer is 80 nt that
   is every junction read; cutting first took IS621 from 7,895 recovered
   junction reads to 33,963. The donor side is synthetic and carries no genomic
   information, so removing it loses nothing.
4. **Both mates are kept.** The junction can be in either, and on IF3A it is
   only ever in R2. The mate that does not carry the junction gives the Tn5 cut
   site, which bounds the fragment.
5. Every pair is **classified** (`molecules.py`), so donor-only and mispriming
   reads are counted and discarded instead of being reported as signal.
6. Junction pairs are **collapsed into unique molecules** on
   `(ref, insertion, strand, Tn5 cut site)`. Profiles and percentages are per
   molecule, not per read, so a PCR-duplicated site cannot inflate them.
7. A **pileup** of the fragments at the busiest site is drawn beside the
   profile (`inspect_molecules.py`), so the shape of a call -- one sharp
   insertion boundary, a smooth spread of Tn5 cut sites behind it -- can be
   checked rather than assumed.
8. On-target metrics come from `core/targeting.py`, which measures the
   insertion offset instead of assuming it, so a CAST and a PAM-less bridge
   recombinase are both handled.

Needs `bwa` and `samtools` on PATH, plus `pysam`.
"""

from __future__ import annotations

import argparse
import dataclasses
import collections
import random
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import pysam

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from apps.ecoli_profiling import junction as J
    from apps.ecoli_profiling import molecules as M
    from apps.ecoli_profiling import trim as T
    from apps.ecoli_profiling import primer_audit as PA
    from apps.ecoli_profiling import mispriming as MP
else:
    from . import junction as J
    from . import molecules as M
    from . import trim as T
    from . import primer_audit as PA
    from . import mispriming as MP

BWA_INDEX_SUFFIXES = (".amb", ".ann", ".bwt", ".pac", ".sa")


def run(cmd, **kw):
    print("[cmd] " + " ".join(map(str, cmd)), file=sys.stderr)
    subprocess.run(cmd, check=True, **kw)


def require_tools(*names):
    missing = [n for n in names if shutil.which(n) is None]
    if missing:
        sys.exit(f"error: not on PATH: {', '.join(missing)}")


# --------------------------------------------------------------------------
# reference
# --------------------------------------------------------------------------

def load_genome(path: Path) -> Dict[str, str]:
    """Every contig of the reference, as a dict. Fine for a bacterial genome."""
    out: Dict[str, List[str]] = {}
    name = None
    with path.open() as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                out[name] = []
            elif name is not None:
                out[name].append(line.strip())
    return {k: "".join(v).upper() for k, v in out.items()}


def build_combined_reference(donor: J.Donor, genome: Dict[str, str],
                             out_fa: Path) -> None:
    """Donor plus genome in one FASTA, the donor doubled when circular.

    Doubling is what lets a junction sitting across the plasmid origin be
    matched with plain arithmetic -- IS621's junction does exactly that, with
    its primer at donor 7 reading down through the origin to 2963.
    """
    if M.DONOR_CONTIG in genome:
        sys.exit(f"error: the reference already has a contig called "
                 f"{M.DONOR_CONTIG!r}; rename it")
    body = donor.seq + donor.seq if donor.circular else donor.seq
    # The reference is deliberately NOT doubled, even when it is circular.
    # Doubling it makes every read map to two identical places, MAPQ falls to
    # zero and the min-mapq filter then throws the whole library away. A
    # fragment crossing the origin is handled in arithmetic instead: the mate
    # still aligns to the longer of its two pieces, and that alignment
    # already contains the Tn5 cut, so measuring distance the short way round
    # the circle finds it.
    with out_fa.open("w") as fh:
        fh.write(f">{M.DONOR_CONTIG}\n")
        for i in range(0, len(body), 70):
            fh.write(body[i:i + 70] + "\n")
        for name, seq in genome.items():
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 70):
                fh.write(seq[i:i + 70] + "\n")


def ensure_index(fa: Path) -> None:
    if all(fa.with_suffix(fa.suffix + ext).exists() for ext in BWA_INDEX_SUFFIXES):
        return
    run(["bwa", "index", str(fa)])


def map_pairs(fa: Path, r1: Path, r2: Path, bam: Path, cores: int) -> None:
    """bwa mem, name-sorted so mates arrive together and nothing is buffered.

    `-Y` keeps soft clips in supplementary records, and soft clips are where a
    donor segment hides. Sorting by name rather than coordinate is what lets
    the whole file stream through classification in constant memory.
    """
    bwa = subprocess.Popen(
        ["bwa", "mem", "-Y", "-t", str(cores), str(fa), str(r1), str(r2)],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    sort = subprocess.Popen(
        ["samtools", "sort", "-n", "-@", str(max(1, cores // 2)),
         "-o", str(bam), "-"],
        stdin=bwa.stdout)
    bwa.stdout.close()
    if sort.wait() != 0 or bwa.wait() != 0:
        sys.exit("error: bwa mem | samtools sort failed")


def as_sequenced(aln) -> Optional[str]:
    """The read as it came off the sequencer, not as bwa stored it.

    bwa reverse-complements a read it maps to the minus strand, so the BAM
    sequence is not what the machine read. Anyone eyeballing these looking for
    a primer at the 5' end needs the original orientation back.

    This is the read the classifier saw, which on R1 may already have had its
    donor side trimmed before alignment -- that is the point, since the
    question these files answer is why the classifier dropped the pair.
    """
    if aln is None or aln.query_sequence is None:
        return None
    seq = aln.query_sequence
    return J.revcomp(seq) if aln.is_reverse else seq


def write_unused_fasta(path: Path, cls: str, records, total: int) -> int:
    """One FASTA per class, both mates of each pair, R1 then R2."""
    n = 0
    with path.open("w") as fh:
        for name, s1, s2 in records:
            for mate, seq in (("1", s1), ("2", s2)):
                if not seq:
                    continue
                fh.write(f">{name}/{mate} class={cls} of={total}\n")
                for i in range(0, len(seq), 70):
                    fh.write(seq[i:i + 70] + "\n")
                n += 1
    return n


def iter_pairs(bam_path: Path):
    """Yield `(name, r1, r2)` from a name-sorted BAM, primary alignments only."""
    bam = pysam.AlignmentFile(str(bam_path), "rb", check_sq=False)
    current = None
    r1 = r2 = None
    for aln in bam.fetch(until_eof=True):
        if aln.is_secondary or aln.is_supplementary:
            continue
        if aln.query_name != current:
            if current is not None:
                yield current, r1, r2
            current, r1, r2 = aln.query_name, None, None
        if aln.is_read2:
            r2 = aln
        else:
            r1 = aln
    if current is not None:
        yield current, r1, r2
    bam.close()


# --------------------------------------------------------------------------
# outputs
# --------------------------------------------------------------------------

READ_HEADER = ["read_id", "class", "ref", "ins0", "ins1", "strand",
               "distal0", "frag_len", "donor_coord", "mate", "mapq"]
#: No `reads` column: a row is one founding molecule, and a read count
#: beside it invites weighting a collapsed table by depth, which is what
#: the assay deliberately de-duplicated. Per-read depth lives in
#: `.reads.tsv`, one row per read, and the collapsed counts in
#: `.sites.tsv`, where "molecules" and "reads" are named side by side.
MOLECULE_HEADER = ["ref", "ins0", "ins1", "strand", "distal0",
                   "frag_len"]
SITE_HEADER = ["ref", "ins0", "ins1", "strand", "molecules", "reads"]
BOUNDED_HEADER = ["read_id", "ref", "strand", "bound_lo", "bound_hi", "distal0", "mapq"]
#: Every pair that yielded no junction. Which columns are filled depends on
#: the class: a donor_only pair has nothing but its name, a primer_only or
#: backbone pair a donor coordinate, a genome_only pair a genomic one.
UNUSED_HEADER = ["read_id", "class", "ref", "pos", "donor_coord", "mate", "mapq"]


def write_tsv(path: Path, header, rows) -> int:
    n = 0
    with path.open("w") as fh:
        fh.write("\t".join(header) + "\n")
        for row in rows:
            fh.write("\t".join("" if v is None else str(v) for v in row) + "\n")
            n += 1
    return n


def _stderr(msg: str) -> None:
    print(msg, file=sys.stderr)


def resolve_annotated_end(disc, which, announce=print):
    """The site to use, taken from the donor's annotation and checked.

    The annotation is the authority: the returned cluster reports the base the
    donor marks. Discovery is only the check -- an unbiased read of where the
    donor stops, which must agree that reads really end on that base, or the
    run stops here. It agreeing on a *nearby* modal coordinate is not enough
    and not required: the mode is a vote that mis-extended breakpoints skew,
    which is how one donor's called end wandered over 1708-1712 across ten
    samples of the same plasmid.
    """
    label, coord = J.annotated_end(disc.donor, which)
    support = J.end_support(disc.clusters, coord)
    if support == 0:
        seen = ", ".join(f"{c.coord} (span {c.lo}-{c.hi}, {c.reads} reads)"
                         for c in disc.clusters[:4]) or "nothing"
        raise ValueError(
            f"donor {disc.donor.name} marks {label} at {coord}, but not one "
            f"read's breakpoint fell on {coord}. Discovery found {seen}. "
            "Either the annotation does not describe this construct, or these "
            "reads are not junctions of this donor.")
    host = max((c for c in disc.clusters if c.members.get(coord)),
               key=lambda c: c.members[coord])
    announce(f"         donor end from annotation: {label} at {coord}, "
             f"{support} reads ending exactly there; discovery's own vote was "
             f"{host.coord} (span {host.lo}-{host.hi})")
    return dataclasses.replace(host, coord=coord)


def resolve_site(clusters, requested: int, tolerance: int,
                 announce=print):
    """The cluster supporting `requested`, reporting `requested` as its end.

    `--site` names the end; it does not merely pick a nearby cluster. A
    cluster's modal coordinate is a vote over breakpoints that include
    mis-extended ones, so it can sit a base or two off the real end. On
    AcCAST plasmid-to-plasmid reads `--site 2968` selected a cluster whose
    mode was 2969, and because the called end is the anchor for every cut,
    all 2,085 junction reads came out 1 bp downstream of where an
    independent BBDuk/BBMap analysis of the same reads put them. Someone
    who names an exact coordinate means that coordinate.

    The cluster is still what carries the supporting counts, so it is kept
    and only its coordinate is replaced. Returns None when no cluster lies
    within `tolerance`, which the caller reports as a fatal error.
    """
    site = next((c for c in clusters
                 if abs(c.coord - requested) <= tolerance), None)
    if site is None or site.coord == requested:
        return site
    announce(f"         --site {requested} overrides the cluster's modal "
             f"coordinate {site.coord} (span {site.lo}-{site.hi})")
    return dataclasses.replace(site, coord=requested)


def main(argv=None):
    ap = argparse.ArgumentParser(
        description=__doc__.split("\n\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--donor", required=True, type=Path,
                    help="donor sequence: SnapGene .dna, GenBank .gb or FASTA. "
                         "Only the sequence is read; annotations are ignored.")
    ap.add_argument("--ref", required=True, type=Path, help="reference genome FASTA")
    ap.add_argument("--r1", required=True, type=Path)
    ap.add_argument("--r2", required=True, type=Path)
    ap.add_argument("--guide", help="guide/bridge RNA sequence, or a file holding it")
    ap.add_argument("--outdir", required=True, type=Path)

    ap.add_argument("--sample", type=int, default=40000,
                    help="read pairs used to discover the junction site (default 40000)")
    ap.add_argument("--site", type=int, default=None,
                    help="give the donor junction coordinate explicitly, "
                         "instead of taking it from the donor's annotation")
    ap.add_argument("--donor-end", default=None, metavar="LABEL",
                    help="which annotated end this library reads out through "
                         "(LE_end or RE_end); needed only when the donor "
                         "marks more than one")
    ap.add_argument("--min-mapq", type=int, default=20)
    ap.add_argument("--min-beyond-primer", type=int, default=10,
                    help="donor bases a read must carry past the primer to count")
    ap.add_argument("--end-tolerance", type=int, default=M.END_TOLERANCE)
    ap.add_argument("--molecule-window", type=int, default=M.MOLECULE_WINDOW,
                    help="insertion coordinates this far apart that share a Tn5 "
                         "cut site are one molecule; 0 keeps them exact "
                         f"(default {M.MOLECULE_WINDOW})")
    ap.add_argument("--min-tail", type=int, default=12,
                    help="non-donor bases needed past a boundary for it to be "
                         "a junction rather than a read running out (default 12)")
    ap.add_argument("--cores", type=int, default=8)
    ap.add_argument("--no-trim-junctions", action="store_true",
                    help="align reads whole instead of cutting the donor side "
                         "off junction reads first. The aligner then reports "
                         "whichever reference explains more of the read, so a "
                         "library whose primer is longer than its genomic "
                         "remainder loses most of its junctions to the donor "
                         "contig. Only for reproducing an older run.")
    ap.add_argument("--unused-seqs", type=int, default=500, metavar="N",
                    help="write up to N read pairs per non-junction class to "
                         "<stem>.unused.<class>.fasta, as a random but "
                         "reproducible sample, for eyeballing why they were "
                         "dropped. 0 writes none; -1 writes all of them "
                         "(tens of MB on a real library).")
    ap.add_argument("--circular-ref", action="store_true",
                    help="treat every contig in --ref as circular, so a "
                         "fragment crossing the origin is measured the short "
                         "way round instead of the long way. Use for a "
                         "plasmid target.")
    ap.add_argument("--primer", action="append", default=[],
                    metavar="LABEL=SEQ",
                    help="use this primer instead of detecting one, e.g. "
                         "--primer R1=CTGAAAAACAACCACCAC. Repeat for R2. "
                         "Checked against the reads before anything runs.")
    ap.add_argument("--no-primer-audit", action="store_true",
                    help="skip the fail-safe checks on the detected primer")
    ap.add_argument("--keep-bam", action="store_true")
    ap.add_argument("--no-plot", action="store_true",
                    help="skip the genomic profile PNG")
    ap.add_argument("--plot-bin", type=int, default=20000,
                    help="bp per bin in the profile plot (default 20000)")
    args = ap.parse_args(argv)

    require_tools("bwa", "samtools")
    args.outdir.mkdir(parents=True, exist_ok=True)
    stem = args.r1.name.split(".")[0]

    guide = args.guide
    if guide and Path(guide).exists():
        guide = Path(guide).read_text().split()[0]

    # ---- 1. discover the junction site -------------------------------------
    print("[1/5] discovering the donor junction site from the reads",
          file=sys.stderr)
    try:
        overrides = PA.parse_primer_overrides(args.primer)
    except ValueError as exc:
        sys.exit(f"error: {exc}")
    try:
        disc = J.discover(args.donor, args.r1, args.r2, sample=args.sample,
                          min_beyond_primer=args.min_beyond_primer,
                          primer_overrides=overrides)
    except ValueError as exc:
        # an unreadable or unannotated donor: a user error, not a crash
        sys.exit(f"error: {exc}")
    for label, seq in overrides.items():
        if label not in disc.reads:
            sys.exit(f"error: --primer {label} given but no {label} reads")
        try:
            support, donor_3p = PA.validate_override(
                label, seq, disc.reads[label], disc.index)
        except ValueError as exc:
            sys.exit(f"error: {exc}")
        where = ("not found in the donor" if donor_3p is None
                 else f"donor 3' end {donor_3p}")
        print(f"         using the {label} primer you supplied: {len(seq)} bp, "
              f"in {support * 100:.1f}% of sampled reads, {where}",
              file=sys.stderr)
    J.print_discovery(disc, show=6)
    if args.site is not None:
        site = resolve_site(disc.clusters, args.site, args.end_tolerance)
        if site is None:
            sys.exit(f"error: no breakpoint cluster near donor {args.site}")
    else:
        try:
            site = resolve_annotated_end(disc, args.donor_end,
                                         announce=_stderr)
        except ValueError as exc:
            sys.exit(f"error: {exc}")
    if site is None:
        sys.exit("error: no junction site could be called; nothing downstream "
                 "would mean anything. The report above shows what was seen.")

    # ---- 1b. fail-safe checks on the primer --------------------------------
    audit_lines: List[str] = []
    audits = []
    if not args.no_primer_audit:
        audits = PA.audit_primers(
            disc.primers, disc.reads, disc.index, site=site.coord,
            donor_len=len(disc.donor), primer_margin=args.end_tolerance,
            artifacts=disc.artifacts, called_reads=site.reads)
        audit_lines = PA.format_audit(audits)
        print("\n         primer checks", file=sys.stderr)
        for line in audit_lines:
            mark = "  !! " if " WARNING: " in line else "     "
            print(f"        {mark}{line}", file=sys.stderr)
        if any(a.warnings for a in audits):
            print("         (pass --primer LABEL=SEQ to supply the oligo "
                  "yourself)", file=sys.stderr)

    # ---- 2. combined reference --------------------------------------------
    print("\n[2/5] building the combined donor+genome reference", file=sys.stderr)
    genome = load_genome(args.ref)
    if not genome:
        sys.exit(f"error: no sequences read from {args.ref}")
    refdir = args.outdir / "reference"
    refdir.mkdir(exist_ok=True)
    circular_refs = ({name: len(seq) for name, seq in genome.items()}
                     if args.circular_ref else {})
    if circular_refs:
        print(f"         treating {len(circular_refs)} reference contig(s) as "
              f"circular: coordinates and fragment lengths wrap at the origin",
              file=sys.stderr)
    combined = refdir / f"{args.donor.stem}__{args.ref.stem}.fa"
    if not combined.exists():
        build_combined_reference(disc.donor, genome, combined)
    ensure_index(combined)

    # ---- 3. trim the donor side off junction reads, then map ---------------
    trims: T.TrimMap = {}
    r1_in, r2_in = args.r1, args.r2
    tmp_fastqs: List[Path] = []
    if not args.no_trim_junctions:
        print("\n[3/5] cutting the donor side off junction reads", file=sys.stderr)
        r1_in = args.outdir / f"{stem}.trimmed_R1.fastq"
        r2_in = args.outdir / f"{stem}.trimmed_R2.fastq"
        tmp_fastqs = [r1_in, r2_in]
        trims, tstats = T.trim_pair_fastqs(
            args.r1, args.r2, r1_in, r2_in, index=disc.index, site=site,
            min_tail=args.min_tail, tolerance=args.end_tolerance)
        print(f"  reads read:        {tstats['reads']:,}\n"
              f"  trimmed in R1:     {tstats['trimmed_R1']:,}\n"
              f"  trimmed in R2:     {tstats['trimmed_R2']:,}\n"
              f"  at the site but keeping <{T.MIN_KEPT} bp of genome: "
              f"{tstats['too_short']:,}", file=sys.stderr)
        print("\n      mapping both mates", file=sys.stderr)
    else:
        print("\n[3/5] mapping both mates (reads whole, --no-trim-junctions)",
              file=sys.stderr)
    bam = args.outdir / f"{stem}.namesorted.bam"
    map_pairs(combined, r1_in, r2_in, bam, args.cores)

    # ---- 4. classify and collapse -----------------------------------------
    print("\n[4/5] classifying pairs and collapsing molecules", file=sys.stderr)
    genome_contigs = frozenset(genome)
    counts: collections.Counter = collections.Counter()
    junction_calls: List[M.PairCall] = []
    read_rows = []
    bounded_rows = []
    unused_rows = []
    priming_hits = []
    # Reservoir sample per class, so the sample is spread over the whole run
    # rather than being whatever came off the first tile of the flowcell.
    # Seeded, so the same input gives the same sample.
    unused_seqs: Dict[str, list] = collections.defaultdict(list)
    seen_per_class: collections.Counter = collections.Counter()
    sampler = random.Random(20261211)
    for name, r1, r2 in iter_pairs(bam):
        call = M.classify_pair(name, r1, r2, index=disc.index,
                               primers=disc.primers, site=site,
                               genome_contigs=genome_contigs,
                               min_mapq=args.min_mapq,
                               tolerance=args.end_tolerance,
                               min_beyond_primer=args.min_beyond_primer,
                               circular_refs=circular_refs,
                               min_tail=args.min_tail,
                               artifact_sites=disc.artifacts,
                               trims=trims)
        counts[call.cls] += 1
        if call.cls == "junction":
            junction_calls.append(call)
            read_rows.append([call.name, call.cls, call.ref, call.ins0,
                              None if call.ins0 is None else call.ins0 + 1,
                              call.strand, call.distal0, call.frag_len,
                              call.donor_coord, call.mate, call.mapq])
        else:
            if call.cls == "bounded":
                bounded_rows.append([call.name, call.ref, call.strand,
                                     call.bound_lo, call.bound_hi,
                                     call.distal0, call.mapq])
            unused_rows.append([
                call.name, call.cls, call.ref,
                call.pos if call.pos is not None else call.bound_lo,
                call.donor_coord, call.mate,
                call.mapq or None])
            if call.cls == "primer_only" and call.ref and call.pos is not None:
                priming_hits.append((call.ref, call.pos, call.strand))
            if args.unused_seqs:
                keep = (call.name, as_sequenced(r1), as_sequenced(r2))
                bucket = unused_seqs[call.cls]
                seen_per_class[call.cls] += 1
                if args.unused_seqs < 0 or len(bucket) < args.unused_seqs:
                    bucket.append(keep)
                else:
                    j = sampler.randrange(seen_per_class[call.cls])
                    if j < args.unused_seqs:
                        bucket[j] = keep

    mol_groups = M.collapse_members(junction_calls,
                                    window=args.molecule_window,
                                    circular_refs=circular_refs)
    mols = [m for m, _reads in mol_groups]
    sites = M.site_counts(mols)
    dup = M.duplication_summary(mols)

    # ---- 5. write ----------------------------------------------------------
    print("\n[5/5] writing output", file=sys.stderr)
    out_mol = args.outdir / f"{stem}.molecules.tsv"
    out_read = args.outdir / f"{stem}.reads.tsv"
    out_site = args.outdir / f"{stem}.sites.tsv"
    out_bound = args.outdir / f"{stem}.bounded.tsv"
    out_unused = args.outdir / f"{stem}.unused.tsv"
    out_qc = args.outdir / f"{stem}.qc.txt"

    write_tsv(out_mol, MOLECULE_HEADER,
              ([m.ref, m.ins0, m.ins0 + 1, m.strand, m.distal0, m.frag_len]
               for m in mols))
    write_tsv(out_read, READ_HEADER, read_rows)
    write_tsv(out_site, SITE_HEADER,
              ([r, p, p + 1, s, nm, nr] for r, p, s, nm, nr in sites))
    write_tsv(out_bound, BOUNDED_HEADER, bounded_rows)
    write_tsv(out_unused, UNUSED_HEADER, unused_rows)
    out_mis = args.outdir / f"{stem}.mispriming.tsv"
    mis_rows = []
    primer_seq = None
    primer_source = ""
    if priming_hits:
        model = disc.primers.get("R1") or disc.primers.get("R2")
        if model is not None:
            primer_seq = model.sequence
            primer_source = f"the {len(primer_seq)} bp primer in use"
        # Judge the sites against the oligo the audit believes in, not the one
        # discovery settled for. An under-called primer is 3' truncated, and
        # the 3' end is the whole basis of this comparison: with PD3's 18 bp
        # call every site scores 2 bp and looks unexplained, while the audited
        # 21 bp finds 12. Only the annotation uses this -- what the pipeline
        # classifies with is untouched.
        for audit in audits:
            if audit.recommended is None or not audit.block:
                continue
            candidate = audit.block[:audit.recommended.length]
            if len(candidate) > len(primer_seq or ""):
                primer_seq = candidate
                primer_source = (f"the {len(candidate)} bp primer the audit "
                                 f"recommends, not the "
                                 f"{len(model.sequence) if model else 0} bp "
                                 f"in use")
        mis_rows = MP.annotate(MP.cluster(priming_hits), genome=genome,
                               primer=primer_seq,
                               total_reads=len(priming_hits))
        write_tsv(out_mis, MP.SITE_HEADER, mis_rows)
    unused_fastas = []
    for cls in sorted(unused_seqs):
        path = args.outdir / f"{stem}.unused.{cls}.fasta"
        kept = write_unused_fasta(path, cls, unused_seqs[cls],
                                  seen_per_class[cls])
        unused_fastas.append(path)
        pairs = len(unused_seqs[cls])
        note = ("" if pairs == seen_per_class[cls]
                else f" sampled from {seen_per_class[cls]:,}")
        print(f"         {cls}: {pairs:,} pairs, {kept:,} reads{note}",
              file=sys.stderr)

    total = sum(counts.values()) or 1
    lines = [f"sample: {stem}",
             f"donor: {args.donor}  ({len(disc.donor)} bp, "
             f"{'circular' if disc.donor.circular else 'linear'})",
             f"reference: {args.ref}  ({len(genome)} contig(s), "
             f"{sum(len(s) for s in genome.values()):,} bp)",
             f"donor junction site used: {site.coord} (span {site.span}, "
             f"{site.reads} supporting reads in the discovery sample, "
             f"mates {dict(site.mates)})",
             "",
             f"read pairs: {total:,}"]
    if audit_lines:
        lines[5:5] = ["primer checks:"] + [f"  {l}" for l in audit_lines] + [""]
    if not args.no_trim_junctions:
        lines.insert(4, f"donor side trimmed before alignment: "
                        f"{tstats['trimmed_R1']:,} R1 + {tstats['trimmed_R2']:,} R2 reads"
                        + (f"; {tstats['too_short']:,} reached the site but kept "
                           f"<{T.MIN_KEPT} bp of genome"
                           if tstats['too_short'] else ""))
    for cls in M.CLASSES:
        lines.append(f"  {cls:<14} {counts[cls]:>10,}  {100 * counts[cls] / total:5.1f}%")
    lines += ["",
              f"unique molecules: {dup['molecules']:,}",
              f"junction reads:   {dup['reads']:,}",
              f"reads per molecule: mean {dup['mean_reads_per_molecule']:.1f}, "
              f"median {dup['median_reads_per_molecule']:.0f}",
              f"duplication rate: {dup['duplication_rate']:.1%}",
              f"distinct insertion sites: {len(sites):,}"]
    if sites:
        lines.append("")
        lines.append("top sites by molecules:")
        for ref, pos, strand, nm, nr in sites[:10]:
            lines.append(f"  {ref}:{pos + 1} {strand}  {nm:>6} molecules  "
                         f"{nr:>8} reads  "
                         f"{100 * nm / max(1, dup['molecules']):5.1f}% of molecules")
    if guide:
        from core import targeting
        entries = [(m.ref, m.ins0, m.strand) for m in mols]
        rep = targeting.report(guide, entries, genome)
        lines += [""] + rep.lines()
    elif counts["junction"]:
        lines += ["", "no --guide given, so on-target metrics were skipped"]

    if mis_rows:
        lines.extend([""] + MP.summarise(mis_rows, primer_seq,
                                         len(priming_hits),
                                         source=primer_source))
    out_qc.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))

    written = [out_mol, out_read, out_site, out_bound, out_unused, out_qc]
    if mis_rows:
        written.append(out_mis)
    written.extend(unused_fastas)

    # Where the primer went when it missed the donor entirely. Deliberately
    # not behind the `mols` check below: a library that yielded no insertions
    # at all is the one whose mispriming plot is worth most, and gating it on
    # a successful run would withhold the diagnostic exactly when it is needed.
    if not args.no_plot and mis_rows:
        out_mis_png = args.outdir / f"{stem}.mispriming.png"
        try:
            summary = MP.plot_sites(
                mis_rows, out_mis_png,
                lengths={k: len(v) for k, v in genome.items()},
                bin_size=max(1000, args.plot_bin // 2),
                primer=primer_seq,
                title=f"{stem} - primer-genome (mispriming) sites")
        except (ValueError, ImportError) as exc:
            print(f"[warn] no mispriming plot: {exc}", file=sys.stderr)
        else:
            print(f"\n{summary}")
            written.append(out_mis_png)

    if not args.no_plot and mols:
        out_png = args.outdir / f"{stem}.profile.png"
        try:
            if __package__ in (None, ""):
                from apps.ecoli_profiling import plot_profile
            else:
                from . import plot_profile
        except ImportError as exc:          # matplotlib is optional
            print(f"\n[warn] no profile plot: {exc}", file=sys.stderr)
        else:
            summary = plot_profile.plot_tsv(
                out_mol, out_png, bin_size=args.plot_bin,
                ref=args.ref, guide=args.guide,
                title=f"{stem} - insertion profile")
            print(f"\nprofile: {summary}")
            written.append(out_png)

        # The insertion profile says where the element went. This one says
        # The profile says where the insertions are; the pileup says whether
        # the busiest one looks like an integration. Drawn at the guide
        # target when there is one, since that is the site being asked about,
        # and at the busiest insertion otherwise.
        out_pile = args.outdir / f"{stem}.pileup.png"
        try:
            if __package__ in (None, ""):
                from apps.ecoli_profiling import inspect_molecules as IM
                from apps.ecoli_profiling import plot_profile as PP
            else:
                from . import inspect_molecules as IM
                from . import plot_profile as PP
        except ImportError as exc:
            print(f"[warn] no pileup plot: {exc}", file=sys.stderr)
        else:
            contig = mols[0].ref
            anchor = PP.guide_anchor(guide, args.ref, contig) if guide else None
            centre = None
            if anchor is not None:
                near = [m for m in mols
                        if m.ref == contig
                        and abs(m.ins0 - anchor.frame_start) <= 500]
                if near:
                    centre = max(near, key=lambda m: m.reads).ins0
            try:
                info = IM.plot_pileup(
                    [g for g in mol_groups if g[0].ref == contig],
                    out_pile, unit="molecules", centre=centre,
                    anchor=anchor, contig=contig)
                note = (f", {info['overflowing']:,} too wide for the window"
                        if info["overflowing"] else "")
                print(f"pileup: {info['drawn']:,} molecules in "
                      f"{contig}:{info['lo']}-{info['hi']}{note}")
                written.append(out_pile)
            except SystemExit as exc:
                print(f"[warn] no pileup plot: {exc}", file=sys.stderr)

    print("\nwrote:")
    for path in written:
        print(f"  {path}")
    if not args.keep_bam:
        bam.unlink(missing_ok=True)
        for path in tmp_fastqs:
            path.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
