"""Trim the donor side off junction-bearing reads before alignment.

Why this exists
---------------

A junction read is donor sequence then genomic sequence. Both go into one bwa
index, and the aligner reports whichever explains more of the read -- which is
the donor whenever the donor-side portion is longer than the genomic one. The
read then lands on the ``DONOR`` contig, ``classify_pair`` asks for a mate on a
genome contig, and a perfectly good junction is discarded.

That is not hypothetical. On the AcCAST libraries the end-specific primer is 80
nt and the genomic remainder is at most 70 bp -- shorter than the primer in
every single read -- so bwa sent 100% of those reads to the donor and the
mapper recovered insertions only from the opposite mate. Measured against the
same data filtered the way the lab's notebook does it, the pipeline was finding
one junction read in five.

The donor side of a junction read carries no genomic information: its sequence
is known, it is the same in every read, and its only job was to prove the
molecule contained the donor. Once a read's boundary has been found in sequence
space -- which needs no aligner, only the donor index -- the donor side can be
cut away and the genomic remainder aligned on its own. Then the alignment is
unambiguous and the insertion coordinate is simply the end of it.

What this module does
---------------------

`trim_pair_fastqs` streams both mates, places each read against the donor, and
cuts the donor side off any read whose boundary sits at the called junction
site with enough genomic sequence beyond it to align. Everything else is passed
through untouched, so reads with no donor, reads that stop short of the site,
and reads whose boundary is somewhere else all reach the aligner exactly as
before.

It returns a record per trimmed read, keyed by `(read name, mate)`, which is
how `classify_pair` knows that an alignment it is looking at is the genomic
half of a junction and which end of it abuts the donor. The map holds one entry
per trimmed read -- the same order of magnitude as the junction reads the run
reports, which are already held in memory to be written out.
"""

from __future__ import annotations

import gzip
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Optional, TextIO, Tuple

from .junction import (DonorIndex, EndCluster, anchor_shift,
                       breakpoints_of)

#: Genomic bases a trimmed read must keep to be worth aligning. bwa mem's
#: default minimum seed length is 19, so a shorter remainder would simply come
#: back unmapped; such a read is left untrimmed and takes its chances with the
#: donor-side alignment, exactly as it did before.
MIN_KEPT = 20


@dataclass
class TrimRecord:
    """What was cut from one read, and which side of what is left is the junction."""
    donor_coord: int
    donor_is_5p: bool   # the donor occupied the read's 5' end; genome follows
    trimmed: int        # donor bases removed
    kept: int           # genomic bases left


TrimMap = Dict[Tuple[str, str], TrimRecord]


def _open_text(path: Path) -> TextIO:
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def _iter_fastq(path: Path):
    """`(name, comment, seq, qual)` per record. The name stops at whitespace."""
    with _open_text(path) as fh:
        while True:
            header = fh.readline()
            if not header:
                return
            seq = fh.readline().rstrip("\n")
            fh.readline()
            qual = fh.readline().rstrip("\n")
            head = header[1:].rstrip("\n")
            name, _, comment = head.partition(" ")
            yield name, comment, seq, qual


def plan_trim(read: str, index: DonorIndex, site: EndCluster, *,
              min_tail: int, tolerance: int, min_anchor: int,
              min_kept: int = MIN_KEPT,
              stats: Optional[Dict[str, int]] = None
              ) -> Optional[Tuple[int, int, TrimRecord]]:
    """Where to cut one read, or None to leave it alone.

    Returns `(start, stop, record)` -- the slice of the read to keep -- when the
    read's donor segment ends at the called site and enough non-donor sequence
    follows to align. The decision is made entirely from the donor index, with
    no alignment, which is the whole point: it is available before mapping.

    `stats`, when given, gets `too_short` bumped for a read that does reach the
    site but keeps too little genome to align, so those are counted rather than
    quietly folded in with the reads that carry no junction at all.
    """
    placement = index.place(read, min_anchor=min_anchor)
    if placement is None or placement.ambiguous:
        return None
    short = False
    for bp in breakpoints_of(read, placement):
        if bp.tail < min_tail:
            continue
        if abs(bp.coord - site.coord) > tolerance:
            continue
        # `breakpoints_of` reports the 3'-facing boundary at donor_end and the
        # 5'-facing one at donor_start, so which coordinate matched tells us
        # which side of the read the donor occupied.
        donor_is_5p = bp.coord == placement.donor_end
        # Cut at the *called* end, not wherever this read's donor match
        # happened to stop -- see `anchor_shift`.
        shift = anchor_shift(placement, bp.coord, site.coord, index.n)
        if donor_is_5p:
            start, stop = placement.read_end + shift, len(read)
        else:
            start, stop = 0, placement.read_start + shift
        start = min(max(start, 0), len(read))
        stop = min(max(stop, start), len(read))
        kept = stop - start
        if kept < min_kept:
            short = True
            continue
        if shift and stats is not None:
            stats["snapped_to_end"] = stats.get("snapped_to_end", 0) + 1
        return start, stop, TrimRecord(donor_coord=site.coord,
                                       donor_is_5p=donor_is_5p,
                                       trimmed=len(read) - kept, kept=kept)
    if short and stats is not None:
        stats["too_short"] += 1
    return None


def trim_pair_fastqs(r1_in: Path, r2_in: Path, r1_out: Path, r2_out: Path, *,
                     index: DonorIndex, site: EndCluster, min_tail: int,
                     tolerance: int, min_anchor: int = 12,
                     min_kept: int = MIN_KEPT) -> Tuple[TrimMap, Dict[str, int]]:
    """Write both mates with the donor side cut off every junction read.

    Returns the trim map and a counter of what happened, so the run can report
    how much of the library was affected rather than trimming silently.
    """
    trims: TrimMap = {}
    stats = {"reads": 0, "trimmed_R1": 0, "trimmed_R2": 0, "too_short": 0,
             "snapped_to_end": 0}
    for label, src, dst in (("R1", r1_in, r1_out), ("R2", r2_in, r2_out)):
        with open(dst, "w") as out:
            for name, comment, seq, qual in _iter_fastq(src):
                stats["reads"] += 1
                plan = None
                if seq:
                    plan = plan_trim(seq, index, site, min_tail=min_tail,
                                     tolerance=tolerance, min_anchor=min_anchor,
                                     min_kept=min_kept, stats=stats)
                if plan is None:
                    out.write(f"@{name}{' ' + comment if comment else ''}\n"
                              f"{seq}\n+\n{qual}\n")
                    continue
                start, stop, rec = plan
                trims[(name, label)] = rec
                stats[f"trimmed_{label}"] += 1
                out.write(f"@{name}{' ' + comment if comment else ''}\n"
                          f"{seq[start:stop]}\n+\n{qual[start:stop]}\n")
    return trims, stats
