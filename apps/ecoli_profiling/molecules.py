"""Classify read pairs, and collapse them into unique molecules.

Every pair falls into exactly one class, and the class is decided by where the
pair's donor/genome boundary sits rather than by which mate it is in:

`junction`    a mate crosses the called donor junction site into the genome.
              This is the only class that yields an exact insertion
              coordinate.
`bounded`     the molecule contains donor *and* genome, but no mate crosses the
              boundary, so the insertion is bracketed rather than pinpointed.
              On IF3A this is the bulk of the real signal -- its primer sits 72
              bp inside the end and its reads are 76 nt, so R1 carries genuine
              donor sequence and still never reaches the genome. Discarding
              these would throw away 96.9% of that dataset's molecules.
`donor_only`  no genomic sequence at all: free donor plasmid. Discarded, and
              its share is the prep's plasmid contamination.
`primer_only` the primer and then genomic sequence, with no donor beyond the
              primer. The primer is synthetic, so such a read is evidence of
              priming, not of a junction. On IF3A this is 68% of reads and was
              what the old pipeline reported as insertions.
`backbone`    a donor/genome boundary somewhere other than the called site: a
              plasmid rearrangement, or an integration already present in the
              strain. Discarded, which is what the old `filter_donor_backbone.sh`
              was reaching for -- but decided from the discovered site rather
              than from a hand-annotated `Cargo` feature.
`genome_only` no donor evidence: untrimmed background.
`unassignable` ambiguous donor placement, unmapped, or below the MAPQ floor.

A **unique molecule** is `(ref, insertion, strand, fragment end)`. The fragment
end is where Tn5 cut, which is placed at random, so pairs agreeing on all four
are PCR duplicates of one founding molecule. That is what makes "how many
molecules" answerable without a UMI, and why every reported profile and
percentage can be per molecule rather than per read.
"""

from __future__ import annotations

import collections
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import pysam

from .junction import (DonorIndex, EndCluster, Placement, PrimerModel,
                       anchor_shift, breakpoints_of, donor_beyond_primer,
                       revcomp)

#: Name the donor gets in the combined reference.
DONOR_CONTIG = "DONOR"

#: How far a read's donor boundary may sit from the called site and still count
#: as that junction. Microhomology and sequencing error smear a boundary by a
#: base or two, and a recombinase's core site is ambiguous by design.
END_TOLERANCE = 8

CLASSES = ("junction", "bounded", "donor_only", "primer_only", "backbone",
           "genome_only", "unassignable")


@dataclass
class PairCall:
    """One read pair's classification, and the coordinates it supports."""
    name: str
    cls: str
    ref: Optional[str] = None
    ins0: Optional[int] = None
    strand: Optional[str] = None
    distal0: Optional[int] = None
    donor_coord: Optional[int] = None
    mate: str = ""
    mapq: int = 0
    bound_lo: Optional[int] = None
    bound_hi: Optional[int] = None
    #: Where a pair sits when it is not a junction. A genome_only pair has a
    #: genomic coordinate worth keeping even though it supports no insertion:
    #: without it the unused-read census is a list of names.
    pos: Optional[int] = None

    @property
    def frag_len(self) -> Optional[int]:
        if self.ins0 is None or self.distal0 is None:
            return None
        return abs(self.distal0 - self.ins0) + 1

    @property
    def molecule(self) -> Optional[Tuple[str, int, str, int]]:
        """The key PCR duplicates share: locus, orientation and Tn5 cut site."""
        if self.cls != "junction" or self.ins0 is None or self.distal0 is None:
            return None
        return (self.ref, self.ins0, self.strand, self.distal0)


# --------------------------------------------------------------------------
# coordinate arithmetic
# --------------------------------------------------------------------------

def query_to_reference(aln: pysam.AlignedSegment, read_index: int,
                       read_len: int) -> Optional[int]:
    """Reference coordinate of a read base, extrapolating through soft clips.

    `read_index` is in the original read's orientation. The boundary we care
    about usually sits inside the soft-clipped region -- the aligner put it
    there precisely because the donor does not match the genome -- so looking
    it up in the alignment is not enough; the nearest aligned base is found and
    the offset added. In BAM orientation query and reference both advance
    together, which is what makes that extrapolation valid.
    """
    if aln is None or aln.is_unmapped:
        return None
    q = (read_len - 1 - read_index) if aln.is_reverse else read_index
    pairs = aln.get_aligned_pairs(matches_only=True)
    if not pairs:
        return None
    best = min(pairs, key=lambda p: abs(p[0] - q))
    return best[1] + (q - best[0])


def _genomic_intervals(alns: Sequence[pysam.AlignedSegment], genome_contigs
                       ) -> List[Tuple[str, int, int]]:
    out = []
    for a in alns:
        if a is None or a.is_unmapped:
            continue
        if a.reference_name not in genome_contigs:
            continue
        out.append((a.reference_name, a.reference_start, a.reference_end - 1))
    return out


def ref_separation(a: int, b: int, ref_len: Optional[int]) -> int:
    """Distance between two reference coordinates, the short way on a circle.

    On a linear contig this is the plain difference. On a circular one --
    a plasmid, or a chromosome where the insertion sits near coordinate 0 --
    going the long way round turns a 150 bp fragment into one the length of
    the replicon, which is what made plasmid targets unusable.
    """
    gap = abs(a - b)
    if ref_len:
        gap = min(gap, ref_len - gap)
    return gap


def distal_coordinate(intervals: Sequence[Tuple[str, int, int]], ref: str,
                      ins0: int, ref_len: Optional[int] = None
                      ) -> Optional[int]:
    """The fragment's far end: the genomic coordinate furthest from `ins0`.

    That is where Tn5 cut, and together with the insertion it identifies the
    founding molecule. `ref_len` makes "furthest" mean furthest around the
    circle, so the far end of a fragment spanning the origin is the real cut
    site rather than whichever end happens to have the larger coordinate.
    """
    far = None
    for name, lo, hi in intervals:
        if name != ref:
            continue
        for c in (lo, hi):
            if far is None or (ref_separation(c, ins0, ref_len)
                               > ref_separation(far, ins0, ref_len)):
                far = c
    return far


# --------------------------------------------------------------------------
# classification
# --------------------------------------------------------------------------

#: A read can only hide a donor segment where the aligner failed to explain it,
#: so a genomic alignment with no soft clip worth speaking of needs no donor
#: search. This is purely a speed guard -- it skips the seed scan for the
#: overwhelming majority of reads, which are plain genomic background. Kept
#: well below `min_anchor` because the aligner often extends a few bases into
#: the donor before giving up, shortening the clip it reports.
MIN_CLIP_TO_SEARCH = 6


def max_soft_clip(aln: pysam.AlignedSegment) -> int:
    if aln is None or aln.is_unmapped or not aln.cigartuples:
        return 0
    ends = (aln.cigartuples[0], aln.cigartuples[-1])
    return max((n for op, n in ends if op in (4, 5)), default=0)


def _worth_searching(aln: pysam.AlignedSegment, genome_contigs: frozenset) -> bool:
    if aln is None or aln.is_unmapped or aln.query_sequence is None:
        return False
    if aln.reference_name == DONOR_CONTIG:
        return True
    if aln.reference_name not in genome_contigs:
        return True
    return max_soft_clip(aln) >= MIN_CLIP_TO_SEARCH


@dataclass
class JunctionHit:
    """A mate that crosses the donor boundary, with the boundary pinned down."""
    mate: str
    aln: pysam.AlignedSegment
    read: str
    placement: Placement
    donor_coord: int
    read_index: int          # first/last genomic base, original orientation
    donor_is_5p: bool


def _junction_hit(label: str, aln: pysam.AlignedSegment, index: DonorIndex,
                  primer: Optional[PrimerModel], site: EndCluster,
                  *, tolerance: int, min_beyond_primer: int,
                  min_anchor: int, genome_contigs: frozenset, min_tail: int
                  ) -> Optional[JunctionHit]:
    if not _worth_searching(aln, genome_contigs):
        return None
    read = aln.query_sequence
    if read is None:
        return None
    if aln.is_reverse:
        read = revcomp(read)
    placement = index.place(read, min_anchor=min_anchor)
    if placement is None or placement.ambiguous:
        return None
    beyond = donor_beyond_primer(read, placement, primer)
    if beyond is not None and beyond < min_beyond_primer:
        return None
    for bp in breakpoints_of(read, placement, label):
        if bp.tail < min_tail:
            continue
        if abs(bp.coord - site.coord) > tolerance:
            continue
        donor_is_5p = placement.read_start == 0 or bp.coord == placement.donor_end
        # The boundary belongs on the called end, not where this read's donor
        # match ran out -- see `anchor_shift`.
        shift = anchor_shift(placement, bp.coord, site.coord, index.n)
        if donor_is_5p:
            read_index = min(max(placement.read_end + shift, 0), len(read))
        else:
            read_index = min(max(placement.read_start + shift - 1, 0),
                             len(read))
        return JunctionHit(label, aln, read, placement, site.coord, read_index,
                           donor_is_5p)
    return None


def _wrap(coord: Optional[int], ref_len: Optional[int]) -> Optional[int]:
    """Bring a coordinate back inside a circular contig's real length.

    Circular references are doubled in the bwa index so a read crossing the
    origin still aligns in one piece; that puts some alignments past the end
    of the true sequence, and this is where they come home.
    """
    if coord is None or not ref_len:
        return coord
    return coord % ref_len


def _priming_site(aln, placement, edge, *, genome_contigs, circular_refs,
                  min_mapq) -> Tuple[Optional[str], Optional[int], Optional[str]]:
    """Where on the genome the oligo annealed, for a primer-genome boundary.

    The same extrapolation the junction path uses: the boundary sits in the
    soft clip, so the coordinate is found from the nearest aligned base. The
    point is that a mispriming read still marks a real genomic position -- the
    site the oligo's 3' end bound -- and without it a third of the census is
    unmappable.
    """
    if (aln is None or aln.is_unmapped
            or aln.reference_name not in genome_contigs
            or aln.mapping_quality < min_mapq):
        return None, None, None
    read_len = len(aln.query_sequence or "")
    if not read_len:
        return None, None, None
    donor_is_5p = (placement.read_start == 0
                   or edge.coord == placement.donor_end)
    read_index = (placement.read_end if donor_is_5p
                  else max(0, placement.read_start - 1))
    pos = query_to_reference(aln, read_index, read_len)
    if pos is None:
        return None, None, None
    ref = aln.reference_name
    pos = _wrap(pos, (circular_refs or {}).get(ref))
    aln_strand = "-" if aln.is_reverse else "+"
    strand = (aln_strand if donor_is_5p
              else ("+" if aln_strand == "-" else "-"))
    return ref, pos, strand


def classify_pair(name: str, r1: Optional[pysam.AlignedSegment],
                  r2: Optional[pysam.AlignedSegment], *,
                  index: DonorIndex, primers: Dict[str, Optional[PrimerModel]],
                  site: Optional[EndCluster], genome_contigs: frozenset,
                  min_mapq: int = 20, tolerance: int = END_TOLERANCE,
                  min_beyond_primer: int = 10, min_anchor: int = 12,
                  min_tail: int = 12,
                  artifact_sites: Sequence[EndCluster] = (),
                  trims: Optional[Dict[Tuple[str, str], object]] = None,
                  circular_refs: Optional[Dict[str, int]] = None
                  ) -> PairCall:
    """Put one read pair in exactly one class, with the coordinates it supports.

    `trims`, when given, maps `(read name, mate)` to the `trim.TrimRecord` for a
    read whose donor side was cut off before alignment. Such a read is already
    known to cross the called site -- that is why it was trimmed -- so its
    junction is read straight off the alignment instead of being searched for
    again in a read that no longer contains any donor.
    """
    mates = [("R1", r1), ("R2", r2)]
    alns = [a for _l, a in mates if a is not None]

    def on_genome(a):
        return (a is not None and not a.is_unmapped
                and a.reference_name in genome_contigs
                and a.mapping_quality >= min_mapq)

    def on_donor(a):
        return (a is not None and not a.is_unmapped
                and a.reference_name == DONOR_CONTIG)

    genomic = [a for _l, a in mates if on_genome(a)]
    donorish = [a for _l, a in mates if on_donor(a)]

    # 0. a mate whose donor side was removed before alignment. The boundary was
    # established from the donor index, so what is left is pure genome and the
    # insertion is the end of it that abutted the donor -- no extrapolation
    # through a soft clip, and no competition with the donor contig.
    if trims:
        for label, aln in mates:
            rec = trims.get((name, label))
            if rec is None or not on_genome(aln):
                continue
            read_len = len(aln.query_sequence or "")
            if read_len == 0:
                continue
            read_index = 0 if rec.donor_is_5p else read_len - 1
            ins0 = query_to_reference(aln, read_index, read_len)
            if ins0 is None:
                continue
            ref = aln.reference_name
            intervals = _genomic_intervals(alns, genome_contigs)
            ref_len = (circular_refs or {}).get(ref)
            ins0 = _wrap(ins0, ref_len)
            distal = _wrap(distal_coordinate(intervals, ref, ins0, ref_len),
                           ref_len)
            aln_strand = "-" if aln.is_reverse else "+"
            strand = (aln_strand if rec.donor_is_5p
                      else ("+" if aln_strand == "-" else "-"))
            return PairCall(name=name, cls="junction", ref=ref, ins0=ins0,
                            strand=strand, distal0=distal,
                            donor_coord=rec.donor_coord, mate=label,
                            mapq=aln.mapping_quality)

    # 1. does either mate actually cross the called site?
    if site is not None:
        for label, aln in mates:
            hit = _junction_hit(label, aln, index, primers.get(label), site,
                                tolerance=tolerance,
                                min_beyond_primer=min_beyond_primer,
                                min_anchor=min_anchor,
                                genome_contigs=genome_contigs,
                                min_tail=min_tail)
            if hit is None or not on_genome(hit.aln):
                continue
            read_len = len(hit.read)
            ins0 = query_to_reference(hit.aln, hit.read_index, read_len)
            if ins0 is None:
                continue
            ref = hit.aln.reference_name
            intervals = _genomic_intervals(alns, genome_contigs)
            ref_len = (circular_refs or {}).get(ref)
            ins0 = _wrap(ins0, ref_len)
            distal = _wrap(distal_coordinate(intervals, ref, ins0, ref_len),
                           ref_len)
            # the element's orientation: a mate reading donor->genome points one
            # way, a mate reading genome->donor the other.
            aln_strand = "-" if hit.aln.is_reverse else "+"
            if hit.donor_is_5p:
                strand = aln_strand
            else:
                strand = "+" if aln_strand == "-" else "-"
            return PairCall(name=name, cls="junction", ref=ref, ins0=ins0,
                            strand=strand, distal0=distal,
                            donor_coord=hit.donor_coord, mate=label,
                            mapq=hit.aln.mapping_quality)

    # 2. a donor/genome boundary somewhere else: backbone or rearrangement
    if site is not None:
        for label, aln in mates:
            if not _worth_searching(aln, genome_contigs):
                continue
            read = aln.query_sequence
            if aln.is_reverse:
                read = revcomp(read)
            placement = index.place(read, min_anchor=min_anchor)
            if placement is None:
                continue
            if placement.ambiguous:
                return PairCall(name=name, cls="unassignable", mate=label)
            beyond = donor_beyond_primer(read, placement, primers.get(label))
            edges = [bp for bp in breakpoints_of(read, placement, label)
                     if bp.tail >= min_tail]
            if beyond is not None and beyond < min_beyond_primer:
                if edges and genomic:
                    pref, ppos, pstrand = _priming_site(
                        aln if on_genome(aln) else genomic[0],
                        placement, edges[0],
                        genome_contigs=genome_contigs,
                        circular_refs=circular_refs, min_mapq=min_mapq)
                    return PairCall(name=name, cls="primer_only", mate=label,
                                    donor_coord=edges[0].coord,
                                    ref=pref, pos=ppos, strand=pstrand)
                continue
            if not edges or not genomic:
                continue
            # A boundary sitting on one of the primer-locked piles discovery
            # found is priming, not a junction, even though the read does carry
            # donor past the primer. Calling it "backbone" would hide that.
            coord = edges[0].coord
            near_artifact = any(abs(coord - a.coord) <= tolerance
                                for a in artifact_sites)
            pref, ppos, pstrand = _priming_site(
                aln if on_genome(aln) else genomic[0], placement, edges[0],
                genome_contigs=genome_contigs, circular_refs=circular_refs,
                min_mapq=min_mapq)
            return PairCall(name=name,
                            cls="primer_only" if near_artifact else "backbone",
                            mate=label, donor_coord=coord,
                            ref=pref, pos=ppos, strand=pstrand)

    # 3. donor and genome in one molecule, boundary not sequenced
    if donorish and genomic:
        g = genomic[0]
        inner = g.reference_start if g.is_reverse else (g.reference_end - 1)
        intervals = _genomic_intervals(alns, genome_contigs)
        bound_len = (circular_refs or {}).get(g.reference_name)
        inner = _wrap(inner, bound_len)
        distal = _wrap(distal_coordinate(intervals, g.reference_name, inner,
                                         bound_len), bound_len)
        lo, hi = (min(inner, distal), max(inner, distal)) if distal is not None else (inner, inner)
        return PairCall(name=name, cls="bounded", ref=g.reference_name,
                        strand="-" if g.is_reverse else "+",
                        distal0=distal, bound_lo=lo, bound_hi=hi,
                        mapq=g.mapping_quality)

    # 4. everything else
    if donorish and not genomic:
        return PairCall(name=name, cls="donor_only")
    if genomic and not donorish:
        return PairCall(name=name, cls="genome_only",
                        ref=genomic[0].reference_name,
                        pos=genomic[0].reference_start,
                        mapq=genomic[0].mapping_quality)
    return PairCall(name=name, cls="unassignable")


# --------------------------------------------------------------------------
# collapsing
# --------------------------------------------------------------------------

@dataclass
class Molecule:
    """One founding molecule, and how many reads were sequenced from it."""
    ref: str
    ins0: int
    strand: str
    distal0: int
    reads: int = 0
    #: Length of the contig when it is circular, else None. Only used to stop
    #: a fragment that crosses the origin being measured the long way round.
    ref_len: Optional[int] = None

    @property
    def frag_len(self) -> int:
        return ref_separation(self.distal0, self.ins0, self.ref_len) + 1


#: Insertion coordinates this far apart, in pairs that share a Tn5 cut site,
#: are taken to be one molecule whose boundary was read a base or two
#: differently. Microhomology between the donor and the flank does this, and a
#: recombinase does it by construction: IS621 joins at a short core, so the
#: same event is legitimately reported 2-3 bp apart. Since the Tn5 cut site is
#: random, agreeing on it *and* landing within a couple of bases is far better
#: explained by one molecule than by two.
MOLECULE_WINDOW = 3


def collapse_members(calls: Iterable[PairCall], *,
                     window: int = MOLECULE_WINDOW,
                     circular_refs: Optional[Dict[str, int]] = None
                     ) -> List[Tuple[Molecule, List[PairCall]]]:
    """Group junction pairs into molecules, keeping each molecule's reads.

    Same rule as `collapse`, which delegates here: reads sharing locus,
    orientation and Tn5 cut site came from one founding molecule. This variant
    hands back the reads that went into each one, which is what a diagnostic
    needs to show the boundary smear instead of just counting it.
    """
    exact: Dict[Tuple[str, int, str, int], List[PairCall]] = \
        collections.defaultdict(list)
    for call in calls:
        key = call.molecule
        if key is not None:
            exact[key].append(call)

    if window <= 0:
        out = [(Molecule(ref=r, ins0=p, strand=s, distal0=d,
                         reads=len(group),
                         ref_len=(circular_refs or {}).get(r)),
                group) for (r, p, s, d), group in exact.items()]
        return sorted(out, key=lambda t: (t[0].ref, t[0].ins0, t[0].strand,
                                          t[0].distal0))

    # group by everything except the insertion coordinate, then merge runs of
    # coordinates that sit within `window` of the group's strongest one.
    by_anchor: Dict[Tuple[str, str, int], Dict[int, List[PairCall]]] = \
        collections.defaultdict(dict)
    for (ref, pos, strand, distal), group in exact.items():
        by_anchor[(ref, strand, distal)][pos] = group

    out: List[Tuple[Molecule, List[PairCall]]] = []
    for (ref, strand, distal), positions in by_anchor.items():
        remaining = dict(positions)
        while remaining:
            centre = max(remaining, key=lambda p: (len(remaining[p]), -p))
            ref_len = (circular_refs or {}).get(ref)
            members = [p for p in remaining
                       if ref_separation(p, centre, ref_len) <= window]
            reads: List[PairCall] = []
            for p in members:
                reads.extend(remaining.pop(p))
            out.append((Molecule(ref=ref, ins0=centre, strand=strand,
                                 distal0=distal, reads=len(reads),
                                 ref_len=ref_len), reads))
    return sorted(out, key=lambda t: (t[0].ref, t[0].ins0, t[0].strand,
                                      t[0].distal0))


def collapse(calls: Iterable[PairCall], *, window: int = MOLECULE_WINDOW,
             circular_refs: Optional[Dict[str, int]] = None
             ) -> List[Molecule]:
    """Group junction pairs into unique molecules.

    Reads sharing locus, orientation and Tn5 cut site came from one founding
    molecule, so this is the de-duplication step the assay needs and the reason
    profiles can be reported per molecule. `window` then merges the boundary
    smear described at `MOLECULE_WINDOW`; pass 0 to keep coordinates exact.
    """
    return [molecule for molecule, _reads in
            collapse_members(calls, window=window,
                             circular_refs=circular_refs)]


def site_counts(molecules: Sequence[Molecule]) -> List[Tuple[str, int, str, int, int]]:
    """`(ref, ins0, strand, molecules, reads)` per insertion site."""
    agg: Dict[Tuple[str, int, str], List[int]] = collections.defaultdict(lambda: [0, 0])
    for m in molecules:
        entry = agg[(m.ref, m.ins0, m.strand)]
        entry[0] += 1
        entry[1] += m.reads
    return sorted(((ref, pos, strand, n_mol, n_reads)
                   for (ref, pos, strand), (n_mol, n_reads) in agg.items()),
                  key=lambda t: (-t[3], -t[4]))


def duplication_summary(molecules: Sequence[Molecule]) -> Dict[str, float]:
    """Reads per molecule, which is the library-complexity number worth quoting."""
    if not molecules:
        return {"molecules": 0, "reads": 0, "mean_reads_per_molecule": 0.0,
                "median_reads_per_molecule": 0.0, "duplication_rate": 0.0}
    reads = sorted(m.reads for m in molecules)
    total = sum(reads)
    return {
        "molecules": len(molecules),
        "reads": total,
        "mean_reads_per_molecule": total / len(molecules),
        "median_reads_per_molecule": float(reads[len(reads) // 2]),
        "duplication_rate": 1.0 - len(molecules) / total if total else 0.0,
    }
