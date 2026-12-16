"""Find the transposon ends, and the donor-genome junctions, from the reads.

Nothing here reads an annotation. The donor is taken as bare sequence and the
transposon ends are *discovered*: a junction read switches from donor sequence
to genomic sequence at one position, and projecting that switch onto donor
coordinates piles the reads up on the ends themselves. A `Cargo` feature, or a
hand-pasted end sequence, is only ever a guess at a number the reads state
directly -- and when the guess was wrong the old pipeline failed silently.

Validated against two real datasets with opposite outcomes, both in
`examples/`. Discovery recovers the annotated end of each to the base:

                     primer 3' end   called end   distance   annotated
    NovoCAST FLIT03    donor 2309     donor 2343     34 bp    2212..2343
    IF3A (Tn6677)      donor 1082     donor 1010     72 bp    1010..1084

Four things those datasets taught us, each of which this module has to handle.

**The junction is not always in R1.** IF3A's end-specific primer sits 72 bp
inside the left end and the reads are 76 nt, so R1 runs out of sequence before
reaching the end -- it stops around donor 1028, about 18 bp short. The junction
is carried by R2 instead, which reads inward from the Tn5 cut site and crosses
the end from the genomic side. So both mates are scanned and the donor segment
may sit at either end of a read. NovoCAST's primer is only 34 bp from its end,
within read length, which is why R1 works there and why the old single-read
pipeline appeared to work at all.

**An aligner's soft-clip boundary is not the junction.** bwa extends a genomic
alignment several bases into the primer wherever the bases happen to agree, so
on IF3A the clip boundary wanders between donor 1087 and 1103 for what is one
junction. Boundaries here are found by explicit comparison against the donor.

**Mispriming makes a pile-up too, and it can be the larger one.** On IF3A about
69% of pairs are products of the end primer mispriming on genomic DNA: the
primer's 3' end finds a short match elsewhere in the genome (9 bp at the worst
site), extends, and yields a read that reads primer-then-genome -- exactly what
a junction looks like. Those reads break at the primer's own 3' end, so they
pile up on a donor coordinate just as a real end does, and on IF3A that pile is
13,000 reads against 280 for the real end. What separates them is *distance
from the primer*: a boundary at the primer's 3' end is evidence of priming, not
of a junction. `EndCluster.verdict` applies that test. Overlap spread, which
looks like it should work, does not -- both populations show a wide spread,
because extension walks through coincidental matches on either side.

**Boundaries smear by a base or two.** Where the genomic flank happens to begin
with the same base as the donor does, the match extends past the true boundary;
with one dominant insertion site that microhomology is systematic, so IF3A's
real end is read as 1009 as often as 1010. Breakpoints are therefore clustered
and reported with their span rather than as a single coordinate.
"""

from __future__ import annotations

import collections
import dataclasses
import gzip
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Optional, Sequence, Tuple

#: Seed length for placing a read against the donor. Long enough to be unique
#: in a plasmid-sized sequence, short enough that a 20 bp donor overlap still
#: carries a seed.
SEED = 14

#: Mismatches tolerated while extending a seed. Sequencing error near a
#: junction is common; two keeps a 50 bp extension honest without running the
#: match through a genuine boundary.
MAX_MISMATCH = 2

#: Shortest donor match that counts as an anchor at all.
MIN_ANCHOR = 12

#: Breakpoints within this many bases of each other are one end (microhomology
#: and sequencing error smear a boundary by a base or two).
CLUSTER_WINDOW = 3

#: A boundary this close to the primer's 3' end is attributed to priming rather
#: than to a junction. Both validation datasets put their artifact within 7 bp
#: and their real end at 34 bp or beyond, so the gap is wide; but a primer
#: designed to end right at the transposon tip would fall in here too, which is
#: why such clusters are reported rather than silently dropped.
PRIMER_MARGIN = 12

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


# --------------------------------------------------------------------------
# inputs
# --------------------------------------------------------------------------

#: Feature labels that mark a transposed base. The end is a property of the
#: construct, not of a sample, so it is read from the donor file rather than
#: voted on by the reads: discovery's modal coordinate is a vote over
#: breakpoints that include mis-extended ones, and on one donor it wandered
#: over 1708-1712 across ten samples of the same plasmid, shifting every
#: reported insertion with it. The feature is directional and its arrowhead is
#: the transposed base: which edge of an end repeat is transposed cannot be read
#: off a bare range, since that depends only on where base 1 was placed when the
#: map was drawn, but a strand says it, and draws as an arrow on a plasmid map.
END_FEATURE_LABELS = ("le_end", "re_end")


def _is_end_label(label: str) -> bool:
    return label.strip().lower() in END_FEATURE_LABELS


@dataclass(frozen=True)
class Donor:
    """A donor sequence, its topology, and the ends its annotation marks.

    `ends` maps an end feature's label to the 1-based coordinate of the
    transposed base. See `END_FEATURE_LABELS` for why the annotation is the
    authority and the reads are only a check.
    """
    name: str
    seq: str
    circular: bool
    ends: Dict[str, int] = field(default_factory=dict)

    def __len__(self) -> int:
        return len(self.seq)


def load_donor(path) -> Donor:
    """Read a donor and its end annotation from GenBank or SnapGene `.dna`.

    FASTA is refused: it carries no features, and the transposon end now comes
    from the annotation rather than from the reads.
    """
    path = Path(path)
    suffix = path.suffix.lower()

    if suffix == ".dna":
        from core.read_snapgene import read_dna
        seq, topology, feats = read_dna(str(path))
        ends = {}
        for f in feats:
            name = f.get("name", "")
            if not _is_end_label(name):
                continue
            # directional: the arrowhead is the transferred base
            ends[name.strip()] = (int(f["start"]) if f.get("strand") == "-"
                                  else int(f["end"]))
        return Donor(path.stem, seq.upper(), topology == "circular", ends)

    if suffix in (".gb", ".gbk", ".genbank", ".ape"):
        return _load_genbank(path)

    if suffix in (".fa", ".fasta", ".fna", ".fas", ".seq", ".txt"):
        raise ValueError(
            f"{path} is FASTA, which carries no features. The transposon end "
            "is taken from the donor's annotation, so the donor must be "
            "GenBank (.gb) or SnapGene (.dna) carrying a directional feature "
            "labelled LE_end or RE_end whose arrowhead is on the transferred "
            "base. Convert the "
            "file and annotate the end. --site cannot rescue a FASTA: the "
            "donor is read before the override is consulted.")

    raise ValueError(
        f"unrecognized donor format {path.suffix!r} for {path}; "
        "expected .dna (SnapGene) or .gb/.gbk (GenBank)")


def _arrowhead(loc: str, path: Path, label: str) -> int:
    """The transferred base a directional end feature points at.

    An end feature carries a strand, and its arrowhead is the transferred
    base: for a forward feature that is where the location ends, for a
    complement feature where it begins. Taking the last or first coordinate as
    written -- rather than the highest or lowest -- also does the right thing
    for a feature that wraps the origin as `join(2943..3017,1..12)`.

    The strand is what makes an end repeat's own span sufficient. Which edge is
    transposed cannot be read off a bare range, because that depends only on
    where base 1 was placed when the map was drawn; drawn with a direction, the
    arrowhead says it. A single-base feature means the same on either strand.
    """
    nums = [int(x) for x in re.findall(r"\d+", loc)]
    if not nums:
        raise ValueError(
            f'{path}: feature "{label}" has no coordinates in "{loc}"')
    return nums[0] if "complement" in loc.lower() else nums[-1]


def _load_genbank(path: Path) -> Donor:
    """Parse ORIGIN, the LOCUS topology and any end features, no Biopython."""
    seq_parts: List[str] = []
    circular = False
    in_origin = False
    in_features = False
    ends: Dict[str, int] = {}
    pending: Optional[str] = None
    with path.open() as fh:
        for line in fh:
            if line.startswith("LOCUS"):
                circular = "circular" in line.lower()
            elif line.startswith("FEATURES"):
                in_features = True
            elif line.startswith("ORIGIN"):
                in_origin, in_features = True, False
            elif line.startswith("//"):
                break
            elif in_origin:
                seq_parts.append("".join(line.split()[1:]))
            elif in_features:
                if line.startswith(" " * 21):
                    # a qualifier of the feature whose location is `pending`
                    m = re.search(r'/label="([^"]*)"', line)
                    if m and pending and _is_end_label(m.group(1)):
                        ends[m.group(1).strip()] = _arrowhead(
                            pending, path, m.group(1))
                elif line.startswith("     ") and line[5:6] != " ":
                    parts = line.split(None, 1)
                    pending = parts[1].strip() if len(parts) > 1 else None
    seq = "".join(seq_parts).upper()
    if not seq:
        raise ValueError(f"no ORIGIN sequence found in {path}")
    return Donor(path.stem, seq, circular, ends)


def _load_fasta_first(path: Path) -> Tuple[str, str]:
    name = ""
    parts: List[str] = []
    with path.open() as fh:
        for line in fh:
            if line.startswith(">"):
                if parts:
                    break
                name = line[1:].split()[0] if len(line) > 1 else ""
            else:
                parts.append(line.strip())
    return name, "".join(parts).upper()


def read_fastq(path, limit: Optional[int] = None) -> Iterator[Tuple[str, str, str]]:
    """Yield `(name, sequence, qualities)` from a plain or gzipped FASTQ."""
    path = str(path)
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        n = 0
        while True:
            name = fh.readline()
            if not name:
                return
            seq = fh.readline().strip().upper()
            fh.readline()
            qual = fh.readline().strip()
            yield name[1:].split()[0], seq, qual
            n += 1
            if limit is not None and n >= limit:
                return


# --------------------------------------------------------------------------
# placing a read against the donor
# --------------------------------------------------------------------------

@dataclass(frozen=True)
class Placement:
    """Where a read's donor-matching segment sits, in read and donor coordinates.

    `read_start`/`read_end` bound the matching segment in the read (half open).
    `donor_start`/`donor_end` are the 1-based donor coordinates of the first and
    last matching base in the order the read traverses them, so for a read on
    the donor's minus strand `donor_start > donor_end`.
    """
    strand: str          # '+' if the read matches the donor's plus strand
    read_start: int
    read_end: int
    donor_start: int
    donor_end: int
    alternatives: int = 0   # equally good placements at other donor coordinates

    @property
    def ambiguous(self) -> bool:
        """True when the donor segment fits somewhere else just as well.

        Transposon ends are built from repeated transposase binding sites -- the
        IF3A left end is three TnsB sites whose region is 60% self-similar at a
        20 bp offset -- so a short donor segment can genuinely belong to more
        than one copy. Such a read cannot be given a breakpoint coordinate and
        must be counted and set aside, not assigned to whichever copy happened
        to be indexed first.
        """
        return self.alternatives > 0

    @property
    def length(self) -> int:
        return self.read_end - self.read_start

    @property
    def step(self) -> int:
        """+1 if donor coordinates increase as the read advances, else -1."""
        return 1 if self.strand == "+" else -1


class DonorIndex:
    """Seed index over both strands of the donor, doubled when circular.

    Doubling is what lets a junction sitting across the plasmid origin be found
    with plain string arithmetic; coordinates are folded back on the way out.
    """

    def __init__(self, donor: Donor, seed: int = SEED):
        self.donor = donor
        self.seed = seed
        self.n = len(donor.seq)
        body = donor.seq + donor.seq if donor.circular else donor.seq
        self._plus = body
        self._minus = revcomp(body)
        self._index: Dict[str, List[Tuple[str, int]]] = collections.defaultdict(list)
        for strand, text in (("+", self._plus), ("-", self._minus)):
            for i in range(len(text) - seed + 1):
                self._index[text[i:i + seed]].append((strand, i))

    def _text(self, strand: str) -> str:
        return self._plus if strand == "+" else self._minus

    def coord(self, strand: str, i: int) -> int:
        """1-based donor coordinate of index `i` on `strand`, folded."""
        if strand == "+":
            return i % self.n + 1
        return (len(self._minus) - 1 - i) % self.n + 1

    def place(self, read: str, *, max_mismatch: int = MAX_MISMATCH,
              min_anchor: int = MIN_ANCHOR) -> Optional[Placement]:
        """Longest donor-matching segment in `read`, or None.

        Seeds are tried at every offset, not just near the 5' end: the donor
        segment of a mate that reads *into* the transposon sits at the read's
        3' end.
        """
        best: Optional[Placement] = None
        ties: set = set()
        seen: set = set()
        limit = len(read) - self.seed + 1
        for off in range(max(0, limit)):
            for strand, i in self._index.get(read[off:off + self.seed], ()):
                origin = i - off
                if (strand, origin) in seen:
                    continue
                seen.add((strand, origin))
                text = self._text(strand)
                # walk back toward the read's 5' end
                a, b = off - 1, i - 1
                while a >= 0 and b >= 0 and read[a] == text[b]:
                    a -= 1
                    b -= 1
                start = a + 1
                # walk forward, tolerating a little sequencing error
                p, q = off + self.seed, i + self.seed
                mismatches = 0
                last = off + self.seed - 1
                while p < len(read) and q < len(text):
                    if read[p] != text[q]:
                        mismatches += 1
                        if mismatches > max_mismatch:
                            break
                    else:
                        last = p
                    p += 1
                    q += 1
                length = last - start + 1
                if length < min_anchor:
                    continue
                candidate = Placement(
                    strand=strand,
                    read_start=start,
                    read_end=last + 1,
                    donor_start=self.coord(strand, origin + start),
                    donor_end=self.coord(strand, origin + last),
                )
                key = (strand, candidate.donor_start, candidate.donor_end)
                if best is None or length > best.length:
                    best = candidate
                    ties = {key}
                elif length == best.length:
                    ties.add(key)
        if best is None:
            return None
        return dataclasses.replace(best, alternatives=len(ties) - 1)


# --------------------------------------------------------------------------
# library structure: the constant primer each mate starts with
# --------------------------------------------------------------------------

@dataclass
class PrimerModel:
    """The fixed primer a mate's reads begin with, and where it sits on the donor.

    TnSeq libraries often carry a short stagger before the primer to spread
    signal across the flow cell, so the primer is a constant substring near the
    read start rather than a constant prefix.
    """
    sequence: str
    max_stagger: int
    support: float                              # fraction of sampled reads
    placement: Optional[Placement] = None       # where it sits on the donor

    @property
    def donor_3p(self) -> Optional[int]:
        """Donor coordinate of the primer's 3'-most base, where extension starts."""
        return None if self.placement is None else self.placement.donor_end


#: Fraction of carriers that must agree on the next base for the primer to
#: grow by it. A real oligo is constant by construction, so near-unanimity is
#: the honest bar; 0.9 lets the primer run off the oligo and into whatever
#: template the reads happen to share. On the in vitro psP3 library 98.5% of
#: carriers share the donor from the oligo's end to the element end, because
#: that is what a junction read is -- so at 0.9 the "primer" grew 24 bp past
#: the oligo to the element end itself, leaving no donor beyond it, and every
#: junction read was binned as mispriming for want of evidence.
#:
#: Erring short is cheap: donor beyond the primer is what the junction test
#: wants, and more of it only helps. Erring long destroys the test. At 0.99
#: the five working libraries lose 1-5 bp off a primer that sits 30-70 bp
#: inside the element, which changes none of their calls.
EXTEND_AGREEMENT = 0.99


def detect_primer(reads: Iterable[str], *, min_len: int = 16, max_len: int = 40,
                  max_stagger: int = 10, min_support: float = 0.5
                  ) -> Optional[PrimerModel]:
    """Find the constant primer near the 5' end of a mate's reads.

    Takes the most common `min_len`-mer within the first few bases, then grows
    it while most carriers still agree. Returns None when no such constant
    exists, which is the right answer for a purely genomic mate (the Tn5 side).
    """
    sample = [r for r in reads if len(r) >= max_stagger + min_len]
    if not sample:
        return None

    counts: collections.Counter = collections.Counter()
    for read in sample:
        for off in range(max_stagger + 1):
            counts[read[off:off + min_len]] += 1
    seed = counts.most_common(1)[0][0]
    carriers = [r for r in sample if seed in r[:max_stagger + min_len]]
    support = len(carriers) / len(sample)
    if support < min_support:
        return None

    primer = seed
    while len(primer) < max_len:
        nxt: collections.Counter = collections.Counter()
        for read in carriers:
            at = read.find(primer)
            if at < 0:
                continue
            tail = read[at + len(primer): at + len(primer) + 1]
            if tail:
                nxt[tail] += 1
        if not nxt:
            break
        base, n = nxt.most_common(1)[0]
        if n / len(carriers) < EXTEND_AGREEMENT:
            break
        primer += base

    stagger = max((r.find(primer) for r in carriers if r.find(primer) >= 0), default=0)
    return PrimerModel(sequence=primer, max_stagger=min(stagger, max_stagger),
                       support=support)


def locate_primers(primers: Dict[str, Optional[PrimerModel]],
                   index: DonorIndex) -> None:
    """Fill in each primer's donor placement, in place."""
    for primer in primers.values():
        if primer is not None:
            primer.placement = index.place(primer.sequence, min_anchor=SEED)


# --------------------------------------------------------------------------
# breakpoints
# --------------------------------------------------------------------------

@dataclass
class Breakpoint:
    """One read's donor/non-donor boundary, projected onto the donor."""
    coord: int
    interior: int        # +1 if the transposon body lies above `coord`, else -1
    overlap: int         # bases of donor the read carried
    tail: int            # bases of non-donor beyond the boundary
    mate: str


def breakpoints_of(read: str, placement: Placement, mate: str = "") -> List[Breakpoint]:
    """Boundaries of the donor segment that face non-donor read sequence.

    A segment flanked by read sequence on its 3' side ends the donor at
    `donor_end`; one flanked on its 5' side enters the donor at `donor_start`.
    A read that is donor from end to end yields nothing -- it ran out of
    length, which is not a junction.
    """
    out: List[Breakpoint] = []
    trail = len(read) - placement.read_end
    lead = placement.read_start
    if trail > 0:
        out.append(Breakpoint(placement.donor_end, -placement.step,
                              placement.length, trail, mate))
    if lead > 0:
        out.append(Breakpoint(placement.donor_start, placement.step,
                              placement.length, lead, mate))
    return out


# --------------------------------------------------------------------------
# clustering breakpoints into ends
# --------------------------------------------------------------------------

#: Non-donor bases a read must carry past a boundary for the aligner to be
#: able to place it. bwa's minimum seed is 19, so a shorter tail can never
#: become a junction call however many reads carry it.
MIN_MAPPABLE_TAIL = 20


@dataclass
class EndCluster:
    """A run of nearby breakpoints, taken together as one candidate end."""
    coord: int                      # the modal coordinate
    interior: int
    reads: int
    lo: int
    hi: int
    #: coordinate -> reads whose breakpoint landed exactly there. `lo`/`hi`
    #: only bound the run; a coordinate inside that range need never have been
    #: observed, which matters when the annotated end is checked against it.
    members: collections.Counter = field(default_factory=collections.Counter)
    mates: collections.Counter = field(default_factory=collections.Counter)
    overlaps: collections.Counter = field(default_factory=collections.Counter)
    tails: collections.Counter = field(default_factory=collections.Counter)
    primer_distance: Optional[int] = None
    verdict: str = "end"

    @property
    def callable_reads(self) -> int:
        """Reads here carrying enough non-donor sequence to be placed.

        The count that decides which end the library actually reads out
        through. Raw read count does not: on ShCAST a cluster 1,322 bp from
        the primer drew 14,456 reads whose tails were 13 bp -- adapter and
        low-quality run-off, too short for bwa to seed on -- and outvoted the
        real end 24 bp from the primer, whose reads carry 29 bp and more. The
        run called 54 junctions instead of 32,263.
        """
        return sum(n for tail, n in self.tails.items()
                   if tail >= MIN_MAPPABLE_TAIL)

    @property
    def span(self) -> str:
        return f"{self.lo}" if self.lo == self.hi else f"{self.lo}-{self.hi}"

    @property
    def median_tail(self) -> int:
        if not self.tails:
            return 0
        flat = sorted(self.tails.elements())
        return flat[len(flat) // 2]

    @property
    def overlap_range(self) -> str:
        if not self.overlaps:
            return "-"
        return f"{min(self.overlaps)}-{max(self.overlaps)}"


def donor_beyond_primer(read: str, placement: Placement,
                        primer: Optional[PrimerModel]) -> Optional[int]:
    """Bases of donor the read carries past the primer's 3' end.

    The quantity that decides whether a read is evidence of anything. The
    primer is synthetic: its sequence is in the read whether or not the
    template ever contained the donor, so a read that is primer-then-genome
    proves nothing. Only donor sequence *beyond* the primer can only have come
    from a donor-containing template.

    Returns None when the question does not apply -- no primer for this mate,
    or a donor segment that does not include the primer.
    """
    if primer is None or not primer.sequence:
        return None
    at = read.find(primer.sequence)
    if at < 0:
        return None
    primer_end = at + len(primer.sequence)
    if placement.read_start > at or placement.read_end < at:
        return None       # the donor match is somewhere else in the read
    return placement.read_end - primer_end


def scan_breakpoints(mates: Sequence[Tuple[str, Sequence[str]]], index: DonorIndex,
                     *, min_tail: int = 12, min_anchor: int = MIN_ANCHOR,
                     primers: Optional[Dict[str, Optional[PrimerModel]]] = None,
                     min_beyond_primer: int = 10,
                     stats: Optional[collections.Counter] = None
                     ) -> List[Breakpoint]:
    """Collect every read's donor/non-donor boundary.

    Three things are required of a read before its boundary counts:

    * an unambiguous donor placement (`Placement.ambiguous`);
    * `min_beyond_primer` bases of donor past the primer, so the molecule is
      known to have contained the donor rather than just the primer. On IF3A
      this is what removes the dominant artifact: 24% of its reads are one
      recurrent product carrying 2 bp of donor past the primer, and without
      this filter they outvote the real end 40 to 1. NovoCAST loses little,
      because 87% of its reads carry the donor well past the primer;
    * `min_tail` bases of non-donor sequence beyond the boundary, since a
      boundary with nothing past it is a read running out of length.
    """
    found: List[Breakpoint] = []
    stats = stats if stats is not None else collections.Counter()
    primers = primers or {}
    for label, reads in mates:
        primer = primers.get(label)
        for read in reads:
            stats["reads"] += 1
            placement = index.place(read, min_anchor=min_anchor)
            if placement is None:
                stats["no_donor_match"] += 1
                continue
            if placement.ambiguous:
                stats["ambiguous_placement"] += 1
                continue
            beyond = donor_beyond_primer(read, placement, primer)
            if beyond is not None and beyond < min_beyond_primer:
                stats["primer_only"] += 1
                continue
            edges = breakpoints_of(read, placement, label)
            if not edges:
                stats["donor_to_read_end"] += 1
                continue
            kept = [bp for bp in edges if bp.tail >= min_tail]
            if not kept:
                stats["tail_too_short"] += 1
            found.extend(kept)
    return found


def cluster_breakpoints(breaks: Sequence[Breakpoint], donor_len: int, *,
                        window: int = CLUSTER_WINDOW) -> List[EndCluster]:
    """Merge breakpoints within `window` bases of a peak into one candidate end.

    Seeded on the modal coordinate rather than grown by single linkage. Linkage
    chains: on NovoCAST the breakpoints between the primer at 2309 and the real
    end at 2343 are populated the whole way, so a linkage cluster swallowed
    both into one 52 bp "end" and hid the priming artifact inside the real
    call. Taking the strongest coordinate and claiming only `window` bases
    either side keeps the two separable.
    """
    by_side: Dict[int, List[Breakpoint]] = collections.defaultdict(list)
    for bp in breaks:
        by_side[bp.interior].append(bp)

    clusters: List[EndCluster] = []
    for interior, group in by_side.items():
        at_coord: Dict[int, List[Breakpoint]] = collections.defaultdict(list)
        for bp in group:
            at_coord[bp.coord].append(bp)
        remaining = dict(at_coord)
        while remaining:
            center = max(remaining, key=lambda c: len(remaining[c]))
            members = [c for c in remaining
                       if circular_distance(c, center, donor_len) <= window]
            picked = [bp for c in members for bp in remaining[c]]
            counts = collections.Counter(
                {c: len(remaining[c]) for c in members})
            for c in members:
                del remaining[c]
            clusters.append(EndCluster(
                coord=center,
                interior=interior,
                reads=len(picked),
                lo=min(members), hi=max(members),
                members=counts,
                mates=collections.Counter(b.mate for b in picked),
                overlaps=collections.Counter(b.overlap for b in picked),
                tails=collections.Counter(b.tail for b in picked),
            ))
    clusters.sort(key=lambda c: (-c.callable_reads, -c.reads))
    return clusters


def annotated_end(donor: Donor, which: Optional[str] = None) -> Tuple[str, int]:
    """The transposed base the donor marks, as `(label, coordinate)`.

    Raises when the donor marks no end, or marks several and `which` does not
    choose. A library reads out through one end, but which end that is changes
    between runs, so an unnamed choice is never guessed at.
    """
    if not donor.ends:
        raise ValueError(
            f"donor {donor.name} carries no end annotation: expected a "
            "single-base feature labelled LE_end or RE_end on the transferred "
            "base. Annotate the donor, or pass --site to give the coordinate "
            "on the command line.")
    if which:
        key = next((k for k in donor.ends if k.lower() == which.lower()), None)
        if key is None:
            raise ValueError(
                f"donor {donor.name} marks no end called {which!r}; it marks "
                f"{', '.join(sorted(donor.ends))}")
        return key, donor.ends[key]
    if len(donor.ends) > 1:
        raise ValueError(
            f"donor {donor.name} marks more than one end "
            f"({', '.join(sorted(donor.ends))}); pass --donor-end to say which "
            "one this library reads out through.")
    (key, coord), = donor.ends.items()
    return key, coord


def end_support(clusters: Sequence[EndCluster], coord: int) -> int:
    """Reads whose breakpoint fell exactly on `coord`, over every cluster.

    The agreement test between annotation and discovery. Exact membership, not
    `lo <= coord <= hi`: a coordinate can sit inside a cluster's range without
    a single read ever having ended there.
    """
    return sum(c.members.get(coord, 0) for c in clusters)


def anchor_shift(placement: "Placement", bp_coord: int, site_coord: int,
                 donor_len: int) -> int:
    """Read-index shift that puts a boundary on the *called* transposon end.

    A breakpoint is accepted when it lands within `--end-tolerance` of the
    called end, and the cut was then made where that read's own donor match
    happened to stop. Those are not the same place. `DonorIndex.place`
    tolerates up to `MAX_MISMATCH` mismatches while extending, so when the
    target's sequence at the insertion point resembles the donor's sequence
    just past the end, the match walks straight through the junction and the
    cut lands several bases into the genome -- moving the reported insertion
    by the same amount.

    On AcCAST's plasmid-to-plasmid data the donor reads ...CGTACA|ATAG and
    the target at the insertion point reads ...CGTACA|CTAG: one mismatch,
    then three bases that agree. 472 of 1,662 junction reads were cut 4 bp
    late, which put 28% of them on a spurious peak 4 bp downstream of the
    real one.

    The tolerance is still right for *accepting* a read -- microhomology and
    sequencing error do smear a boundary -- but once accepted, the read is
    an observation of the called end, so the coordinate should be the called
    end. Where donor and target genuinely share bases the boundary is not
    knowable from sequence at all, and snapping at least puts every read's
    ambiguity on the same side.

    Read index and donor coordinate move together on the plus strand and
    oppositely on the minus, so the sign follows `placement.strand`.
    """
    drift = bp_coord - site_coord
    if donor_len:                      # take the short way round the circle
        half = donor_len // 2
        if drift > half:
            drift -= donor_len
        elif drift < -half:
            drift += donor_len
    return -drift if placement.strand == "+" else drift


def circular_distance(a: int, b: int, n: int) -> int:
    """Shortest distance between two donor coordinates on a circle."""
    d = abs(a - b) % n
    return min(d, n - d)


def judge_clusters(clusters: Sequence[EndCluster],
                   primers: Dict[str, Optional[PrimerModel]],
                   donor_len: int, *, primer_margin: int = PRIMER_MARGIN,
                   min_reads: int = 10,
                   max_primer_distance: Optional[int] = None) -> None:
    """Label each cluster `end`, `primer-locked`, `out of reach` or `weak`.

    `primer-locked` is the important one: a boundary at the primer's own 3' end
    is what mispriming on genomic DNA produces, and on IF3A that artifact is
    40x larger than the real end. It is labelled rather than deleted, because a
    primer deliberately designed to stop at the transposon tip would land here
    too and the user needs to see that rather than lose the data silently.

    `out of reach` is the other side of the same coin. A junction read has to
    carry the primer *and* the junction, so an end further from the primer's
    3' end than one read cannot be the end the library reads out through, no
    matter how many breakpoints pile up there. On ShCAST sample 30 a cluster
    1,253 bp away, supported entirely by the tagmentation mate, outranked the
    real end 24 bp away and the run called 7 junctions instead of 9,306.
    Pass `max_primer_distance` -- the longest read in the sample -- to rule
    those out. If it would rule out everything the labels are left alone,
    since an unreachable end beats no end at all.
    """
    anchors = [p.donor_3p for p in primers.values()
               if p is not None and p.donor_3p is not None]
    for cluster in clusters:
        if anchors:
            cluster.primer_distance = min(
                circular_distance(cluster.coord, a, donor_len) for a in anchors)
        if cluster.reads < min_reads:
            cluster.verdict = "weak"
        elif cluster.primer_distance is not None and cluster.primer_distance <= primer_margin:
            cluster.verdict = "primer-locked"
        else:
            cluster.verdict = "end"
    if max_primer_distance is None or not anchors:
        return
    reachable = [c for c in clusters
                 if c.verdict == "end"
                 and (c.primer_distance or 0) <= max_primer_distance]
    if not reachable:
        return
    for cluster in clusters:
        if (cluster.verdict == "end"
                and (cluster.primer_distance or 0) > max_primer_distance):
            cluster.verdict = "out of reach"


def called_ends(clusters: Sequence[EndCluster]) -> List[EndCluster]:
    """The clusters that survive judgement, strongest first."""
    return [c for c in clusters if c.verdict == "end"]


# --------------------------------------------------------------------------
# the whole discovery step
# --------------------------------------------------------------------------

@dataclass
class Consensus:
    """What a pile of reads agree on, base by base, outward from an anchor.

    Reads sharing a transposon end are identical over the donor and diverge at
    the junction, so comparing them to each other -- rather than each one to
    the donor -- locates the end without trusting the donor file's annotation
    or any one read. `agreement[i]` is the fraction of reads carrying the
    consensus base at offset `i` from the anchor.
    """
    consensus: str
    agreement: List[float]
    depth: List[int]
    donor_match: int = 0            # consensus bases explained by the donor
    donor_coord_at_break: Optional[int] = None

    def agreement_break(self, threshold: float = 0.8) -> Optional[int]:
        """First offset where the reads stop agreeing."""
        for i, frac in enumerate(self.agreement):
            if frac < threshold:
                return i
        return None


def consensus_from_anchor(reads: Iterable[str], anchor: str, *,
                          min_depth: int = 20, width: int = 200) -> Optional[Consensus]:
    """Stack reads on `anchor` and report what they agree on downstream of it.

    `anchor` absorbs the library's stagger: reads are aligned on the primer
    rather than on their first base, so offset 0 is the primer's first base in
    every read.
    """
    columns: List[collections.Counter] = [collections.Counter() for _ in range(width)]
    used = 0
    for read in reads:
        at = read.find(anchor)
        if at < 0:
            continue
        used += 1
        tail = read[at:at + width]
        for i, base in enumerate(tail):
            columns[i][base] += 1
    if not used:
        return None

    seq: List[str] = []
    agreement: List[float] = []
    depth: List[int] = []
    for col in columns:
        total = sum(col.values())
        if total < min_depth:
            break
        base, n = col.most_common(1)[0]
        seq.append(base)
        agreement.append(n / total)
        depth.append(total)
    return Consensus(consensus="".join(seq), agreement=agreement, depth=depth)


def locate_consensus_break(cons: Consensus, index: DonorIndex) -> Consensus:
    """Fill in how far the consensus is explained by the donor, and where.

    The consensus runs through the primer and on into the transposon; it stops
    matching the donor at the end. That divergence point is the end, read off
    the pile rather than off any single read.
    """
    best_len = 0
    best_coord = None
    placement = index.place(cons.consensus, min_anchor=index.seed)
    if placement is not None and placement.read_start == 0:
        # walk the donor out from the placement for as long as it agrees
        text = index._text(placement.strand)
        origin = None
        for strand, i in index._index.get(cons.consensus[:index.seed], ()):
            if strand == placement.strand:
                origin = i
                break
        if origin is not None:
            j = origin
            k = 0
            while k < len(cons.consensus) and j < len(text) and cons.consensus[k] == text[j]:
                k += 1
                j += 1
            best_len = k
            best_coord = index.coord(placement.strand, j - 1) if k else None
    return dataclasses.replace(cons, donor_match=best_len,
                               donor_coord_at_break=best_coord)


def repeat_profile(donor: Donor, coord: int, interior: int, *, width: int = 60,
                   max_offset: int = 30) -> List[Tuple[int, float]]:
    """Self-similarity of the sequence just inside an end, by offset.

    Transposon ends are arrays of transposase binding sites, so the sequence
    inside an end repeats. High identity at a small offset is a warning that
    short donor segments there are ambiguous: IF3A's left end scores 60% at
    offset 20 and 57% at 23, the spacings of its three TnsB sites, while
    NovoCAST's end peaks at 33%. Strongest offsets first.
    """
    seq = donor.seq
    n = len(seq)
    if interior > 0:
        region = "".join(seq[(coord - 1 + i) % n] for i in range(width))
    else:
        region = "".join(seq[(coord - 1 - i) % n] for i in range(width))
    out = []
    for off in range(1, max_offset + 1):
        a, b = region[:width - off], region[off:]
        if not a:
            continue
        same = sum(1 for x, y in zip(a, b) if x == y)
        out.append((off, same / len(a)))
    out.sort(key=lambda t: -t[1])
    return out


@dataclass
class Discovery:
    """Everything the reads say about the donor, with nothing written to disk."""
    donor: Donor
    index: DonorIndex
    primers: Dict[str, Optional[PrimerModel]]
    clusters: List[EndCluster]
    stats: collections.Counter
    # the sampled reads, kept so the primer audit can re-derive the constant
    # block without reading the FASTQs a second time
    reads: Dict[str, List[str]] = field(default_factory=dict)

    @property
    def reads_scanned(self) -> int:
        return self.stats["reads"]

    @property
    def ends(self) -> List[EndCluster]:
        return called_ends(self.clusters)

    @property
    def artifacts(self) -> List[EndCluster]:
        return [c for c in self.clusters if c.verdict == "primer-locked"]

    @property
    def primed_end(self) -> Optional[EndCluster]:
        """The end the library's primer reads out through: the strongest call.

        This is the one junction calling uses. On both validation datasets it
        is also the annotated end -- NovoCAST donor 2343, IF3A donor 1010.
        """
        ends = self.ends
        return ends[0] if ends else None


def discover(donor_path, r1_path, r2_path=None, *, sample: int = 40000,
             min_tail: int = 12, primer_margin: int = PRIMER_MARGIN,
             min_reads: int = 10, min_beyond_primer: int = 10,
             primer_overrides: Optional[Dict[str, str]] = None) -> Discovery:
    """Discover the transposon ends implied by a sample of the reads.

    `primer_overrides` maps a mate label to a primer the user supplied, for
    when detection gets it wrong. It is used verbatim in place of detection,
    which is the point: the caller has already checked it against the reads.
    """
    donor = load_donor(donor_path)
    index = DonorIndex(donor)
    overrides = primer_overrides or {}

    mates: List[Tuple[str, List[str]]] = []
    sampled: Dict[str, List[str]] = {}
    primers: Dict[str, Optional[PrimerModel]] = {}
    for label, path in (("R1", r1_path), ("R2", r2_path)):
        if path is None:
            continue
        reads = [s for _n, s, _q in read_fastq(path, limit=sample)]
        mates.append((label, reads))
        sampled[label] = reads
        given = overrides.get(label)
        if given:
            window = 10 + len(given)
            support = (sum(1 for r in reads if given in r[:window])
                       / max(len(reads), 1))
            primers[label] = PrimerModel(sequence=given, max_stagger=10,
                                         support=support)
        else:
            primers[label] = detect_primer(reads)
    locate_primers(primers, index)

    stats: collections.Counter = collections.Counter()
    breaks = scan_breakpoints(mates, index, min_tail=min_tail, primers=primers,
                              min_beyond_primer=min_beyond_primer, stats=stats)
    clusters = cluster_breakpoints(breaks, len(donor))
    longest_read = max((len(r) for reads in sampled.values() for r in reads),
                       default=0)
    judge_clusters(clusters, primers, len(donor),
                   primer_margin=primer_margin, min_reads=min_reads,
                   max_primer_distance=longest_read or None)
    return Discovery(donor=donor, index=index, primers=primers,
                     clusters=clusters, stats=stats, reads=sampled)


# --------------------------------------------------------------------------
# diagnostic CLI
# --------------------------------------------------------------------------

def print_discovery(d: Discovery, *, show: int = 10) -> None:
    print(f"donor    {d.donor.name}  {len(d.donor)} bp  "
          f"{'circular' if d.donor.circular else 'linear'}")
    for label, primer in sorted(d.primers.items()):
        if primer is None:
            print(f"{label}       no constant primer -- consistent with the "
                  f"tagmentation side")
            continue
        where = "not found in the donor"
        if primer.placement is not None:
            p = primer.placement
            where = (f"donor {min(p.donor_start, p.donor_end)}.."
                     f"{max(p.donor_start, p.donor_end)} "
                     f"({'plus' if p.strand == '+' else 'minus'} strand), "
                     f"3' end at {p.donor_end}, extending toward "
                     f"{'higher' if p.step > 0 else 'lower'} coordinates")
        print(f"{label}       primer {primer.sequence} ({len(primer.sequence)} bp, "
              f"stagger 0-{primer.max_stagger}, {primer.support:.0%} of reads)")
        print(f"         {where}")

    print(f"\n{'donor':>9} {'span':>11} {'body':>5} {'reads':>7} "
          f"{'from primer':>11} {'overlap':>9} {'tail':>5}  mates")
    for c in d.clusters[:show]:
        dist = "-" if c.primer_distance is None else f"{c.primer_distance} bp"
        flag = {"end": "", "primer-locked": "  <- priming artifact",
                "weak": "  <- too few reads",
                "out of reach": "  <- too far from the primer to be read"
                }.get(c.verdict, f"  <- {c.verdict}")
        mate_s = ",".join(f"{k}={v}" for k, v in sorted(c.mates.items()))
        print(f"{c.coord:>9} {c.span:>11} {'up' if c.interior > 0 else 'down':>5} "
              f"{c.reads:>7} {dist:>11} {c.overlap_range:>9} "
              f"{c.median_tail:>5}  {mate_s}{flag}")

    ends = d.ends
    print(f"\ncalled ends: {len(ends)}")
    for c in ends[:show]:
        print(f"  donor {c.coord:<6} (span {c.span})  body "
              f"{'above' if c.interior > 0 else 'below':<5}  {c.reads:>6} reads  "
              f"{c.primer_distance} bp from the primer  "
              f"mates {dict(c.mates)}")

    end = d.primed_end
    if end is not None:
        print(f"\ntransposon end used for junction calling: donor {end.coord} "
              f"(body {'above' if end.interior > 0 else 'below'}), "
              f"{end.reads} reads, mates {dict(end.mates)}")
        profile = repeat_profile(d.donor, end.coord, end.interior)
        worst = profile[0]
        note = ("repetitive -- short donor segments here are ambiguous"
                if worst[1] >= 0.5 else "not notably repetitive")
        print(f"  sequence inside this end is {note} "
              f"({worst[1]:.0%} self-identity at offset {worst[0]} bp)")
    else:
        print("\nno end called: nothing to base junction calling on")

    if d.artifacts:
        a = d.artifacts[0]
        print(f"\npriming artifacts: {len(d.artifacts)} cluster(s), "
              f"{sum(c.reads for c in d.artifacts)} reads, largest at donor "
              f"{a.coord} ({a.primer_distance} bp from the primer's 3' end). "
              f"These are not junctions.")

    s = d.stats
    total = s["reads"] or 1
    print(f"\nreads scanned: {s['reads']}")
    for key, label in (("no_donor_match", "no donor match at all"),
                       ("primer_only", "primer but no donor beyond it (no evidence)"),
                       ("ambiguous_placement", "donor segment ambiguous (repeats)"),
                       ("donor_to_read_end", "donor to the read's last base (no junction)"),
                       ("tail_too_short", "boundary found but tail too short")):
        print(f"  {label:<48} {s[key]:>8}  {100 * s[key] / total:5.1f}%")


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(
        description="Report the transposon ends and junction structure the reads imply. "
                    "Reads nothing but sequence from the donor; writes nothing.")
    ap.add_argument("--donor", required=True, help="donor .dna/.gb/.fasta")
    ap.add_argument("--r1", required=True)
    ap.add_argument("--r2")
    ap.add_argument("--sample", type=int, default=40000,
                    help="read pairs to scan (default 40000)")
    ap.add_argument("--min-tail", type=int, default=12,
                    help="non-donor bases required past a boundary (default 12)")
    ap.add_argument("--primer-margin", type=int, default=PRIMER_MARGIN,
                    help="boundaries this close to the primer's 3' end are "
                         "called priming artifacts (default %d)" % PRIMER_MARGIN)
    ap.add_argument("--min-beyond-primer", type=int, default=10,
                    help="donor bases a read must carry past the primer for its "
                         "boundary to count (default 10)")
    ap.add_argument("--show", type=int, default=10)
    args = ap.parse_args(argv)
    d = discover(args.donor, args.r1, args.r2, sample=args.sample,
                 min_tail=args.min_tail, primer_margin=args.primer_margin,
                 min_beyond_primer=args.min_beyond_primer)
    print_discovery(d, show=args.show)


if __name__ == "__main__":
    main()
