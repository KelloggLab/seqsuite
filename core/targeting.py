"""On-target metrics that do not assume a PAM or a fixed insertion distance.

`predict_insertion.py` answers the same question with two constants measured on
NovoCAST data -- `INSERTION_DISTANCE = 71` above all. That number is a property
of one system, so any metric built on it silently reports nonsense for another.
IS621 has no PAM at all and inserts within the sequence its bridge RNA matches,
so its offset is about zero, not 71.

What every RNA-guided system does have is an **anchor**: the coordinates where
the targeting RNA matches the genome. Everything here is a function of signed
distance from that anchor and nothing else -- no PAM, no expected offset, no
per-system constant. The offset a system prefers is *measured* from the data
rather than supplied, so the same code reports 71 for one system and 0 for
another without being told which it is looking at.

Distances are signed and taken in the guide's own frame: when the anchor lies
on the minus strand the sign is flipped, so the offset distribution has the
same shape wherever the target happens to sit. Without that flip, plus- and
minus-strand targets give mirror-image histograms that cancel when pooled.

Four metrics, in the order they are worth reading:

`offset_histogram`   the distribution itself, which is the real result
`window_fraction`    fraction of molecules within +/-W; the headline is W=500
`fitted_mode`        the offset the system actually prefers, measured with its
                     spread and n, replacing the hard-coded 71
`fold_enrichment`    density near the anchor over genome-wide density, so the
                     percentage means something

`guide_match_count` matters more than it looks: an on-target percentage pooled
over 200 anchors is meaningless, and a short or degenerate target site (IS621's
loop is ~14 nt) will have many genomic matches. Report it before quoting
anything else.
"""

from __future__ import annotations

import collections
from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

#: The window whose fraction is quoted as the headline on-target number. Always
#: computable, which is why it is the headline rather than `fitted_mode`.
HEADLINE_WINDOW = 500

#: Windows reported as a curve, so "near the target" is never a single hidden
#: judgement call.
WINDOW_CURVE = (100, 500, 1000, 5000)

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


# --------------------------------------------------------------------------
# anchors
# --------------------------------------------------------------------------

@dataclass(frozen=True)
class Anchor:
    """Where the targeting RNA matches the genome.

    `start`/`end` are 0-based, half open. `frame_start` is the coordinate the
    offsets are measured from, and `direction` is +1 or -1 so that a positive
    offset means "further along the guide's own direction" on either strand.
    """
    ref: str
    start: int
    end: int
    strand: str
    mismatches: int

    @property
    def direction(self) -> int:
        return 1 if self.strand == "+" else -1

    @property
    def frame_start(self) -> int:
        """The anchor's 3' end in its own frame, which offsets are measured from.

        For a Cas-guided system this is the protospacer end the PAM abuts, so
        offsets come out comparable to distances quoted from the PAM -- without
        needing to know the PAM. For a system like IS621 the insertion happens
        inside the match, giving offsets near zero.
        """
        return self.end - 1 if self.strand == "+" else self.start


def _encode(seq: str) -> np.ndarray:
    return np.frombuffer(seq.encode("ascii", "ignore"), dtype=np.uint8)


def find_anchors(guide: str, genome: Dict[str, str], *, max_mismatches: int = 2,
                 limit: int = 1000) -> List[Anchor]:
    """Every place the guide matches the genome, within `max_mismatches`.

    Exact matches are returned alone when any exist; the mismatch scan only
    runs when there are none, so a clean 20 nt spacer is never diluted by its
    own near misses. `core.guides.map_guide_to_genome` does the exact search
    with a different return shape and no tolerance.
    """
    guide = guide.strip().upper().replace("U", "T")
    if not guide:
        return []

    exact: List[Anchor] = []
    for ref, seq in genome.items():
        for strand, probe in (("+", guide), ("-", revcomp(guide))):
            start = 0
            while True:
                i = seq.find(probe, start)
                if i < 0:
                    break
                exact.append(Anchor(ref, i, i + len(guide), strand, 0))
                start = i + 1
    if exact:
        return exact[:limit]

    hits: List[Anchor] = []
    n = len(guide)
    for ref, seq in genome.items():
        arr = _encode(seq.upper())
        if arr.size < n:
            continue
        for strand, probe in (("+", guide), ("-", revcomp(guide))):
            mism = np.zeros(arr.size - n + 1, dtype=np.int16)
            for k, base in enumerate(probe.encode("ascii")):
                mism += (arr[k:arr.size - n + 1 + k] != base)
            for i in np.flatnonzero(mism <= max_mismatches):
                hits.append(Anchor(ref, int(i), int(i) + n, strand, int(mism[i])))
    hits.sort(key=lambda a: a.mismatches)
    return hits[:limit]


def guide_match_count(anchors: Sequence[Anchor]) -> int:
    return len(anchors)


# --------------------------------------------------------------------------
# offsets
# --------------------------------------------------------------------------

def signed_offset(position: int, anchor: Anchor) -> int:
    """Distance from the anchor to `position`, in the guide's own frame."""
    return (position - anchor.frame_start) * anchor.direction


def signed_offsets(positions: Iterable[Tuple[str, int]], anchor: Anchor
                   ) -> List[int]:
    """Offsets for every position on the anchor's own contig."""
    return [signed_offset(pos, anchor) for ref, pos in positions
            if ref == anchor.ref]


def offset_histogram(offsets: Sequence[int], *, span: int = 2000,
                     bin_size: int = 10) -> List[Tuple[int, int]]:
    """`(bin_start, count)` over +/-`span`, the primary result."""
    counts: collections.Counter = collections.Counter()
    for off in offsets:
        if -span <= off <= span:
            counts[(off // bin_size) * bin_size] += 1
    return sorted(counts.items())


# --------------------------------------------------------------------------
# the metrics
# --------------------------------------------------------------------------

def window_fraction(offsets: Sequence[int], window: int = HEADLINE_WINDOW) -> float:
    """Fraction of entries within +/-`window` of the anchor."""
    if not offsets:
        return 0.0
    return sum(1 for o in offsets if abs(o) <= window) / len(offsets)


def window_curve(offsets: Sequence[int], windows: Sequence[int] = WINDOW_CURVE
                 ) -> List[Tuple[int, float]]:
    """On-target fraction at several windows, reported instead of just one."""
    return [(w, window_fraction(offsets, w)) for w in windows]


@dataclass
class Mode:
    """The offset a system actually prefers, measured rather than assumed."""
    centre: int
    spread: int             # half-width holding `fraction` of nearby entries
    n: int                  # entries inside the mode
    fraction: float         # of all entries
    reliable: bool          # enough entries to quote

    def __str__(self) -> str:
        if not self.reliable:
            return f"{self.centre:+d} bp (only n={self.n}; not reliable)"
        return (f"{self.centre:+d} +/- {self.spread} bp "
                f"(n={self.n}, {self.fraction:.1%})")


def fitted_mode(offsets: Sequence[int], *, bin_size: int = 10,
                span: int = 2000, min_n: int = 50,
                spread_quantile: float = 0.9) -> Optional[Mode]:
    """Find the dominant offset and its width from the data.

    This is what replaces `INSERTION_DISTANCE`. A NovoCAST dataset puts the
    centre near +71 and IS621 near 0, from the same code: the number is read
    off the histogram, not supplied.
    """
    hist = offset_histogram(offsets, span=span, bin_size=bin_size)
    if not hist:
        return None
    centre_bin = max(hist, key=lambda t: t[1])[0]
    centre = centre_bin + bin_size // 2
    near = sorted(abs(o - centre) for o in offsets if abs(o - centre) <= span)
    if not near:
        return None
    spread = int(near[min(len(near) - 1, int(spread_quantile * len(near)))])
    inside = [o for o in offsets if abs(o - centre) <= spread]
    return Mode(centre=centre, spread=spread, n=len(inside),
                fraction=len(inside) / len(offsets),
                reliable=len(inside) >= min_n)


def fold_enrichment(offsets: Sequence[int], genome_length: int, *,
                    window: int = HEADLINE_WINDOW,
                    total: Optional[int] = None) -> Optional[float]:
    """Density within +/-`window` of the anchor over genome-wide density.

    Unit free, so it survives the question "is 4% good?" that an on-target
    percentage on its own cannot answer. `total` defaults to `len(offsets)`;
    pass the whole dataset's count when `offsets` covers one contig only.
    """
    n = total if total is not None else len(offsets)
    if not n or genome_length <= 0:
        return None
    near = sum(1 for o in offsets if abs(o) <= window)
    window_bp = min(2 * window + 1, genome_length)
    return (near / window_bp) / (n / genome_length)


def orientation_bias(entries: Iterable[Tuple[str, int, str]], anchor: Anchor
                     ) -> Dict[str, int]:
    """Insertion orientation relative to the guide, which is free to report."""
    out: collections.Counter = collections.Counter()
    for ref, _pos, strand in entries:
        if ref != anchor.ref:
            continue
        same = (strand == anchor.strand)
        out["same_as_guide" if same else "opposite_to_guide"] += 1
    return dict(out)


# --------------------------------------------------------------------------
# the whole report
# --------------------------------------------------------------------------

@dataclass
class TargetingReport:
    guide: str
    anchors: List[Anchor]
    anchor: Optional[Anchor]
    n: int
    headline: Optional[float]
    curve: List[Tuple[int, float]]
    mode: Optional[Mode]
    enrichment: Optional[float]
    orientation: Dict[str, int]
    note: str = ""

    def lines(self) -> List[str]:
        out = [f"guide {self.guide} ({len(self.guide)} nt): "
               f"{len(self.anchors)} genomic match(es)"]
        if self.note:
            out.append(f"  {self.note}")
        if self.anchor is None or not self.n:
            return out
        a = self.anchor
        out.append(f"  anchor {a.ref}:{a.start + 1}-{a.end} ({a.strand} strand, "
                   f"{a.mismatches} mismatch(es)); offsets measured from "
                   f"{a.frame_start + 1}")
        out.append(f"  on-target within +/-{HEADLINE_WINDOW} bp: "
                   f"{self.headline:.1%} of {self.n}")
        out.append("  window curve: " + ", ".join(
            f"+/-{w}={f:.1%}" for w, f in self.curve))
        out.append(f"  measured offset: {self.mode}" if self.mode
                   else "  measured offset: n/a")
        if self.enrichment is not None:
            out.append(f"  fold enrichment over genome-wide density: "
                       f"{self.enrichment:,.0f}x")
        if self.orientation:
            out.append(f"  orientation: {self.orientation}")
        return out


def report(guide: str, entries: Sequence[Tuple[str, int, str]],
           genome: Dict[str, str], *, max_mismatches: int = 2,
           unique_threshold: int = 5) -> TargetingReport:
    """Build the whole targeting report for a set of insertions.

    `entries` is `(ref, position, strand)` per unique molecule -- molecules,
    not reads, so a PCR-duplicated site cannot inflate the percentage.
    """
    guide = guide.strip().upper().replace("U", "T")
    anchors = find_anchors(guide, genome, max_mismatches=max_mismatches)
    genome_length = sum(len(s) for s in genome.values())

    if not anchors:
        return TargetingReport(guide, [], None, 0, None, [], None, None, {},
                               note="guide not found in the genome; "
                                    "targeting metrics skipped")
    note = ""
    if len(anchors) > unique_threshold:
        note = (f"guide matches {len(anchors)} places; metrics below use the "
                f"best one only and should be read with that in mind")

    anchor = anchors[0]
    offsets = signed_offsets([(r, p) for r, p, _s in entries], anchor)
    if not offsets:
        return TargetingReport(guide, anchors, anchor, 0, None, [], None, None, {},
                               note=note or "no molecules on the anchor's contig")
    return TargetingReport(
        guide=guide, anchors=anchors, anchor=anchor, n=len(offsets),
        headline=window_fraction(offsets, HEADLINE_WINDOW),
        curve=window_curve(offsets),
        mode=fitted_mode(offsets),
        enrichment=fold_enrichment(offsets, genome_length, total=len(entries)),
        orientation=orientation_bias(entries, anchor),
        note=note,
    )
