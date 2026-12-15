#!/usr/bin/env python3
"""Publication histogram: insertion spacing from the end of the guide.

One question, one figure. The x axis is the distance in base pairs from the
guide's 5' end to the insertion, 0 is that first base, and every bar counts a
single nucleotide. The window is one sided -- 0 to `--window`,
downstream in the guide's own direction -- because that is where a CAST
transposon inserts and a symmetric axis would be half empty.

"Downstream in the guide's own direction" is doing real work. Offsets come
from the anchor's `frame_start` multiplied by its `direction`, so a guide that
matched the minus strand still reads left to right from its own 3' end. Taking
plain genomic coordinates instead would mirror the profile for half the
samples.

    plot_spacing_window.py insertions.tsv --guide guide.txt --ref genome.fasta \\
        --window 100 --out fig2a.pdf

Accepts any of the pipeline's insertion tables -- molecules.tsv, sites.tsv or
reads.tsv -- since all three carry `ref`, `ins0` and `strand`.

Each row of those tables is one de-duplicated molecule: a unique insertion,
strand and Tn5 cut site, with a `reads` column saying how many raw reads
collapsed into it. The default counts one per row -- de-duplicated, immune to
PCR amplification -- which is what a read means here. `--unit reads` instead
sums the `reads` column, giving pre-deduplication depth. The y axis reads
"Reads" either way, so the caption, not the axis, is where the choice has to
be stated; the stdout summary names the unit it used.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Optional

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from apps.ecoli_profiling import plot_profile as P  # noqa: E402

#: Everything at 42 pt or more, Arial, bold. 42 pt is about the largest the
#: 16:3 canvas carries: font sizes are absolute points, so on a 432 pt tall
#: figure they eat the plot. At 42 pt the axes still hold 55% of the height;
#: at 84 pt only 13%, with the y label clipped off the edge. Raise this only
#: together with --scale, which grows the canvas to match. fonttype 42 embeds TrueType so the text stays editable in
#: Illustrator -- matplotlib's default Type 3 is not, and some journals
#: reject it outright.
BASE_FONT_PT = 42

PUBLICATION_RC = {
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.weight": "bold",
    "font.size": BASE_FONT_PT,
    "axes.labelweight": "bold",
    "axes.titleweight": "bold",
    "axes.labelsize": BASE_FONT_PT + 12,
    "axes.titlesize": BASE_FONT_PT + 12,
    "xtick.labelsize": BASE_FONT_PT,
    "ytick.labelsize": BASE_FONT_PT,
    "legend.fontsize": BASE_FONT_PT,
    "axes.linewidth": 3.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "xtick.major.width": 3.0,
    "ytick.major.width": 3.0,
    "xtick.major.size": 6.0,
    "ytick.major.size": 6.0,
    "legend.frameon": False,
    "figure.dpi": 150,
}

#: Width:height = 8:3. Bars stay exactly one bin wide rather than being
#: drawn wider than the nucleotide they count, which would overlap their
#: neighbours and merge adjacent spikes into blocks; the canvas is what
#: gives each base pair its room. Scale with --scale, never by changing the
#: ratio, so a set of figures stays consistent across a paper.
ASPECT = (8.0, 3.0)


def figure_size(scale: float):
    """Figure size in inches, always 8:3."""
    return (ASPECT[0] * scale, ASPECT[1] * scale)

BAR_COLOUR = "#76c05f"

#: Bars carry a black outline. On a wide canvas with 1 bp bars that touch,
#: the outline is what separates one nucleotide from the next -- without it
#: a run of adjacent bars reads as a single filled block. Kept a little
#: thinner than the axis spines so the frame still dominates.
BAR_EDGE_COLOUR = "black"
BAR_EDGE_WIDTH = 2.0

#: Molecules closer than this to the guide, either side, are excluded when
#: estimating the untargeted background. Far enough out that real targeted
#: integration is not counted as background; near enough that a small
#: plasmid still leaves a usable stretch to estimate from.
BACKGROUND_MARGIN = 200

#: Bins are always 1 bp and bars are drawn at exactly that width, so no bar
#: overlaps its neighbour and every nucleotide stays separately readable.
#: Physical bar width comes from the 16:3 canvas instead.
BAR_WIDTH = 1.0

#: The y axis is always "Reads", whichever unit is counted. A row of the
#: input is one de-duplicated molecule, and that is what this lab calls a
#: read, so the default `--unit molecules` is literally reads under that
#: name. `--unit reads` sums the table's `reads` column instead, giving
#: pre-deduplication depth under the same label -- which unit produced a
#: figure is recorded in the stdout summary, not on the axis, so a caption
#: should say which was used.
Y_LABEL = "Reads"

#: Annotation type, as a fraction of the tick label size. Peak labels sit
#: inside the plot, so there is a tension between reading them and keeping
#: them off the bars; --annotate-size overrides this per figure.
ANNOTATION_FONT_SCALE = 1.24

#: Annotated peaks must be at least this far apart, in bp. Adjacent bins of
#: one peak are the same event; labelling +51 and +52 separately claims a
#: structure the data does not have.
#: Minimum spacing between labelled bins. 1 labels the n tallest bins
#: outright, which is what an integration profile wants: counts are per
#: base, adjacent bases are distinct sites, and the two real AcCAST
#: plasmid-to-plasmid sites are 1 bp apart (+47 at 1,073 reads, +46 at
#: 845). A larger value suppresses a labelled bin's near neighbours as
#: shoulders -- useful on a smoothed or broad profile, and available as
#: --annotate-gap, but wrong as a default: at 3 it skipped +46 and
#: labelled +51, 33 reads and 3% of the peak, as the second site.
#: No height rule can tell the two cases apart -- a flank at 60% of a
#: broad hump and a true neighbour at 79% look identical -- so the
#: choice is the caller's rather than a guess made here.
ANNOTATION_MIN_GAP = 1

#: Most the y axis may grow to make room for labels. Past this the bars are
#: too small to read, and a figure whose data is crushed to fit its
#: annotation is worse than one that says the annotation does not fit.
MAX_HEADROOM = 2.2


def label_rows(ax, items, size, renderer):
    """Assign each peak label a row, so no two in a row overlap in x.

    Only the horizontal extent matters here, and the x axis never changes
    while the figure is built -- so this is stable, unlike measuring against
    a y scale that the labels themselves go on to change. Rows are filled
    left to right, greedily.
    """
    widths = {}
    for x, _h in items:
        probe = ax.text(x, 0, f"{int(x):+d}", ha="center", va="bottom",
                        fontsize=size, fontweight="bold", alpha=0)
        bb = probe.get_window_extent(renderer=renderer)
        probe.remove()
        inv = ax.transData.inverted()
        (x0, _y0), (x1, _y1) = inv.transform([(bb.x0, bb.y0),
                                              (bb.x1, bb.y1)])
        widths[x] = (x1 - x0) / 2
    rows, assigned = [], {}
    for x, _h in sorted(items, key=lambda it: it[0]):
        half = widths[x]
        r = 0
        while r < len(rows) and any(x - half < hi and x + half > lo
                                    for lo, hi in rows[r]):
            r += 1
        if r == len(rows):
            rows.append([])
        rows[r].append((x - half, x + half))
        assigned[x] = r
    return assigned, len(rows)


def headroom(top: float, n_rows: int, row_pts: float, axes_h_pts: float,
             base: float = 1.04, cap: float = MAX_HEADROOM,
             span: float = 2.0):
    """`(y_limit, fits)` for `n_rows` of labels above the tallest bar.

    Solved rather than iterated. A label's height in data units depends on
    the y limit, and the limit has to grow to fit the label -- feed one into
    the other and the axis runs away (it reached five times the data range
    before this was replaced). Writing the dependency down once and solving
    gives the answer directly:

        L = base * top + n_rows * row_pts * (span * L / axes_h_pts)

    `span` is how many multiples of the returned limit the axis covers: 2
    for a mirror plot running -L..+L, 1 for a single-sided plot running
    0..L. Getting it wrong does not break the figure, it just reserves
    twice or half the room the labels need.

    `axes_h_pts` is fixed by the figure size, so this terminates. When the
    solution exceeds `cap`, the labels do not fit at this type size and axis
    width: the limit is clamped and `fits` is False, so the caller can say
    so rather than quietly shrinking the data.
    """
    if top <= 0 or axes_h_pts <= 0:
        return max(top, 1.0), True
    used = span * n_rows * row_pts / axes_h_pts
    want = base * top / (1 - used) if used < 1 else float("inf")
    if not np.isfinite(want) or want > cap * top:
        return cap * top, False
    return want, True


def strongest(grid, heights, n: int, min_gap: int = ANNOTATION_MIN_GAP):
    """Indices of the `n` tallest bins, no two within `min_gap` bp.

    Greedy from the tallest down. At the default `min_gap` of 1 this is
    simply the n tallest bins, which is what `--annotate N` says it does.
    A larger gap suppresses a labelled bin's neighbours, so one broad peak
    spanning three bins cannot take all three labels -- see the constant
    for why that is offered rather than assumed.
    """
    chosen = []
    for i in np.argsort(-heights):
        if heights[i] <= 0:
            break
        if all(abs(grid[i] - grid[j]) >= min_gap for j in chosen):
            chosen.append(int(i))
        if len(chosen) == n:
            break
    return chosen


class FixedAnchor:
    """Stands in for a located guide when the coordinate is given directly."""

    def __init__(self, ref: str, pos: int, strand: str = "+"):
        self.ref, self.frame_start, self.strand = ref, pos, strand
        self.start, self.end = pos, pos
        self.direction = 1 if strand == "+" else -1


def background_density(entries, anchor, ref_len: int, *, guide_len: int = 0,
                       from_5p: bool = True,
                       margin: int = BACKGROUND_MARGIN):
    """Untargeted integration per bp, estimated away from the guide.

    On a genome this is almost zero and subtracting changes nothing. On a
    small circular target it is not: an 81 bp window is 2.4% of a 3.4 kb
    plasmid, so untargeted integration lands inside the window at a rate
    that broadens the profile and can supply a third of what is plotted.

    Offsets are wrapped to +/- half the contig, because on a circle
    "upstream of the guide" and "far downstream" are the same place.
    Returns `(per_bp, n_background, span_bp)`, or `(0.0, 0, 0)` when the
    contig is too short to leave anything outside the margin.
    """
    span = ref_len - 2 * margin
    if ref_len <= 0 or span <= 0:
        return 0.0, 0, 0
    shift = (guide_len - 1) if (from_5p and guide_len) else 0
    half = ref_len / 2
    n = 0
    for _ref, pos, _strand, weight in entries:
        off = (pos - anchor.frame_start) * anchor.direction + shift
        off = (off + half) % ref_len - half
        if abs(off) > margin:
            n += weight
    return n / span, n, span


def spacings(entries, anchor, window: int, *, guide_len: int = 0,
             from_5p: bool = True):
    """`(offset, weight)` arrays for insertions 0..window from the guide.

    Offset 0 is the guide's 5' base by default, or its 3' base with
    `from_5p=False`. `Anchor.frame_start` is the 3' end -- "the protospacer
    end the PAM abuts" -- so measuring from the 5' end means stepping back
    the length of the spacer, `guide_len - 1` bases, in the guide's own
    direction. That holds on both strands, because `direction` has already
    put the axis in the guide's frame.

    Anything upstream of the origin, or past the window, is dropped -- and
    counted, so the caller can say how much of the sample the figure leaves
    out rather than quietly showing a fraction.
    """
    shift = (guide_len - 1) if (from_5p and guide_len) else 0
    offs, wts = [], []
    dropped = 0
    for _ref, pos, _strand, weight in entries:
        off = (pos - anchor.frame_start) * anchor.direction + shift
        if 0 <= off <= window:
            offs.append(off)
            wts.append(weight)
        else:
            dropped += weight
    return (np.array(offs, dtype=int), np.array(wts, dtype=float), dropped)


def resolve_anchor(rows, *, guide=None, ref=None, guide_pos=None,
                   contig=None, guide_len=None, from_5p=True):
    """`(contig, anchor, guide_len)` for a loaded insertion table.

    Shared by the single-sample figure and the two-sample comparison so the
    two cannot drift apart on how a guide is located or how its length is
    worked out -- which matters, because the 5' origin is derived from that
    length and a disagreement would silently shift one panel.
    """
    chosen = contig or P.pick_contig(rows, None)
    if guide_pos is not None:
        anchor = FixedAnchor(chosen, guide_pos)
    else:
        anchor = P.guide_anchor(guide, ref, chosen)
    if anchor is None:
        sys.exit("error: need the guide's position -- pass --guide with --ref, "
                 "or --guide-pos if you already know the coordinate")
    glen = (guide_len if guide_len is not None
            else abs(getattr(anchor, "end", 0) - getattr(anchor, "start", 0)))
    if from_5p and not glen:
        sys.exit("error: measuring from the guide's 5' end needs its length -- "
                 "pass --guide with --ref, or --guide-len with --guide-pos, "
                 "or use --from-3p")
    return chosen, anchor, glen


def plot_spacing(tsv: Path, out: Path, *, guide=None, ref=None,
                 guide_pos: Optional[int] = None, window: int = 100,
                 unit: str = "molecules", contig: Optional[str] = None,
                 scale: float = 2.0, title: Optional[str] = None,
                 colour: str = BAR_COLOUR,
                 edge_colour: str = BAR_EDGE_COLOUR,
                 edge_width: float = BAR_EDGE_WIDTH, also_png: bool = True,
                 ylabel: Optional[str] = None, xlabel: Optional[str] = None,
                 from_5p: bool = True,
                 bar_width: float = BAR_WIDTH,
                 guide_len: Optional[int] = None,
                 subtract_background: bool = False,
                 background_margin: int = BACKGROUND_MARGIN,
                 annotate: int = 0,
                 annotate_gap: int = ANNOTATION_MIN_GAP,
                 annotate_scale: float = ANNOTATION_FONT_SCALE) -> dict:
    rows = P.load_rows(tsv)
    chosen, anchor, glen = resolve_anchor(
        rows, guide=guide, ref=ref, guide_pos=guide_pos, contig=contig,
        guide_len=guide_len, from_5p=from_5p)
    entries = [e for e in P.weights(rows, unit) if e[0] == chosen]
    offs, wts, dropped = spacings(entries, anchor, window, guide_len=glen,
                                  from_5p=from_5p)

    # One bar per nucleotide: edges at every integer from 0 to window, so bar
    # i covers exactly [i, i+1) and no two nucleotides share a bar.
    edges = np.arange(0, window + 2) - 0.5
    hist, _ = np.histogram(offs, bins=edges, weights=wts)
    centres = np.arange(0, window + 1)

    raw_hist = hist.copy()
    bg_per_bp = bg_n = bg_span = 0.0
    clipped = 0.0
    if subtract_background:
        lengths = P.genome_lengths(ref) if ref is not None else {}
        ref_len = lengths.get(chosen, 0)
        if not ref_len:
            sys.exit("error: background subtraction needs the contig length "
                     "-- pass --ref with the reference FASTA")
        bg_per_bp, bg_n, bg_span = background_density(
            entries, anchor, ref_len, guide_len=glen, from_5p=from_5p,
            margin=background_margin)
        # One bin is 1 bp, so the expected background per bin is the density
        # itself. Negative bars are clipped to zero and the clipped mass is
        # reported, rather than silently flattering the subtraction.
        hist = raw_hist - bg_per_bp
        clipped = float(-hist[hist < 0].sum())
        hist = np.clip(hist, 0, None)

    with plt.rc_context(PUBLICATION_RC):
        fig, ax = plt.subplots(figsize=figure_size(scale))
        ax.bar(centres, hist, width=bar_width, color=colour,
               edgecolor=edge_colour, linewidth=edge_width, align="center")
        ax.set_xlim(-0.5, window + 0.5)
        top = float(hist.max()) if hist.size else 0.0
        ax.set_ylim(0, (top * 1.12) or 1)
        marked = []
        annotation_fits = True
        annotation_rows = 0
        label_boxes = []
        if annotate and top > 0:
            size = PUBLICATION_RC["xtick.labelsize"] * annotate_scale
            offset = top * 0.04 * max(annotate_scale, 1.0)
            picked = strongest(centres, hist, annotate, annotate_gap)
            marked = [(int(centres[i]), float(hist[i])) for i in picked]
            # Measuring text needs a renderer, which needs a draw.
            fig.canvas.draw()
            renderer = fig.canvas.get_renderer()
            rows, annotation_rows = label_rows(ax, marked, size, renderer)
            row_pts = size * 1.18
            bbox = ax.get_position()
            axes_h_pts = fig.get_size_inches()[1] * 72 * bbox.height
            # span=1: the bars run 0..limit, not -limit..+limit as in the
            # mirror, so one row of labels costs half what it costs there.
            limit, annotation_fits = headroom(
                top, annotation_rows, row_pts, axes_h_pts, span=1.0)
            ax.set_ylim(0, limit)
            # Labels go on a common baseline per row, so a row really is one
            # line and label_rows' horizontal test is sufficient. The offset
            # is converted once against the final limit, so nothing feeds
            # back into the limit that produced it.
            per_pt = limit / axes_h_pts
            for x, _h in marked:
                ax.text(x, top + offset + rows[x] * row_pts * per_pt,
                        f"{int(x):+d}", ha="center", va="bottom",
                        color=colour, fontweight="bold", fontsize=size)
            # Measure what was actually drawn, so a test can assert the boxes
            # do not intersect rather than trusting the arithmetic.
            fig.canvas.draw()
            inv = ax.transData.inverted()
            for t in ax.texts:
                if not t.get_text().startswith(("+", "-")):
                    continue
                bb = t.get_window_extent(renderer=fig.canvas.get_renderer())
                (bx0, by0), (bx1, by1) = inv.transform(
                    [(bb.x0, bb.y0), (bb.x1, bb.y1)])
                label_boxes.append((bx0, by0, bx1, by1))
        axis_ylim = tuple(ax.get_ylim())
        ax.set_xlabel(xlabel or "Distance (bp)")
        y_text = ylabel or Y_LABEL
        ax.set_ylabel(y_text)
        if title:
            ax.set_title(title)
        for spine in ("left", "bottom"):
            ax.spines[spine].set_linewidth(PUBLICATION_RC["axes.linewidth"])
        for lab in ax.get_xticklabels() + ax.get_yticklabels():
            lab.set_fontweight("bold")
        # tight_layout keeps the labels inside the canvas; bbox_inches="tight"
        # is deliberately NOT used, because cropping to the ink would change
        # the saved aspect ratio away from the 4:3 the figure was built at.
        fig.tight_layout()
        out.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out)
        if also_png:
            fig.savefig(out.with_suffix(".png"), dpi=600)
        plt.close(fig)

    # The counts always go out beside the figure, same stem, so
    # fig.pdf/fig.png/fig.txt travel together and no published panel is
    # without the numbers behind it. Every bin is written, zeros included:
    # a reader can sum the column and get the in-window total, which a
    # sparse table would not allow.
    counts_path = out.with_suffix(".txt")
    origin = "5p" if from_5p else "3p"
    with counts_path.open("w") as fh:
        fh.write(f"# source\t{tsv}\n")
        fh.write(f"# contig\t{chosen}\n")
        fh.write(f"# guide_3p\t{anchor.frame_start}\n")
        fh.write(f"# guide_len\t{glen}\n")
        fh.write(f"# measured_from\t{origin}\n")
        fh.write(f"# unit\t{unit}\n")
        fh.write(f"# window\t{window}\n")
        fh.write(f"# bin_bp\t1\n")
        fh.write(f"# outside_window\t{dropped:g}\n")
        if subtract_background:
            fh.write(f"# background_per_bp\t{bg_per_bp:.4f}\n")
            fh.write(f"# background_margin\t{background_margin}\n")
            fh.write(f"# background_molecules\t{bg_n:g}\n")
            fh.write(f"# background_span_bp\t{bg_span}\n")
            fh.write(f"# clipped_to_zero\t{clipped:.1f}\n")
            fh.write("distance_bp\tcount\traw\tbackground\n")
            for x, n, r in zip(centres, hist, raw_hist):
                fh.write(f"{int(x)}\t{n:g}\t{r:g}\t{bg_per_bp:.4f}\n")
        else:
            fh.write("distance_bp\tcount\n")
            for x, n in zip(centres, hist):
                fh.write(f"{int(x)}\t{n:g}\n")

    total = float(wts.sum())
    peak = int(centres[int(np.argmax(hist))]) if hist.size and hist.max() else None
    return {"in_window": total, "dropped": dropped, "peak": peak,
            "anchor": anchor.frame_start, "contig": chosen,
            "guide_len": glen, "from_5p": from_5p,
            "unit": unit, "ylabel": y_text,
            "counts_path": counts_path,
            "background_per_bp": bg_per_bp, "background_n": bg_n,
            "background_in_window": bg_per_bp * (window + 1),
            "clipped": clipped, "raw_in_window": float(raw_hist.sum()),
            "marked": marked, "annotation_fits": annotation_fits,
            "annotation_rows": annotation_rows, "label_boxes": label_boxes,
            "ylim": axis_ylim}


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Histogram of insertion spacing from the guide's 5' end "
                    "(--from-3p for the 3'), one bar per nucleotide.")
    ap.add_argument("tsv", type=Path, help="insertions.tsv (molecules, sites "
                                           "or reads table)")
    ap.add_argument("--out", type=Path, required=True, help="output .pdf")
    ap.add_argument("--guide", help="guide sequence, or a file holding it")
    ap.add_argument("--ref", type=Path, help="reference FASTA, to locate the guide")
    ap.add_argument("--guide-pos", type=int,
                    help="coordinate of the guide's 3' end, if already known")
    ap.add_argument("--guide-len", type=int,
                    help="spacer length, needed with --guide-pos when "
                         "measuring from the 5' end")
    ap.add_argument("--from-3p", action="store_true",
                    help="measure from the guide's 3' end instead of its 5'")
    ap.add_argument("-w", "--window", type=int, default=100,
                    help="how far downstream to plot, in bp (default 100)")
    ap.add_argument("--unit", choices=("molecules", "reads"),
                    default="molecules",
                    help="count de-duplicated molecules (default) or sum the "
                         "table's reads column for pre-deduplication depth; "
                         "the y axis says \"Reads\" either way")
    ap.add_argument("--contig", help="reference contig (default: the busiest)")
    ap.add_argument("--scale", type=float, default=2.0,
                    help=f"figure size multiplier; {ASPECT[0]:.0f}:{ASPECT[1]:.0f} "
                         f"is fixed (default 2 -> "
                         f"{ASPECT[0]*2:.0f}x{ASPECT[1]*2:.0f}in). Raise it "
                         f"together with the font sizes, which are absolute "
                         f"points and otherwise crowd out the plot")
    ap.add_argument("--bar-width", type=float, default=BAR_WIDTH,
                    help=f"bar width in bp (default {BAR_WIDTH}; bins are 1 bp)")
    ap.add_argument("--colour", default=BAR_COLOUR, help="bar fill colour")
    ap.add_argument("--edge-colour", default=BAR_EDGE_COLOUR,
                    help="bar outline colour (\"none\" to drop the outline)")
    ap.add_argument("--edge-width", type=float, default=BAR_EDGE_WIDTH,
                    help="bar outline width in points")
    ap.add_argument("--xlabel", help="x axis label (default \"Distance (bp)\")")
    ap.add_argument("--ylabel")
    ap.add_argument("--title")
    ap.add_argument("--subtract-background", action="store_true",
                    help="estimate untargeted integration away from the guide "
                         "and subtract it from every bin. Matters on a small "
                         "or circular target, where the window is a real "
                         "fraction of it; needs --ref")
    ap.add_argument("--background-margin", type=int,
                    default=BACKGROUND_MARGIN,
                    help=f"bp either side of the guide excluded from the "
                         f"background estimate (default {BACKGROUND_MARGIN})")
    ap.add_argument("--annotate", type=int, default=0, metavar="N",
                    help="label the N strongest peaks with their distance "
                         "in bp (default 0, no labels)")
    ap.add_argument("--annotate-size", type=float,
                    default=ANNOTATION_FONT_SCALE, metavar="SCALE",
                    help=f"peak label size, as a multiple of the tick "
                         f"labels (default {ANNOTATION_FONT_SCALE})")
    ap.add_argument("--annotate-gap", type=int, default=ANNOTATION_MIN_GAP,
                    help=f"minimum bp between annotated peaks (default "
                         f"{ANNOTATION_MIN_GAP}), so adjacent bins of one "
                         f"peak are not labelled separately")
    ap.add_argument("--no-png", action="store_true",
                    help="write only the PDF, not the 600 dpi PNG")
    args = ap.parse_args(argv)

    info = plot_spacing(args.tsv, args.out, guide=args.guide, ref=args.ref,
                        guide_pos=args.guide_pos, window=args.window,
                        unit=args.unit, contig=args.contig, scale=args.scale,
                        title=args.title, colour=args.colour,
                        edge_colour=args.edge_colour,
                        edge_width=args.edge_width,
                        also_png=not args.no_png, ylabel=args.ylabel,
                        xlabel=args.xlabel,
                        from_5p=not args.from_3p, bar_width=args.bar_width,
                        guide_len=args.guide_len,
                        subtract_background=args.subtract_background,
                        background_margin=args.background_margin,
                        annotate=args.annotate,
                        annotate_gap=args.annotate_gap,
                        annotate_scale=args.annotate_size)
    print(f"wrote {args.out}" + ("" if args.no_png else
                                 f" and {args.out.with_suffix('.png')}"))
    which = "5'" if info["from_5p"] else "3'"
    print(f"  contig {info['contig']}, guide 3' end at {info['anchor']:,}, "
          f"spacer {info['guide_len']} nt; measuring from the {which} end")
    print(f"  {args.unit} in window: {info['in_window']:,.0f}; "
          f"outside it: {info['dropped']:,.0f}")
    print(f"  counts: {info['counts_path']}")
    if args.subtract_background:
        pct = (100 * info["background_in_window"]
               / max(info["raw_in_window"], 1))
        print(f"  background: {info['background_per_bp']:.3f}/bp from "
              f"{info['background_n']:,.0f} molecules; "
              f"{info['background_in_window']:,.0f} of "
              f"{info['raw_in_window']:,.0f} in window ({pct:.0f}%)")
        if info["clipped"]:
            print(f"  clipped to zero: {info['clipped']:,.1f}")
    if info["peak"] is not None:
        print(f"  busiest nucleotide: +{info['peak']} bp")
    if args.annotate and info["marked"]:
        named = ", ".join(f"+{x} ({h:,.0f})" for x, h in info["marked"])
        print(f"  labelled: {named}")
    if args.annotate and not info["annotation_fits"]:
        print(f"  note: {args.annotate} labels at --annotate-size "
              f"{args.annotate_size:g} need {info['annotation_rows']} rows, "
              f"which does not fit over a {args.window + 1} bp axis. The y "
              f"axis was capped, so labels may sit above the plot. Narrow "
              f"with --window, lower --annotate, or lower --annotate-size.")


if __name__ == "__main__":
    main()
