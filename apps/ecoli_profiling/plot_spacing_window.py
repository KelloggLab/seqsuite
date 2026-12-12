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


class FixedAnchor:
    """Stands in for a located guide when the coordinate is given directly."""

    def __init__(self, ref: str, pos: int, strand: str = "+"):
        self.ref, self.frame_start, self.strand = ref, pos, strand
        self.start, self.end = pos, pos
        self.direction = 1 if strand == "+" else -1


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
                 guide_len: Optional[int] = None) -> dict:
    rows = P.load_rows(tsv)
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
    entries = [e for e in P.weights(rows, unit) if e[0] == chosen]
    offs, wts, dropped = spacings(entries, anchor, window, guide_len=glen,
                                  from_5p=from_5p)

    # One bar per nucleotide: edges at every integer from 0 to window, so bar
    # i covers exactly [i, i+1) and no two nucleotides share a bar.
    edges = np.arange(0, window + 2) - 0.5
    hist, _ = np.histogram(offs, bins=edges, weights=wts)
    centres = np.arange(0, window + 1)

    with plt.rc_context(PUBLICATION_RC):
        fig, ax = plt.subplots(figsize=figure_size(scale))
        ax.bar(centres, hist, width=bar_width, color=colour,
               edgecolor=edge_colour, linewidth=edge_width, align="center")
        ax.set_xlim(-0.5, window + 0.5)
        ax.set_ylim(0, (hist.max() if hist.size else 1) * 1.12 or 1)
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

    total = float(wts.sum())
    peak = int(centres[int(np.argmax(hist))]) if hist.size and hist.max() else None
    return {"in_window": total, "dropped": dropped, "peak": peak,
            "anchor": anchor.frame_start, "contig": chosen,
            "guide_len": glen, "from_5p": from_5p,
            "unit": unit, "ylabel": y_text}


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
                        guide_len=args.guide_len)
    print(f"wrote {args.out}" + ("" if args.no_png else
                                 f" and {args.out.with_suffix('.png')}"))
    which = "5'" if info["from_5p"] else "3'"
    print(f"  contig {info['contig']}, guide 3' end at {info['anchor']:,}, "
          f"spacer {info['guide_len']} nt; measuring from the {which} end")
    print(f"  {args.unit} in window: {info['in_window']:,.0f}; "
          f"outside it: {info['dropped']:,.0f}")
    if info["peak"] is not None:
        print(f"  busiest nucleotide: +{info['peak']} bp")


if __name__ == "__main__":
    main()
