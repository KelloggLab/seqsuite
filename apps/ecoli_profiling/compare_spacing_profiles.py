#!/usr/bin/env python3
"""Two insertion spacing profiles, back to back on one x axis.

Takes the `.txt` count files that `plot_spacing_window.py` writes beside its
figures. The first is drawn upward from zero, the second downward, against a
shared distance axis. Mirroring beats two stacked panels because the
comparison that matters is per nucleotide: a 1 bp phase difference is obvious
when the bars meet at a common baseline and easy to miss when the eye has to
travel between panels.

Working from the counts rather than from the insertion tables means the two
halves are exactly the numbers already plotted, with no chance of a figure
and its comparison disagreeing because some flag differed between runs. It
also lets this script check that the two profiles are alignable at all --
same window, same bin size, same end of the guide, same unit -- which it
refuses to assume.

Both halves count the same thing and the y axis reads "Reads" throughout,
with the lower half labelled by magnitude rather than as a negative number.

    compare_spacing_profiles.py T3.txt T7.txt --labels "ShCAST" "AcCAST" \
        --normalise --out fig3b.pdf
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path
from typing import Optional

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mcolors  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from apps.ecoli_profiling import plot_spacing_window as W  # noqa: E402

#: Top and bottom fills. Distinct in hue and in greyscale value, so the two
#: halves stay separable in a journal that prints figures in mono.
TOP_COLOUR = "#76c05f"
BOTTOM_COLOUR = "#5f7fc0"

#: Header fields that must agree before two profiles can share an axis. A
#: difference in any of them means the bars do not line up, so mirroring
#: them would invent a comparison rather than show one.
MUST_MATCH = ("window", "bin_bp", "measured_from")

#: #RGB, #RRGGBB or #RRGGBBAA.
HEX_COLOUR = re.compile(r"^#(?:[0-9a-fA-F]{3}|[0-9a-fA-F]{6}|[0-9a-fA-F]{8})$")


def check_colour(value: str, what: str) -> str:
    """A hex code, or any colour matplotlib already knows.

    Checked up front rather than left to the draw call: a mistyped hex code
    is otherwise reported deep inside matplotlib, after the counts have been
    read, with no hint of which of the two halves was wrong.
    """
    if HEX_COLOUR.match(value):
        return value
    if mcolors.is_color_like(value):
        return value
    raise argparse.ArgumentTypeError(
        f"{what}: {value!r} is not a colour -- use a hex code such as "
        f"#76c05f (3, 6 or 8 digits, leading '#') or a named colour")


def read_counts(path: Path):
    """`(header, distances, counts)` from a plot_spacing_window .txt file.

    The `count` column is the plotted value -- already background-subtracted
    where that was used -- so this reads what the figure showed, not the raw
    column that may sit beside it.
    """
    header, xs, cs = {}, [], []
    cols = None
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            parts = line[1:].strip().split("\t")
            if len(parts) == 2:
                header[parts[0]] = parts[1]
            continue
        if not line.strip():
            continue
        if cols is None:
            cols = line.split("\t")
            if cols[:2] != ["distance_bp", "count"]:
                sys.exit(f"error: {path} is not a spacing counts file -- "
                         f"expected a distance_bp/count header, got {line!r}")
            continue
        parts = line.split("\t")
        xs.append(int(parts[0]))
        cs.append(float(parts[1]))
    if cols is None or not xs:
        sys.exit(f"error: {path} holds no counts")
    return header, np.array(xs), np.array(cs, dtype=float)


def check_alignable(head_a, head_b, pa: Path, pb: Path, *,
                    force: bool = False):
    """Refuse to mirror two profiles that were not measured the same way."""
    bad = [k for k in MUST_MATCH
           if head_a.get(k) is not None and head_b.get(k) is not None
           and head_a[k] != head_b[k]]
    if bad and not force:
        detail = "; ".join(f"{k} {head_a[k]} vs {head_b[k]}" for k in bad)
        sys.exit(f"error: {pa.name} and {pb.name} do not share an axis "
                 f"({detail}). Regenerate them with matching settings, or "
                 f"pass --force to plot them anyway.")
    ua, ub = head_a.get("unit"), head_b.get("unit")
    if ua and ub and ua != ub and not force:
        sys.exit(f"error: {pa.name} counts {ua} but {pb.name} counts {ub} -- "
                 f"one is de-duplicated and the other is not, so the two "
                 f"halves are not comparable. Pass --force to override.")
    return bad


def compare(txt_a: Path, txt_b: Path, out: Path, *, labels=("", ""),
            scale: float = 2.0, normalise: bool = False,
            top_colour: str = TOP_COLOUR, bottom_colour: str = BOTTOM_COLOUR,
            title: Optional[str] = None, xlabel: Optional[str] = None,
            ylabel: Optional[str] = None, also_png: bool = True,
            force: bool = False) -> dict:
    head_a, xa, ca = read_counts(txt_a)
    head_b, xb, cb = read_counts(txt_b)
    check_alignable(head_a, head_b, txt_a, txt_b, force=force)

    # Align on the distances themselves rather than assuming both files
    # start at zero and run to the same place.
    grid = np.union1d(xa, xb)
    ha = np.zeros_like(grid, dtype=float)
    hb = np.zeros_like(grid, dtype=float)
    ha[np.searchsorted(grid, xa)] = ca
    hb[np.searchsorted(grid, xb)] = cb

    totals = (float(ha.sum()), float(hb.sum()))
    if normalise:
        # Percent of each profile's own total. Without this a library with
        # twice the depth simply looks twice as active, which is a
        # sequencing fact rather than a biological one.
        ha = 100 * ha / (totals[0] or 1)
        hb = 100 * hb / (totals[1] or 1)

    with plt.rc_context(W.PUBLICATION_RC):
        fig, ax = plt.subplots(figsize=W.figure_size(scale))
        ax.bar(grid, ha, width=W.BAR_WIDTH, color=top_colour,
               edgecolor=W.BAR_EDGE_COLOUR, linewidth=W.BAR_EDGE_WIDTH,
               align="center")
        ax.bar(grid, -hb, width=W.BAR_WIDTH, color=bottom_colour,
               edgecolor=W.BAR_EDGE_COLOUR, linewidth=W.BAR_EDGE_WIDTH,
               align="center")
        # The shared baseline is the whole point of the mirror, so it is
        # drawn as a real rule rather than left to the bottom spine.
        ax.axhline(0, color="black",
                   linewidth=W.PUBLICATION_RC["axes.linewidth"])
        ax.set_xlim(grid.min() - 0.5, grid.max() + 0.5)
        top = max(ha.max() if ha.size else 0, hb.max() if hb.size else 0)
        ax.set_ylim(-top * 1.12 or -1, top * 1.12 or 1)
        # Both halves are counts, so the lower half is labelled by how many,
        # not as a negative quantity.
        ax.yaxis.set_major_formatter(
            plt.FuncFormatter(lambda v, _p: f"{abs(v):g}"))
        ax.spines["bottom"].set_visible(False)
        ax.set_xlabel(xlabel or "Distance (bp)")
        ax.set_ylabel(ylabel or ("% of sample" if normalise else W.Y_LABEL))
        if title:
            ax.set_title(title)
        # A legend box at this type size covers the data, so each half is
        # named in its own corner in its own colour. That also ties label to
        # half by position, which a box in one corner cannot do.
        if labels[0]:
            ax.text(0.01, 0.97, labels[0], transform=ax.transAxes,
                    ha="left", va="top", color=top_colour, fontweight="bold")
        if labels[1]:
            ax.text(0.01, 0.03, labels[1], transform=ax.transAxes,
                    ha="left", va="bottom", color=bottom_colour,
                    fontweight="bold")
        for lab in ax.get_xticklabels() + ax.get_yticklabels():
            lab.set_fontweight("bold")
        fig.tight_layout()
        out.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out)
        if also_png:
            fig.savefig(out.with_suffix(".png"), dpi=600)
        plt.close(fig)

    counts_path = out.with_suffix(".txt")
    with counts_path.open("w") as fh:
        fh.write(f"# top\t{txt_a}\n")
        fh.write(f"# bottom\t{txt_b}\n")
        fh.write(f"# top_label\t{labels[0]}\n")
        fh.write(f"# bottom_label\t{labels[1]}\n")
        fh.write(f"# normalised\t{int(normalise)}\n")
        fh.write(f"# top_total\t{totals[0]:g}\n")
        fh.write(f"# bottom_total\t{totals[1]:g}\n")
        for side, h in (("top", head_a), ("bottom", head_b)):
            for k in ("unit", "window", "bin_bp", "measured_from", "source",
                      "contig", "guide_3p", "background_per_bp"):
                if k in h:
                    fh.write(f"# {side}_{k}\t{h[k]}\n")
        # .10g, not .6g: a normalised profile is percentages, and at six
        # significant digits the column no longer sums back to 100. Whole
        # counts still print without a decimal point.
        fh.write("distance_bp\ttop\tbottom\n")
        for x, u, v in zip(grid, ha, hb):
            fh.write(f"{int(x)}\t{u:.10g}\t{v:.10g}\n")

    return {"grid": grid, "top": ha, "bottom": hb, "totals": totals,
            "counts_path": counts_path, "top_header": head_a,
            "bottom_header": head_b}


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Two spacing profiles back to back: the first counts "
                    "file above the axis, the second below it.")
    ap.add_argument("txt", type=Path,
                    help="counts .txt from plot_spacing_window, drawn upward")
    ap.add_argument("txt2", type=Path,
                    help="second counts .txt, drawn downward")
    ap.add_argument("--out", type=Path, required=True, help="output .pdf")
    ap.add_argument("--labels", nargs=2, default=["", ""],
                    metavar=("TOP", "BOTTOM"))
    ap.add_argument("--normalise", action="store_true",
                    help="plot each half as a percent of its own total, so "
                         "libraries of different depth can be compared")
    ap.add_argument("--force", action="store_true",
                    help="plot even when the two files disagree on window, "
                         "bin size, guide end or unit")
    ap.add_argument("--scale", type=float, default=2.0)
    ap.add_argument("--colours", "--colors", nargs=2, dest="colours",
                    default=[TOP_COLOUR, BOTTOM_COLOUR],
                    metavar=("TOP", "BOTTOM"),
                    help=f"fill colour for each half, as a hex code such as "
                         f"#76c05f or a named colour "
                         f"(default {TOP_COLOUR} {BOTTOM_COLOUR}). The "
                         f"labels are drawn in the matching colour")
    ap.add_argument("--title")
    ap.add_argument("--xlabel")
    ap.add_argument("--ylabel")
    ap.add_argument("--no-png", action="store_true")
    args = ap.parse_args(argv)
    # Routed through ap.error so a mistyped code prints usage and exits 2,
    # the way every other bad argument does, instead of a traceback.
    try:
        top_colour = check_colour(args.colours[0], "top colour")
        bottom_colour = check_colour(args.colours[1], "bottom colour")
    except argparse.ArgumentTypeError as exc:
        ap.error(str(exc))

    info = compare(args.txt, args.txt2, args.out, labels=tuple(args.labels),
                   scale=args.scale, normalise=args.normalise,
                   top_colour=top_colour,
                   bottom_colour=bottom_colour, title=args.title,
                   xlabel=args.xlabel, ylabel=args.ylabel,
                   also_png=not args.no_png, force=args.force)
    print(f"wrote {args.out}" + ("" if args.no_png else
                                 f" and {args.out.with_suffix('.png')}"))
    print(f"  counts: {info['counts_path']}")
    for side, total, head in (("top", info["totals"][0], info["top_header"]),
                              ("bottom", info["totals"][1],
                               info["bottom_header"])):
        print(f"  {side:<6} {total:,.0f} {head.get('unit', 'counts')} "
              f"over {len(info['grid'])} bins")


if __name__ == "__main__":
    main()
