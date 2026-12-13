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
import math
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

#: Fills for stacked panels, in order. Chosen to stay distinguishable in
#: greyscale as well as in colour, since the panels carry no other marker.
PALETTE = ("#76c05f", "#5f7fc0", "#d1495b", "#e0a43c", "#8a63c0", "#3fae9f")

#: Height of one stacked panel, in inches at scale 1. Four panels then come
#: out a little taller than they are wide, which suits a portrait figure
#: column; the width stays the same as a single mirrored figure.
STACK_PANEL_HEIGHT = 1.75

#: Annotation type, as a fraction of the tick label size. Peak labels
#: sit inside the plot, so there is a tension between reading them and
#: keeping them off the bars; --annotate-size overrides this per figure.
ANNOTATION_FONT_SCALE = 1.24

#: Annotated peaks must be at least this far apart, in bp. Adjacent bins
#: of one peak are the same event; labelling +51 and +52 separately
#: claims a structure the data does not have.
ANNOTATION_MIN_GAP = 3


def label_rows(ax, items, size, renderer):
    """Assign each peak label a row, so no two in a row overlap in x.

    Only the horizontal extent matters here, and the x axis never
    changes while the figure is built -- so this is stable, unlike
    measuring against a y scale that the labels themselves go on to
    change. Rows are filled left to right, greedily.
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


#: Most the y axis may grow to make room for labels. Past this the bars
#: are too small to read, and a figure whose data is crushed to fit its
#: annotation is worse than one that says the annotation does not fit.
MAX_HEADROOM = 2.2


def headroom(top: float, n_rows: int, row_pts: float, axes_h_pts: float,
             base: float = 1.04, cap: float = MAX_HEADROOM):
    """`(y_limit, fits)` for `n_rows` of labels above the tallest bar.

    Solved rather than iterated. A label's height in data units depends
    on the y limit, and the limit has to grow to fit the label -- feed
    one into the other and the axis runs away (it reached five times the
    data range before this was replaced). Writing the dependency down
    once and solving gives the answer directly:

        L = base * top + n_rows * row_pts * (2L / axes_h_pts)

    `axes_h_pts` is fixed by the figure size, so this terminates. When
    the solution exceeds `cap`, the labels do not fit at this type size
    and axis width: the limit is clamped and `fits` is False, so the
    caller can say so rather than quietly shrinking the data.
    """
    if top <= 0 or axes_h_pts <= 0:
        return max(top, 1.0), True
    used = 2 * n_rows * row_pts / axes_h_pts
    want = base * top / (1 - used) if used < 1 else float("inf")
    if not np.isfinite(want) or want > cap * top:
        return cap * top, False
    return want, True


def strongest(grid, heights, n: int, min_gap: int = ANNOTATION_MIN_GAP):
    """Indices of the `n` tallest bins, no two within `min_gap` bp.

    Greedy from the tallest down. Without the spacing rule a single broad
    peak spanning three bins would take all three labels and hide the
    next real site.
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


def split_list(values, what: str, n: int, ap):
    """Flatten repeated and comma-separated values into one list per profile.

    These options take a single value, repeated or comma-separated, rather
    than a variadic list. A variadic option silently swallows the file
    arguments that follow it -- argparse cannot tell where the list ends --
    and then fails with "the following arguments are required: txt",
    pointing at the wrong end of the command. Taking one value at a time
    makes the order of the command irrelevant.
    """
    if not values:
        return []
    out = []
    for v in values:
        out.extend(p.strip() for p in v.split(",")) if "," in v \
            else out.append(v)
    if len(out) != n:
        ap.error(f"{len(out)} {what} for {n} files -- give one per file, "
                 f"as --{what} A --{what} B or --{what} 'A,B'")
    return out


def nice_tick(top: float) -> float:
    """The largest round number at or below `top`, for the interior y tick.

    Panels share a limit set by the tallest bar anywhere, which is rarely
    round; labelling the axis 41 rather than 40 invites a reader to look
    for significance in a value that has none.
    """
    if top <= 0:
        return 0.0
    mag = 10 ** math.floor(math.log10(top))
    for cand in (10, 8, 5, 4, 2.5, 2, 1):
        v = cand * mag
        if v <= top:
            return float(int(v)) if v == int(v) else v
    return mag / 10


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


def load_all(paths, *, force: bool = False):
    """Read every counts file and put them on one shared distance grid."""
    heads, xs, cs = [], [], []
    for p in paths:
        h, x, c = read_counts(p)
        heads.append(h)
        xs.append(x)
        cs.append(c)
    # Each file is checked against the first, so one mismatched profile is
    # named rather than the whole set being rejected anonymously.
    for i in range(1, len(paths)):
        check_alignable(heads[0], heads[i], paths[0], paths[i], force=force)
    grid = xs[0]
    for x in xs[1:]:
        grid = np.union1d(grid, x)
    hists = []
    for x, c in zip(xs, cs):
        h = np.zeros_like(grid, dtype=float)
        h[np.searchsorted(grid, x)] = c
        hists.append(h)
    return heads, grid, hists


def stack(paths, out: Path, *, labels=None, colours=None, scale: float = 2.0,
          normalise: bool = False, ymax: Optional[float] = None,
          title: Optional[str] = None, xlabel: Optional[str] = None,
          ylabel: Optional[str] = None, also_png: bool = True,
          force: bool = False, panel_height: float = STACK_PANEL_HEIGHT,
          xlim=None) -> dict:
    """N profiles as panels one above another, sharing one x axis.

    Every panel gets the same y limit. Letting each autoscale is the usual
    way a figure like this misleads: four panels of equal apparent height
    can differ several-fold in what they count.
    """
    paths = [Path(p) for p in paths]
    heads, grid, hists = load_all(paths, force=force)
    n = len(hists)
    labels = list(labels or [""] * n)
    labels += [""] * (n - len(labels))
    colours = list(colours or [])
    colours += [PALETTE[i % len(PALETTE)] for i in range(len(colours), n)]

    totals = [float(h.sum()) for h in hists]
    if normalise:
        hists = [100 * h / (t or 1) for h, t in zip(hists, totals)]

    top = ymax if ymax is not None else max(
        (h.max() for h in hists if h.size), default=1)
    top = top * 1.12 or 1

    with plt.rc_context(W.PUBLICATION_RC):
        fig, axes = plt.subplots(
            n, 1, sharex=True,
            figsize=(W.ASPECT[0] * scale, panel_height * scale * n))
        axes = np.atleast_1d(axes)
        for ax, h, lab, col in zip(axes, hists, labels, colours):
            ax.bar(grid, h, width=W.BAR_WIDTH, color=col,
                   edgecolor=W.BAR_EDGE_COLOUR, linewidth=W.BAR_EDGE_WIDTH,
                   align="center")
            ax.set_xlim(*(xlim if xlim else
                          (grid.min() - 0.5, grid.max() + 0.5)))
            ax.set_ylim(0, top)
            # Two ticks per panel: at this type size a full ladder of
            # labels would not fit, and the shared limit means one
            # intermediate value is enough to read every panel.
            ax.set_yticks([0, nice_tick(top / 1.12)])
            if lab:
                ax.text(0.01, 0.95, lab, transform=ax.transAxes, ha="left",
                        va="top", color=col, fontweight="bold")
            for t in ax.get_yticklabels():
                t.set_fontweight("bold")
        # Read back from the axes rather than reporting the value we
        # intended: a test on the intent cannot catch a panel that was
        # later autoscaled away from it.
        panel_ylims = [tuple(ax.get_ylim()) for ax in axes]
        panel_xlims = [tuple(ax.get_xlim()) for ax in axes]
        axes[-1].set_xlabel(xlabel or "Distance (bp)")
        for t in axes[-1].get_xticklabels():
            t.set_fontweight("bold")
        # One y label for the stack, not one per panel: they all count the
        # same thing on the same scale.
        fig.supylabel(ylabel or ("% of sample" if normalise else W.Y_LABEL),
                      fontweight="bold",
                      fontsize=W.PUBLICATION_RC["axes.labelsize"])
        if title:
            axes[0].set_title(title)
        fig.tight_layout()
        out.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out)
        if also_png:
            fig.savefig(out.with_suffix(".png"), dpi=600)
        plt.close(fig)

    counts_path = out.with_suffix(".txt")
    with counts_path.open("w") as fh:
        fh.write(f"# layout\tstack\n")
        fh.write(f"# normalised\t{int(normalise)}\n")
        fh.write(f"# ymax\t{top:.10g}\n")
        for i, (p, lab, h, t) in enumerate(zip(paths, labels, heads, totals)):
            fh.write(f"# panel{i}\t{p}\n")
            fh.write(f"# panel{i}_label\t{lab}\n")
            fh.write(f"# panel{i}_total\t{t:g}\n")
            for k in ("unit", "window", "bin_bp", "measured_from", "source"):
                if k in h:
                    fh.write(f"# panel{i}_{k}\t{h[k]}\n")
        cols = [lab or f"panel{i}" for i, lab in enumerate(labels)]
        fh.write("distance_bp\t" + "\t".join(cols) + "\n")
        for j, x in enumerate(grid):
            vals = "\t".join(f"{h[j]:.10g}" for h in hists)
            fh.write(f"{int(x)}\t{vals}\n")

    return {"grid": grid, "hists": hists, "totals": totals, "ymax": top,
            "counts_path": counts_path, "headers": heads, "colours": colours,
            "panel_ylims": panel_ylims, "panel_xlims": panel_xlims}


def compare(txt_a: Path, txt_b: Path, out: Path, *, labels=("", ""),
            scale: float = 2.0, normalise: bool = False,
            top_colour: str = TOP_COLOUR, bottom_colour: str = BOTTOM_COLOUR,
            title: Optional[str] = None, xlabel: Optional[str] = None,
            ylabel: Optional[str] = None, also_png: bool = True,
            force: bool = False, annotate: int = 0,
            annotate_gap: int = ANNOTATION_MIN_GAP, xlim=None,
            annotate_scale: float = ANNOTATION_FONT_SCALE) -> dict:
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
        ax.set_xlim(*(xlim if xlim else (grid.min() - 0.5,
                                         grid.max() + 0.5)))
        top = max(ha.max() if ha.size else 0, hb.max() if hb.size else 0)
        # Peak labels sit above the tallest bar, so the headroom has to
        # grow or the topmost label is clipped off the canvas.
        pad = (1.12 + 0.14 * max(annotate_scale, 1.0)) if annotate else 1.12
        ax.set_ylim(-top * pad or -1, top * pad or 1)
        # Both halves are counts, so the lower half is labelled by how many,
        # not as a negative quantity.
        ax.yaxis.set_major_formatter(
            plt.FuncFormatter(lambda v, _p: f"{abs(v):g}"))
        ax.spines["bottom"].set_visible(False)
        axis_xlim = tuple(ax.get_xlim())
        marked = {"top": [], "bottom": []}
        annotation_fits = True
        label_boxes = []
        if annotate:
            size = W.PUBLICATION_RC["xtick.labelsize"] * annotate_scale
            offset = top * 0.04 * max(annotate_scale, 1.0)
            # Measuring text needs a renderer, which needs a draw.
            annotation_fits = True
            sides = []
            for side, h, col, sign in (("top", ha, top_colour, 1),
                                       ("bottom", hb, bottom_colour, -1)):
                picked = strongest(grid, h, annotate, annotate_gap)
                marked[side] = [(int(grid[i]), float(h[i])) for i in picked]
                sides.append((side, marked[side], col, sign))
            fig.canvas.draw()
            renderer = fig.canvas.get_renderer()
            rows = {}
            n_rows = 1
            for side, items, _col, _sign in sides:
                if items:
                    rows[side], used = label_rows(ax, items, size, renderer)
                    n_rows = max(n_rows, used)
            # Row pitch in points, from the type itself.
            row_pts = size * 1.18
            bbox = ax.get_position()
            axes_h_pts = fig.get_size_inches()[1] * 72 * bbox.height
            limit, fits = headroom(top, n_rows, row_pts, axes_h_pts)
            annotation_fits = fits
            ax.set_ylim(-limit, limit)
            # Labels go on a common baseline per row, so a row really is
            # one line and the horizontal test above is sufficient. The
            # offset is in points, converted once against the final
            # limit, so nothing feeds back.
            per_pt = 2 * limit / axes_h_pts
            for side, items, col, sign in sides:
                for x, h in items:
                    y = h + offset + rows[side][x] * row_pts * per_pt
                    ax.text(x, sign * y, f"{int(x):+d}", ha="center",
                            va="bottom" if sign > 0 else "top", color=col,
                            fontweight="bold", fontsize=size)
            # Measure what was actually drawn, so a test can assert the
            # boxes do not intersect rather than trusting the arithmetic.
            fig.canvas.draw()
            inv = ax.transData.inverted()
            for t in ax.texts:
                if not t.get_text().startswith(("+", "-")):
                    continue
                bb = t.get_window_extent(renderer=fig.canvas.get_renderer())
                (bx0, by0), (bx1, by1) = inv.transform(
                    [(bb.x0, bb.y0), (bb.x1, bb.y1)])
                label_boxes.append((bx0, by0, bx1, by1))
        # After the annotation, which may have raised the limit to fit
        # a stacked row of labels.
        axis_ylim = tuple(ax.get_ylim())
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
        for side in ("top", "bottom"):
            for x, v in marked[side]:
                fh.write(f"# {side}_peak\t{x:+d}\t{v:.10g}\n")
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
            "bottom_header": head_b, "marked": marked, "xlim": axis_xlim,
            "ylim": axis_ylim, "annotation_fits": annotation_fits,
            "label_boxes": label_boxes,
            "annotation_rows": n_rows if annotate else 0}


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Spacing profiles on one distance axis: two mirrored "
                    "back to back, or any number as stacked panels.")
    ap.add_argument("txt", type=Path, nargs="+",
                    help="counts .txt files from plot_spacing_window")
    ap.add_argument("--out", type=Path, required=True, help="output .pdf")
    ap.add_argument("--layout", choices=("mirror", "stack"),
                    help="mirror: first profile up, second down, one axis "
                         "(two files only). stack: one panel each, shared x "
                         "and a shared y limit. Default: mirror for two "
                         "files, stack for more")
    ap.add_argument("--labels", action="append", default=[], metavar="LABEL",
                    help="label for one profile. Repeat it, or give a "
                         "comma-separated list; one per file either way")
    ap.add_argument("--colours", "--colors", action="append", dest="colours",
                    default=[], metavar="COLOUR",
                    help="fill for one profile: a hex code such as #76c05f "
                         "or a named colour. Repeat it, or give a "
                         "comma-separated list. Labels are drawn to match")
    ap.add_argument("--normalise", action="store_true",
                    help="plot each profile as a percent of its own total, "
                         "so libraries of different depth can be compared")
    ap.add_argument("--ymax", type=float,
                    help="y limit shared by every panel (stack only); "
                         "default is the tallest bar across all of them")
    ap.add_argument("--annotate", type=int, default=0, metavar="N",
                    help="label the N strongest peaks in each half with "
                         "their distance (mirror layout)")
    ap.add_argument("--annotate-size", type=float,
                    default=ANNOTATION_FONT_SCALE, metavar="SCALE",
                    help=f"peak label size as a multiple of the tick "
                         f"labels (default {ANNOTATION_FONT_SCALE})")
    ap.add_argument("--annotate-gap", type=int, default=ANNOTATION_MIN_GAP,
                    help=f"minimum bp between annotated peaks (default "
                         f"{ANNOTATION_MIN_GAP}), so adjacent bins of one "
                         f"peak do not take several labels")
    ap.add_argument("--xlim", nargs=2, type=float, metavar=("LO", "HI"),
                    help="crop the distance axis. The counts file still "
                         "holds every bin")
    ap.add_argument("--panel-height", type=float, default=STACK_PANEL_HEIGHT,
                    help=f"height of one stacked panel in inches at scale 1 "
                         f"(default {STACK_PANEL_HEIGHT})")
    ap.add_argument("--force", action="store_true",
                    help="plot even when the files disagree on window, bin "
                         "size, guide end or unit")
    ap.add_argument("--scale", type=float, default=2.0)
    ap.add_argument("--title")
    ap.add_argument("--xlabel")
    ap.add_argument("--ylabel")
    ap.add_argument("--no-png", action="store_true")
    args = ap.parse_args(argv)

    if len(args.txt) < 2:
        ap.error("give at least two counts files")
    layout = args.layout or ("mirror" if len(args.txt) == 2 else "stack")
    if layout == "mirror" and len(args.txt) != 2:
        ap.error(f"mirror takes exactly two files, got {len(args.txt)}; "
                 f"use --layout stack")
    labels = split_list(args.labels, "labels", len(args.txt), ap)
    raw_colours = split_list(args.colours, "colours", len(args.txt), ap)

    # Routed through ap.error so a mistyped code prints usage and exits 2,
    # the way every other bad argument does, instead of a traceback.
    try:
        colours = [check_colour(c, f"colour {i + 1}")
                   for i, c in enumerate(raw_colours)]
    except argparse.ArgumentTypeError as exc:
        ap.error(str(exc))

    if layout == "mirror":
        info = compare(args.txt[0], args.txt[1], args.out,
                       labels=tuple(labels) if labels else ("", ""),
                       scale=args.scale, normalise=args.normalise,
                       top_colour=colours[0] if colours else TOP_COLOUR,
                       bottom_colour=colours[1] if colours else BOTTOM_COLOUR,
                       title=args.title, xlabel=args.xlabel,
                       ylabel=args.ylabel, also_png=not args.no_png,
                       force=args.force, annotate=args.annotate,
                       annotate_gap=args.annotate_gap, xlim=args.xlim,
                       annotate_scale=args.annotate_size)
        rows = [("top", info["totals"][0], info["top_header"]),
                ("bottom", info["totals"][1], info["bottom_header"])]
        if args.annotate and not info["annotation_fits"]:
            print(f"  note: {args.annotate} labels per half at "
                  f"--annotate-size {args.annotate_size:g} need "
                  f"{info['annotation_rows']} rows, which does not fit "
                  f"over a {info['xlim'][1] - info['xlim'][0]:.0f} bp "
                  f"axis. The y axis was capped, so labels may sit above "
                  f"the plot. Crop with --xlim, lower --annotate, or "
                  f"lower --annotate-size.")
    else:
        info = stack(args.txt, args.out, labels=labels,
                     colours=colours, scale=args.scale,
                     normalise=args.normalise, ymax=args.ymax,
                     title=args.title, xlabel=args.xlabel,
                     ylabel=args.ylabel, also_png=not args.no_png,
                     force=args.force, panel_height=args.panel_height,
                     xlim=args.xlim)
        rows = [(labels[i] if labels else f"panel{i}",
                 info["totals"][i], info["headers"][i])
                for i in range(len(args.txt))]

    print(f"wrote {args.out}" + ("" if args.no_png else
                                 f" and {args.out.with_suffix('.png')}"))
    print(f"  counts: {info['counts_path']}")
    if layout == "stack":
        print(f"  shared y limit: {info['ymax']:.4g}")
    for name, total, head in rows:
        print(f"  {name:<16} {total:,.0f} {head.get('unit', 'counts')}")


if __name__ == "__main__":
    main()
