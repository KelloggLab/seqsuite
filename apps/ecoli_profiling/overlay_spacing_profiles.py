#!/usr/bin/env python3
"""Several insertion spacing profiles as overlapping density curves.

Mirroring compares two profiles and stacking compares four, but both keep
each sample in its own region of the figure. When the question is whether
profiles sit at the same place -- do these three guides share an
integration window? -- the curves need to lie on top of one another, so
the eye compares positions directly rather than across a gap.

Bars cannot overlap legibly: three sets of 1 bp bars on one axis occlude
each other whatever the transparency. So each profile is drawn as a
kernel density: a Gaussian of width --bandwidth placed on every
integration event, summed, and normalised to unit area. The fill is
translucent and the outline is solid, so a region where two samples
coincide reads as a blend while each curve stays followable.

Smoothing is a real cost and the default is deliberately small. These
profiles carry a 4-6 bp periodicity that a wide kernel erases, turning
a comb of distinct peaks into one broad hill. The default 1.5 bp keeps
adjacent peaks separate; anything past about 3 bp starts merging them,
and the script says so when you ask for it.

    overlay_spacing_profiles.py PD2.txt PD3.txt Sh4.txt \
        --labels 'PD2,PD3,ShCAST 4' --out fig2c.pdf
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
from apps.ecoli_profiling import plot_spacing_window as W  # noqa: E402
from apps.ecoli_profiling import compare_spacing_profiles as C  # noqa: E402

#: Kernel width in bp. Small on purpose: see the module docstring.
DEFAULT_BANDWIDTH = 1.5

#: Past this, adjacent peaks 4-6 bp apart stop being separable.
MERGE_WARNING_BANDWIDTH = 3.0

#: Fill opacity. Low enough that three curves can overlap and all three
#: stay visible; the outlines carry the shape.
DEFAULT_ALPHA = 0.35

#: Points per bp when evaluating the curves.
GRID_RESOLUTION = 8


def density(grid, counts, points, bandwidth: float):
    """Weighted Gaussian KDE of `counts` placed at `grid`, on `points`.

    Normalised to unit area, so curves from libraries of different depth
    are directly comparable -- which is the whole point of overlaying
    them. Absolute activity belongs in a separate panel.
    """
    total = counts.sum()
    if total <= 0:
        return np.zeros_like(points)
    # (points, grid) outer difference: these windows are ~100 bins, so the
    # dense form costs nothing and keeps the arithmetic obvious.
    z = (points[:, None] - grid[None, :]) / bandwidth
    k = np.exp(-0.5 * z * z) / (bandwidth * np.sqrt(2 * np.pi))
    return (k * counts[None, :]).sum(axis=1) / total


def overlay(paths, out: Path, *, labels=None, colours=None,
            bandwidth: float = DEFAULT_BANDWIDTH, alpha: float = DEFAULT_ALPHA,
            scale: float = 2.0, xlim=None, title: Optional[str] = None,
            xlabel: Optional[str] = None, ylabel: Optional[str] = None,
            also_png: bool = True, force: bool = False) -> dict:
    paths = [Path(p) for p in paths]
    heads, grid, hists = C.load_all(paths, force=force)
    n = len(hists)
    # Unlike the mirror and the stack, where position identifies a
    # profile, overlaid curves are told apart only by their label. An
    # unnamed curve would be unreadable, so every slot gets a fallback.
    labels = list(labels or [])
    labels += [""] * (n - len(labels))
    labels = [lab or f"profile {i + 1}" for i, lab in enumerate(labels)]
    colours = list(colours or [])
    colours += [C.PALETTE[i % len(C.PALETTE)]
                for i in range(len(colours), n)]

    lo, hi = (xlim if xlim else (grid.min(), grid.max()))
    points = np.linspace(lo, hi, int((hi - lo) * GRID_RESOLUTION) + 1)
    curves = [density(grid, h, points, bandwidth) for h in hists]
    totals = [float(h.sum()) for h in hists]

    with plt.rc_context(W.PUBLICATION_RC):
        fig, ax = plt.subplots(figsize=W.figure_size(scale))
        for curve, col in zip(curves, colours):
            ax.fill_between(points, curve, color=col, alpha=alpha,
                            linewidth=0)
        # Outlines drawn after every fill, so no fill sits on top of a
        # line and all three curves stay followable where they overlap.
        for curve, col in zip(curves, colours):
            ax.plot(points, curve, color=col,
                    linewidth=W.PUBLICATION_RC["axes.linewidth"])
        ax.set_xlim(lo, hi)
        top = max((c.max() for c in curves), default=1.0)
        ax.set_ylim(0, top * 1.18 or 1)
        ax.set_xlabel(xlabel or "Distance (bp)")
        ax.set_ylabel(ylabel or "Density")
        # A legend box at this type size covers the data, so the names go
        # in a column in the top corner, each in its curve's colour.
        for i, (lab, col) in enumerate(zip(labels, colours)):
            if lab:
                ax.text(0.985, 0.95 - i * 0.145, lab, transform=ax.transAxes,
                        ha="right", va="top", color=col, fontweight="bold")
        if title:
            ax.set_title(title)
        for t in ax.get_xticklabels() + ax.get_yticklabels():
            t.set_fontweight("bold")
        fig.tight_layout()
        # The defining property of this layout: every curve on one set of
        # axes, where the stack puts each on its own.
        n_axes = len(fig.axes)
        out.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out)
        if also_png:
            fig.savefig(out.with_suffix(".png"), dpi=600)
        plt.close(fig)

    counts_path = out.with_suffix(".txt")
    with counts_path.open("w") as fh:
        fh.write("# layout\toverlay\n")
        fh.write(f"# bandwidth_bp\t{bandwidth:g}\n")
        fh.write(f"# normalised\tunit area\n")
        for i, (p, lab, h, t) in enumerate(zip(paths, labels, heads, totals)):
            fh.write(f"# curve{i}\t{p}\n")
            fh.write(f"# curve{i}_label\t{lab}\n")
            fh.write(f"# curve{i}_total\t{t:g}\n")
            for k in ("unit", "window", "bin_bp", "measured_from", "source"):
                if k in h:
                    fh.write(f"# curve{i}_{k}\t{h[k]}\n")
        fh.write("distance_bp\t" + "\t".join(labels) + "\n")
        for j, x in enumerate(points):
            vals = "\t".join(f"{c[j]:.6g}" for c in curves)
            fh.write(f"{x:.4g}\t{vals}\n")

    return {"points": points, "curves": curves, "totals": totals,
            "n_axes": n_axes,
            "counts_path": counts_path, "headers": heads,
            "colours": colours, "labels": labels, "bandwidth": bandwidth,
            "xlim": (lo, hi)}


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Overlapping density curves, one per spacing profile, "
                    "on a single shared axis.")
    ap.add_argument("txt", type=Path, nargs="+",
                    help="counts .txt files from plot_spacing_window")
    ap.add_argument("--out", type=Path, required=True, help="output .pdf")
    ap.add_argument("--labels", action="append", default=[], metavar="LABEL",
                    help="label for one profile. Repeat it, or give a "
                         "comma-separated list; one per file either way")
    ap.add_argument("--colours", "--colors", action="append", dest="colours",
                    default=[], metavar="COLOUR",
                    help="fill for one profile: a hex code such as #76c05f "
                         "or a named colour. Repeat or comma-separate")
    ap.add_argument("--bandwidth", type=float, default=DEFAULT_BANDWIDTH,
                    help=f"Gaussian kernel width in bp (default "
                         f"{DEFAULT_BANDWIDTH}). Wider is smoother and "
                         f"loses the 4-6 bp periodicity these profiles "
                         f"carry")
    ap.add_argument("--alpha", type=float, default=DEFAULT_ALPHA,
                    help=f"fill opacity (default {DEFAULT_ALPHA})")
    ap.add_argument("--xlim", nargs=2, type=float, metavar=("LO", "HI"),
                    help="crop the distance axis")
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
    if args.bandwidth <= 0:
        ap.error("--bandwidth must be positive")
    labels = C.split_list(args.labels, "labels", len(args.txt), ap)
    raw = C.split_list(args.colours, "colours", len(args.txt), ap)
    try:
        colours = [C.check_colour(c, f"colour {i + 1}")
                   for i, c in enumerate(raw)]
    except argparse.ArgumentTypeError as exc:
        ap.error(str(exc))

    info = overlay(args.txt, args.out, labels=labels, colours=colours,
                   bandwidth=args.bandwidth, alpha=args.alpha,
                   scale=args.scale, xlim=args.xlim, title=args.title,
                   xlabel=args.xlabel, ylabel=args.ylabel,
                   also_png=not args.no_png, force=args.force)

    print(f"wrote {args.out}" + ("" if args.no_png else
                                 f" and {args.out.with_suffix('.png')}"))
    print(f"  counts: {info['counts_path']}")
    print(f"  bandwidth: {args.bandwidth:g} bp")
    if args.bandwidth > MERGE_WARNING_BANDWIDTH:
        print(f"  note: at {args.bandwidth:g} bp the kernel is wider than "
              f"the 4-6 bp spacing between adjacent peaks in these "
              f"profiles, so neighbouring peaks will merge into one hill")
    for lab, total, head in zip(info["labels"], info["totals"], info["headers"]):
        print(f"  {lab:<16} {total:,.0f} {head.get('unit', 'counts')}")


if __name__ == "__main__":
    main()
