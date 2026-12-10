#!/usr/bin/env python3
"""Show the reads behind each unique molecule, with both fragment ends.

`map_junction_insertions.py` reports per molecule, not per read, because a
molecule amplified forty times is one integration event and counting it forty
times inflates every number downstream. The collapse that makes that possible
is invisible in the output: `molecules.tsv` gives one row per molecule and a
read count, and `reads.tsv` gives one row per read with no indication of which
molecule it ended up in. When a duplication rate looks wrong, or a site's
molecule count seems too low for its read pile, there is nothing to look at.

This script puts the two back together. For every molecule it prints the reads
that formed it and, for each, both ends of the fragment: the insertion
boundary and the Tn5 cut site. That is what makes the collapse checkable by
eye:

* reads of one molecule must share the Tn5 cut site exactly -- it is the
  random end, and agreeing on it is the whole basis for calling them
  duplicates. A molecule whose reads disagree there is a bug.
* their insertion boundaries may differ by a base or two. That is the
  microhomology smear `MOLECULE_WINDOW` exists to absorb, and the spread
  column shows how much of the window each molecule actually used.
* a molecule whose reads all carry the same fragment length is a PCR
  duplicate stack; varied lengths at one insertion with different cut sites
  are independent molecules, which is the distinction the assay rests on.

It reads the pipeline's own `reads.tsv` and applies the pipeline's own
`collapse_members`, so what it shows is what the run did, not a
reconstruction that might disagree with it.

Usage
-----
    python3 inspect_molecules.py --reads out/sample.reads.tsv
    python3 inspect_molecules.py --reads out/sample.reads.tsv --at 1442149
    python3 inspect_molecules.py --reads out/sample.reads.tsv --tsv spans.tsv

With no filter it prints every molecule, busiest first, which on a real
library is long -- `--top` and `--min-reads` are the usual way in.
"""

from __future__ import annotations

import argparse
import csv
import statistics
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

try:                                              # script or module
    from apps.ecoli_profiling import molecules as M
except ImportError:                               # pragma: no cover
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from apps.ecoli_profiling import molecules as M


SPAN_HEADER = ["molecule_id", "ref", "mol_ins0", "strand", "cut_site",
               "mol_reads", "read_id", "read_ins0", "read_distal0",
               "frag_len", "offset_from_mol", "mate", "mapq", "donor_coord"]


def read_calls(path: Path) -> List[M.PairCall]:
    """Rebuild the junction calls from a run's `reads.tsv`.

    Only junction rows carry a molecule, so the rest are dropped here rather
    than being silently ignored by the collapse later.
    """
    calls: List[M.PairCall] = []
    with path.open(newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        missing = {"read_id", "class", "ref", "ins0", "strand", "distal0"} - \
                  set(reader.fieldnames or ())
        if missing:
            raise SystemExit(
                f"error: {path} is missing column(s) {sorted(missing)}. "
                f"This wants the reads.tsv written by "
                f"map_junction_insertions.py.")
        for row in reader:
            if row["class"] != "junction":
                continue

            def num(key: str) -> Optional[int]:
                value = row.get(key) or ""
                return int(value) if value.strip() else None

            calls.append(M.PairCall(
                name=row["read_id"], cls=row["class"], ref=row["ref"] or None,
                ins0=num("ins0"), strand=row["strand"] or None,
                distal0=num("distal0"), donor_coord=num("donor_coord"),
                mate=row.get("mate", ""), mapq=num("mapq") or 0))
    return calls


def span_rows(groups: Sequence[Tuple[M.Molecule, List[M.PairCall]]]
              ) -> List[list]:
    """One row per read, carrying its molecule's identity alongside it."""
    rows = []
    for index, (mol, reads) in enumerate(groups, start=1):
        for call in sorted(reads, key=lambda c: (c.ins0 or 0, c.name)):
            rows.append([index, mol.ref, mol.ins0, mol.strand, mol.distal0,
                         mol.reads, call.name, call.ins0, call.distal0,
                         call.frag_len, (call.ins0 or 0) - mol.ins0,
                         call.mate, call.mapq, call.donor_coord])
    return rows


def boundary_spread(reads: Sequence[M.PairCall]) -> int:
    """How far apart the insertion boundaries of one molecule's reads sit."""
    coords = [c.ins0 for c in reads if c.ins0 is not None]
    return (max(coords) - min(coords)) if coords else 0


def cut_sites(reads: Sequence[M.PairCall]) -> int:
    """Distinct Tn5 cut sites among a molecule's reads. Must be 1."""
    return len({c.distal0 for c in reads if c.distal0 is not None})


def print_groups(groups: Sequence[Tuple[M.Molecule, List[M.PairCall]]], *,
                 show_reads: bool = True, max_reads: int = 12) -> None:
    for index, (mol, reads) in enumerate(groups, start=1):
        spread = boundary_spread(reads)
        sites = cut_sites(reads)
        flag = "  <-- reads disagree on the cut site" if sites > 1 else ""
        print(f"\nmolecule {index}  {mol.ref}:{mol.ins0} {mol.strand}  "
              f"cut site {mol.distal0}  fragment {mol.frag_len} bp  "
              f"{mol.reads} read{'s' if mol.reads != 1 else ''}  "
              f"boundary spread {spread} bp{flag}")
        if not show_reads:
            continue
        ordered = sorted(reads, key=lambda c: (c.ins0 or 0, c.name))
        for call in ordered[:max_reads]:
            offset = (call.ins0 or 0) - mol.ins0
            print(f"    {call.ins0:>10} .. {call.distal0:<10} "
                  f"{str(call.frag_len) + ' bp':>8}  "
                  f"offset {offset:+d}  {call.mate or '--':<3} "
                  f"mapq {call.mapq:<3} {call.name}")
        if len(ordered) > max_reads:
            print(f"    ... and {len(ordered) - max_reads} more")


def summarise(groups: Sequence[Tuple[M.Molecule, List[M.PairCall]]]) -> None:
    if not groups:
        print("\nno molecules matched", file=sys.stderr)
        return
    reads = [m.reads for m, _ in groups]
    spreads = [boundary_spread(r) for _m, r in groups]
    frags = [m.frag_len for m, _ in groups]
    broken = [i for i, (_m, r) in enumerate(groups, 1) if cut_sites(r) > 1]
    smeared = sum(1 for s in spreads if s > 0)
    print(f"\n{len(groups):,} molecules, {sum(reads):,} reads, "
          f"{sum(reads) / len(groups):.1f} reads per molecule")
    print(f"fragment length: median {int(statistics.median(frags))} bp, "
          f"range {min(frags)}-{max(frags)}")
    print(f"boundary spread: {smeared:,} molecules "
          f"({100 * smeared / len(groups):.1f}%) have reads that disagree "
          f"on the insertion coordinate; widest {max(spreads)} bp")
    if broken:
        print(f"WARNING: {len(broken)} molecule(s) contain more than one Tn5 "
              f"cut site, which the collapse should make impossible: "
              f"{broken[:10]}", file=sys.stderr)


# --------------------------------------------------------------------------
# the pileup
# --------------------------------------------------------------------------

#: Fragments whose insertion lies this far from the centre still count as
#: belonging to the locus when the window is sized. Insertions at one site sit
#: within a few bases of each other, so this is deliberately generous.
LOCUS_RADIUS = 200

#: Tallest figure drawn. 30 in at 150 dpi is 4,500 px, which holds about
#: 1,700 fragments at two and a half pixels each before thinning starts.
MAX_FIGURE_INCHES = 30.0

#: Below this many fragments at a locus, trimming the outermost few percent
#: would throw away real data rather than an outlier, so the window takes
#: their full extent instead.
MIN_FOR_TRIMMING = 20

PLUS_COLOUR = "#1f6feb"
MINUS_COLOUR = "#d1242f"
GUIDE_COLOUR = "#8250df"
INSERTION_COLOUR = "#1a1a1a"


def pack_lanes(spans: Sequence[Tuple[int, int, object]], gap: int
               ) -> List[Tuple[int, int, int, object]]:
    """Stack fragments into rows so none overlaps another in its row.

    The ordinary pileup layout: walk the fragments left to right and drop each
    into the first row whose last fragment ended far enough back. Rows are
    reused, so the height of the stack is the real depth at the busiest point
    rather than one row per fragment.

    Spans are consumed in the order given, not re-sorted: at a target site
    every fragment overlaps every other and no row can be reused, so the
    order the caller chooses is the only thing that makes the picture legible.
    """
    ends: List[int] = []
    placed: List[Tuple[int, int, int, object]] = []
    for lo, hi, payload in spans:          # caller decides the order
        for row, end in enumerate(ends):
            if lo > end + gap:
                ends[row] = hi
                placed.append((row, lo, hi, payload))
                break
        else:
            ends.append(hi)
            placed.append((len(ends) - 1, lo, hi, payload))
    return placed


def pileup_spans(groups: Sequence[Tuple[M.Molecule, List[M.PairCall]]],
                 unit: str) -> List[Tuple[int, int, object]]:
    """One span per molecule, or one per read.

    `molecules` draws the founding events, which is what the assay measured.
    `reads` draws every sequenced copy, so a well-amplified molecule becomes a
    visibly thick stack -- the picture PCR duplication actually makes.
    """
    spans = []
    for mol, reads in groups:
        if unit == "reads":
            for call in reads:
                if call.ins0 is None or call.distal0 is None:
                    continue
                spans.append((min(call.ins0, call.distal0),
                              max(call.ins0, call.distal0),
                              (call.ins0, mol.strand, 1)))
        else:
            spans.append((min(mol.ins0, mol.distal0),
                          max(mol.ins0, mol.distal0),
                          (mol.ins0, mol.strand, mol.reads)))
    return spans


def plot_pileup(groups, out: Path, *, unit: str = "molecules",
                centre: Optional[int] = None, span: int = 0,
                gap: int = 2, max_rows: int = 1700,
                anchor=None, contig: str = "", title: str = "") -> dict:
    """Draw mapped fragments stacked at a locus, insertion end marked.

    Each fragment runs from its insertion boundary to its Tn5 cut site, which
    are the two ends the pipeline records. The insertion end carries a dot and
    the cut end does not, because only one of them is biology: the cut site is
    where the transposase happened to land and is the random end the
    duplicate-collapse keys on.

    `span` of 0, the default, sizes the window from the fragments themselves.
    Pass a number only to force a plain symmetric window; it will clip the
    longer strand, because fragments run away from the insertion in one
    direction and that direction is the strand.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection

    spans = pileup_spans(groups, unit)
    if not spans:
        raise SystemExit("error: nothing to plot")

    if centre is None:                       # the busiest insertion
        weight: Dict[int, int] = {}
        for mol, _reads in groups:
            weight[mol.ins0] = weight.get(mol.ins0, 0) + mol.reads
        centre = max(weight, key=lambda k: weight[k])

    # The window cannot be centred on the insertion. Fragments run away from
    # it in one direction only -- the direction is the strand -- so a
    # symmetric window gives each strand half the width and clips the long
    # tail of whichever strand dominates. Take the extent of the fragments at
    # this locus instead, trimming the outermost few percent so one chimeric
    # pair cannot stretch the axis across the chromosome. An explicit --span
    # still gets the plain symmetric window.
    if span > 0:
        lo, hi = centre - span // 2, centre + span // 2
    else:
        local = [t for t in spans if abs(t[2][0] - centre) <= LOCUS_RADIUS]
        if not local:
            local = spans
        los = sorted(t[0] for t in local)
        his = sorted(t[1] for t in local)
        if len(local) < MIN_FOR_TRIMMING:
            # Too few to call anything an outlier: show them all.
            lo, hi = los[0], his[-1]
        else:
            lo = los[int(0.02 * (len(los) - 1))]
            hi = his[int(0.98 * (len(his) - 1))]
        pad = max(20, int(0.04 * (hi - lo)))
        lo, hi = lo - pad, hi + pad
        span = hi - lo
    # Draw only fragments that fit the window end to end. A fragment running
    # off the edge is worse than one left out: the cut end looks like a Tn5
    # cut at the window boundary, which is exactly the measurement the plot
    # is for. The count of what was dropped goes in the title.
    touching = [t for t in spans if t[1] >= lo and t[0] <= hi]
    visible = [t for t in touching if t[0] >= lo and t[1] <= hi]
    overflowing = len(touching) - len(visible)
    if not visible:
        raise SystemExit(
            f"error: no fragment fits whole within {span} bp of {centre}")

    # Group the strands: they fan in opposite directions from the insertion,
    # so interleaving them hides the symmetry that says the call is real.
    visible.sort(key=lambda t: (t[2][1] or "", t[0], t[1]))

    # Too deep to draw. Thin it evenly rather than cutting the stack off at a
    # row index -- the rows are strand-sorted, so truncating would silently
    # delete one whole strand.
    total = len(visible)
    if total > max_rows:
        step = (total + max_rows - 1) // max_rows
        visible = visible[::step]

    placed = pack_lanes(visible, gap)
    rows = max(r for r, _l, _h, _p in placed) + 1
    shown = placed
    clipped = total - len(visible)

    # Grow the figure with the stack rather than dropping rows out of it. At
    # 150 dpi this keeps roughly two and a half pixels per fragment, which is
    # enough for a line and a marker, so a thousand-deep pileup is drawn whole
    # instead of being sampled down to something that fits a screen.
    drawn_rows = min(rows, max_rows)
    height = max(2.5, min(MAX_FIGURE_INCHES, 0.8 + 0.017 * drawn_rows))
    fig, ax = plt.subplots(figsize=(14, height))
    # thin lines once the rows are tightly packed, or they merge into a block
    per_row = (height - 0.8) / max(drawn_rows, 1)
    base_lw = 1.1 if per_row > 0.012 else 0.7

    segments, colours, widths = [], [], []
    marks_x, marks_y, mark_colours = [], [], []
    for row, flo, fhi, payload in shown:
        ins0, strand, reads = payload
        colour = PLUS_COLOUR if strand == "+" else MINUS_COLOUR
        segments.append([(flo, row), (fhi, row)])
        colours.append(colour)
        # a molecule sequenced many times is drawn heavier, so a duplicate
        # stack reads as weight even when only the molecules are drawn
        widths.append(base_lw if unit == "reads" else
                      min(4.0, base_lw + 0.9 * (reads ** 0.5 - 1)))
        marks_x.append(ins0)
        marks_y.append(row)
        mark_colours.append(colour)

    ax.add_collection(LineCollection(segments, colors=colours,
                                     linewidths=widths, capstyle="butt"))
    ax.scatter(marks_x, marks_y, s=9, c=mark_colours, zorder=3,
               edgecolors=INSERTION_COLOUR, linewidths=0.3)

    # Only claim a guide target when it is actually inside the window; the
    # busiest site is often nowhere near it, and a legend entry for a line
    # that is off-screen reads as "the target is here somewhere".
    guide_in_view = (anchor is not None
                     and lo <= anchor.frame_start <= hi)
    if guide_in_view:
        ax.axvline(anchor.frame_start, color=GUIDE_COLOUR, linestyle="--",
                   linewidth=1.2, zorder=4)

    ax.set_xlim(lo, hi)
    ax.set_ylim(-1, min(rows, max_rows))
    ax.set_xlabel(f"position on {contig} (bp)" if contig else "position (bp)")
    ax.set_ylabel(f"stacked {unit}")
    ax.set_yticks([])
    ax.spines[["top", "right", "left"]].set_visible(False)

    handles = [plt.Line2D([], [], color=PLUS_COLOUR, lw=2, label="+ strand"),
               plt.Line2D([], [], color=MINUS_COLOUR, lw=2, label="- strand"),
               plt.Line2D([], [], color=INSERTION_COLOUR, lw=0, marker="o",
                          markersize=4, label="insertion end")]
    if guide_in_view:
        handles.append(plt.Line2D([], [], color=GUIDE_COLOUR, ls="--",
                                  label="guide target"))
    ax.legend(handles=handles, loc="upper right", frameon=False, fontsize=8)

    head = title or f"{total:,} {unit} at {contig}:{centre}"
    extra = []
    if clipped > 0:
        extra.append(f"thinned to every "
                     f"{(total + max_rows - 1) // max_rows}th")
    if overflowing:
        extra.append(f"{overflowing:,} wider than the window")
    if extra:
        head += "  (" + ", ".join(extra) + ")"
    ax.set_title(head)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)
    return {"centre": centre, "lo": lo, "hi": hi, "drawn": len(shown),
            "rows": rows, "clipped": max(clipped, 0), "visible": total,
            "span": span, "guide_in_view": bool(guide_in_view),
            "overflowing": overflowing}


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(
        description="Show the reads behind each unique molecule, with both "
                    "fragment ends.")
    ap.add_argument("--reads", type=Path, required=True,
                    help="a run's <stem>.reads.tsv")
    ap.add_argument("--window", type=int, default=M.MOLECULE_WINDOW,
                    help=f"boundary-merge window, as the pipeline uses "
                         f"(default {M.MOLECULE_WINDOW}; 0 keeps coordinates "
                         f"exact)")
    ap.add_argument("--at", type=int, default=None,
                    help="only molecules whose insertion is near this "
                         "coordinate")
    ap.add_argument("--near", type=int, default=500,
                    help="how near --at counts as near (default 500)")
    ap.add_argument("--ref", default=None, help="only this contig")
    ap.add_argument("--min-reads", type=int, default=1,
                    help="only molecules with at least this many reads")
    ap.add_argument("--top", type=int, default=None,
                    help="only the N molecules with the most reads")
    ap.add_argument("--max-reads-shown", type=int, default=12,
                    help="reads listed per molecule (default 12)")
    ap.add_argument("--counts-only", action="store_true",
                    help="one line per molecule, no read listing")
    ap.add_argument("--tsv", type=Path, default=None,
                    help="also write one row per read to this file")
    ap.add_argument("--out", type=Path, default=None,
                    help="pileup PNG (default: <reads>.pileup.png beside the "
                         "input)")
    ap.add_argument("--no-plot", action="store_true",
                    help="skip the pileup and print only")
    ap.add_argument("--list", action="store_true",
                    help="also print the per-molecule read listing")
    ap.add_argument("--unit", choices=("molecules", "reads"),
                    default="molecules",
                    help="one row per founding molecule (default) or one per "
                         "sequenced read")
    ap.add_argument("--span", type=int, default=0,
                    help="width of the plotted window in bp (default: from "
                         "the fragment lengths)")
    ap.add_argument("--max-rows", type=int, default=1700,
                    help="deepest stack drawn; past this the pileup is "
                         "thinned evenly (default 1700, which fills the "
                         "tallest figure drawn)")
    ap.add_argument("--gap", type=int, default=2,
                    help="bp that must separate two fragments sharing a row")
    ap.add_argument("--guide", default=None,
                    help="guide sequence or file, to mark the target")
    ap.add_argument("--genome", type=Path, default=None,
                    help="genome FASTA, needed with --guide")
    args = ap.parse_args(argv)

    if not args.reads.exists():
        sys.exit(f"error: no such file: {args.reads}")

    calls = read_calls(args.reads)
    if not calls:
        sys.exit(f"error: no junction reads in {args.reads}")
    groups = M.collapse_members(calls, window=args.window)

    if args.ref:
        groups = [g for g in groups if g[0].ref == args.ref]
    if args.at is not None:
        groups = [g for g in groups if abs(g[0].ins0 - args.at) <= args.near]
    groups = [g for g in groups if g[0].reads >= args.min_reads]
    groups.sort(key=lambda g: (-g[0].reads, g[0].ref, g[0].ins0))
    if args.top:
        groups = groups[:args.top]

    if not groups:
        sys.exit("error: no molecules matched the filters")

    print(f"{args.reads.name}: {len(calls):,} junction reads")
    if args.list:
        print_groups(groups, show_reads=not args.counts_only,
                     max_reads=args.max_reads_shown)
    summarise(groups)

    if args.tsv:
        with args.tsv.open("w", newline="") as fh:
            writer = csv.writer(fh, delimiter="\t")
            writer.writerow(SPAN_HEADER)
            writer.writerows(span_rows(groups))
        print(f"per-read table: {args.tsv}")

    if not args.no_plot:
        out = args.out or args.reads.with_suffix("").with_suffix(".pileup.png")
        contig = groups[0][0].ref or ""
        anchor = None
        if args.guide and args.genome:
            sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
            from apps.ecoli_profiling.plot_profile import guide_anchor
            anchor = guide_anchor(args.guide, args.genome, contig)
        info = plot_pileup(groups, out, unit=args.unit, centre=args.at,
                           span=args.span, gap=args.gap,
                           max_rows=args.max_rows, anchor=anchor,
                           contig=contig)
        note = (f", thinned from {info['visible']:,}"
                if info["clipped"] else "")
        if info["overflowing"]:
            note += f", {info['overflowing']:,} too wide to fit"
        print(f"pileup: {info['drawn']:,} {args.unit} in "
              f"{contig}:{info['lo']}-{info['hi']} "
              f"({info['span']:,} bp window{note}) -> {out}")


if __name__ == "__main__":
    main()
