#!/usr/bin/env python3
"""Plot an insertion profile, per unique molecule, per read, or both at once.

    python3 plot_profile.py --tsv out/sample.molecules.tsv --unit both \\
        --ref genome.fasta --guide ACGT... --out profile.png

`--unit molecules` gives every founding molecule one vote, which is what the
assay actually measured; `--unit reads` weights each molecule by how many times
it was sequenced, which is what the old gnuplot script showed and what PCR
duplication distorts. On IF3A the difference is dramatic -- 2,381 junction
reads collapse to 53 molecules, a 97.8% duplication rate -- so a read-weighted
profile there is largely a picture of one well-amplified molecule.

`--unit both` draws them together: reads as bars against the left axis,
molecules as a step line against the right axis. The two axes are not scaled
independently. The right axis is divided by the library's overall reads per
molecule, so a bin amplified exactly as hard as the library average puts the
line level with the bar. Where the line sits *below* the bar, that locus is
over-amplified relative to the rest of the library; where it rises *above*, it
is under-amplified. Reading a twin-axis plot otherwise -- comparing the two
curves' heights as if they shared a scale -- means nothing, which is why the
scaling is fixed here rather than left to matplotlib.

Strands are drawn separately for a single unit and pooled for `both`, because
four series on two axes is unreadable.

The companion `plot_profile.sh` reads column positions out of the old TSV and
is kept only for existing scripts. It cannot do any of this, because the old
output had no notion of a molecule.
"""

from __future__ import annotations

import argparse
import collections
import csv
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402

PLUS_COLOUR = "#1f6feb"
MINUS_COLOUR = "#d1242f"
READS_COLOUR = "#8c8f94"
MOLECULES_COLOUR = "#1f6feb"
GUIDE_COLOUR = "#8250df"


def load_rows(path: Path) -> List[dict]:
    with path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def weights(rows: List[dict], unit: str) -> List[Tuple[str, int, str, int]]:
    """`(ref, ins0, strand, weight)` with one vote per molecule or per read."""
    out = []
    for row in rows:
        if not row.get("ins0"):
            continue
        reads = int(row.get("reads") or 1)
        out.append((row.get("ref", ""), int(row["ins0"]), row.get("strand", "+"),
                    reads if unit == "reads" else 1))
    return out


def genome_lengths(path: Optional[Path]) -> Dict[str, int]:
    if path is None:
        return {}
    out: Dict[str, int] = {}
    name = None
    with path.open() as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                out[name] = 0
            elif name is not None:
                out[name] += len(line.strip())
    return out


def read_genome(path: Path) -> Dict[str, str]:
    genome: Dict[str, str] = {}
    name = None
    parts: List[str] = []
    with path.open() as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    genome[name] = "".join(parts)
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name:
        genome[name] = "".join(parts)
    return genome


def guide_anchor(guide: Optional[str], ref: Optional[Path], contig: str):
    """Where the guide matches `contig`, or None."""
    if not guide or ref is None:
        return None
    text = guide
    if Path(text).exists():
        text = Path(text).read_text().split()[0]
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from core import targeting
    hits = targeting.find_anchors(text, read_genome(ref))
    return next((h for h in hits if h.ref == contig), None)


def pick_contig(rows: List[dict], contig: Optional[str]) -> str:
    if contig:
        return contig
    counts = collections.Counter(r.get("ref", "") for r in rows if r.get("ins0"))
    if not counts:
        sys.exit("error: nothing to plot")
    return counts.most_common(1)[0][0]


def _axis_range(entries, lengths, contig, bin_size, anchor, zoom):
    lo, hi = 0, lengths.get(contig) or max(p for _r, p, _s, _w in entries) + bin_size
    if zoom and anchor is not None:
        lo = max(0, anchor.frame_start - zoom)
        hi = anchor.frame_start + zoom
    return lo, hi


def _mark_guide(ax, anchor, lo, hi):
    if anchor is not None and lo <= anchor.frame_start <= hi:
        ax.axvline(anchor.frame_start, color=GUIDE_COLOUR, linestyle="--",
                   linewidth=1.2, label="guide target")


def plot_single(rows, out, *, unit, bin_size, lengths, anchor, contig,
                fraction, zoom, title):
    entries = [e for e in weights(rows, unit) if e[0] == contig]
    if not entries:
        sys.exit("error: nothing to plot")
    total = sum(w for _r, _p, _s, w in entries) or 1
    plus: collections.Counter = collections.Counter()
    minus: collections.Counter = collections.Counter()
    for _ref, pos, strand, w in entries:
        (minus if strand == "-" else plus)[(pos // bin_size) * bin_size] += w

    lo, hi = _axis_range(entries, lengths, contig, bin_size, anchor, zoom)
    scale = (1.0 / total) if fraction else 1.0
    fig, ax = plt.subplots(figsize=(14, 4.5))
    width = bin_size * 0.42
    for counter, colour, label in ((plus, PLUS_COLOUR, "+ strand"),
                                   (minus, MINUS_COLOUR, "- strand")):
        xs = [b for b in sorted(counter) if lo <= b <= hi]
        if not xs:
            continue
        offset = -width / 2 if counter is plus else width / 2
        ax.bar([x + offset for x in xs], [counter[x] * scale for x in xs],
               width=width, color=colour, label=label, linewidth=0)

    _mark_guide(ax, anchor, lo, hi)
    unit_label = "unique molecules" if unit == "molecules" else "reads"
    ax.set_xlabel(f"position on {contig} (bp)")
    ax.set_ylabel(f"fraction of {unit_label}" if fraction else unit_label)
    ax.set_title(title or f"{out.stem} - {total:,} {unit_label}, {bin_size} bp bins")
    ax.set_xlim(lo, hi)
    ax.legend(frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)
    return f"{total:,} {unit_label} over {len(plus) + len(minus)} bins"


def plot_both(rows, out, *, bin_size, lengths, anchor, contig, zoom, title):
    """Reads as bars on the left axis, molecules as a step on the right.

    The right axis is the left axis divided by the library's reads per
    molecule, so equal heights mean average amplification. See the module
    docstring.
    """
    entries = [e for e in weights(rows, "reads") if e[0] == contig]
    if not entries:
        sys.exit("error: nothing to plot")
    reads: collections.Counter = collections.Counter()
    mols: collections.Counter = collections.Counter()
    for _ref, pos, _strand, w in entries:
        b = (pos // bin_size) * bin_size
        reads[b] += w
        mols[b] += 1
    total_reads = sum(reads.values())
    total_mols = sum(mols.values())
    ratio = total_reads / total_mols if total_mols else 1.0

    lo, hi = _axis_range(entries, lengths, contig, bin_size, anchor, zoom)
    # Every bin in range, empty ones included, so the step line returns to
    # zero between peaks instead of drawing a plateau across empty genome.
    first = (int(lo) // bin_size) * bin_size
    xs = list(range(first, int(hi) + bin_size, bin_size))
    occupied = [x for x in xs if reads[x]]

    fig, ax = plt.subplots(figsize=(14, 4.5))
    ax.bar(occupied, [reads[x] for x in occupied], width=bin_size * 0.85,
           color=READS_COLOUR, linewidth=0, label="reads (left)")

    ax2 = ax.twinx()
    ax2.step([x + bin_size / 2 for x in xs], [mols[x] for x in xs],
             where="mid", color=MOLECULES_COLOUR, linewidth=1.2,
             label="unique molecules (right)")

    _mark_guide(ax, anchor, lo, hi)

    top = max((reads[x] for x in occupied), default=1)
    mol_top = max((mols[x] for x in occupied), default=1)
    # Lock the axes together at the library's average duplication, then make
    # sure neither series is clipped.
    left_top = max(top, mol_top * ratio) * 1.08
    ax.set_ylim(0, left_top)
    ax2.set_ylim(0, left_top / ratio)

    ax.set_xlabel(f"position on {contig} (bp)")
    ax.set_ylabel("reads", color=READS_COLOUR)
    ax2.set_ylabel("unique molecules", color=MOLECULES_COLOUR)
    ax.tick_params(axis="y", colors=READS_COLOUR)
    ax2.tick_params(axis="y", colors=MOLECULES_COLOUR)
    ax.set_title(title or
                 f"{out.stem} - {total_reads:,} reads / {total_mols:,} molecules, "
                 f"{bin_size} bp bins (axes locked at {ratio:.1f} reads/molecule)")
    ax.set_xlim(lo, hi)
    ax.spines[["top"]].set_visible(False)
    ax2.spines[["top"]].set_visible(False)
    handles, labels = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(handles + h2, labels + l2, frameon=False, loc="upper left")
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)
    return (f"{total_reads:,} reads / {total_mols:,} molecules over "
            f"{len(occupied)} bins, {ratio:.1f} reads per molecule")


def plot_tsv(tsv: Path, out: Path, *, unit: str = "both", bin_size: int = 20000,
             ref: Optional[Path] = None, guide: Optional[str] = None,
             contig: Optional[str] = None, fraction: bool = False,
             zoom: Optional[int] = None, title: Optional[str] = None) -> str:
    """Plot a molecules TSV. Returns a one-line summary. Used by the mapper."""
    rows = load_rows(tsv)
    if not rows:
        raise ValueError(f"no rows in {tsv}")
    chosen = pick_contig(rows, contig)
    anchor = guide_anchor(guide, ref, chosen)
    lengths = genome_lengths(ref)
    if unit == "both":
        return plot_both(rows, out, bin_size=bin_size, lengths=lengths,
                         anchor=anchor, contig=chosen, zoom=zoom, title=title)
    return plot_single(rows, out, unit=unit, bin_size=bin_size, lengths=lengths,
                       anchor=anchor, contig=chosen, fraction=fraction,
                       zoom=zoom, title=title)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tsv", required=True, type=Path,
                    help="a .molecules.tsv (or .reads.tsv) from the mapper")
    ap.add_argument("--unit", choices=["molecules", "reads", "both"], default="both",
                    help="both (default) draws reads and molecules on twin axes")
    ap.add_argument("--bin", type=int, default=20000, help="bp per bin (default 20000)")
    ap.add_argument("--ref", type=Path, help="genome FASTA, to set the x range")
    ap.add_argument("--guide", help="guide sequence or a file holding it, to mark the target")
    ap.add_argument("--contig", help="restrict to one contig")
    ap.add_argument("--fraction", action="store_true",
                    help="plot each bin as a fraction of the total (single unit only)")
    ap.add_argument("--zoom", type=int, help="plot only +/- this many bp around the guide")
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args(argv)

    if args.fraction and args.unit == "both":
        sys.exit("error: --fraction needs a single --unit, since the two axes "
                 "are locked to each other")
    try:
        summary = plot_tsv(args.tsv, args.out, unit=args.unit, bin_size=args.bin,
                           ref=args.ref, guide=args.guide, contig=args.contig,
                           fraction=args.fraction, zoom=args.zoom)
    except ValueError as exc:
        sys.exit(f"error: {exc}")
    print(f"{summary} -> {args.out}")


if __name__ == "__main__":
    main()
