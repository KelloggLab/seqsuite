#!/usr/bin/env python3
"""Plot where the element went, from a mapper TSV.

    python3 plot_profile.py --tsv out/sample.molecules.tsv \\
        --ref genome.fa --guide GTTTCA... --out profile.png

There is no unit to choose: the table says what one row is. `.molecules.tsv`
holds one founding molecule per row, which is what the assay measured, and
`.reads.tsv` one sequenced read per row. A molecules table carries no read
count beside each row -- read depth is not a property of a de-duplicated
event -- so there is nothing to weight by, and the axis is labelled from the
table rather than from a flag that could disagree with it.

Strands are drawn separately, because a CAST integrates in one orientation
relative to its target and the split is the evidence for it.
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


def table_unit(rows: List[dict]) -> str:
    """What one row of this table is: "reads" or "unique molecules".

    The table decides, not a flag. `.reads.tsv` has a `read_id` and one row per
    read; `.molecules.tsv` has one row per founding molecule and no read count
    beside it, so there is nothing to weight by and nothing to choose.
    """
    return "reads" if rows and "read_id" in rows[0] else "unique molecules"


def weights(rows: List[dict]) -> List[Tuple[str, int, str, int]]:
    """`(ref, ins0, strand, 1)` -- one vote per row, whatever a row is."""
    out = []
    for row in rows:
        if not row.get("ins0"):
            continue
        out.append((row.get("ref", ""), int(row["ins0"]),
                    row.get("strand", "+"), 1))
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
    entries = [e for e in weights(rows) if e[0] == contig]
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
    unit_label = unit        # already the words, from table_unit()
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


def plot_tsv(tsv: Path, out: Path, *, bin_size: int = 20000,
             ref: Optional[Path] = None, guide: Optional[str] = None,
             contig: Optional[str] = None, fraction: bool = False,
             zoom: Optional[int] = None, title: Optional[str] = None) -> str:
    """Plot a mapper TSV. Returns a one-line summary. Used by the mapper."""
    rows = load_rows(tsv)
    if not rows:
        raise ValueError(f"no rows in {tsv}")
    chosen = pick_contig(rows, contig)
    anchor = guide_anchor(guide, ref, chosen)
    lengths = genome_lengths(ref)
    return plot_single(rows, out, unit=table_unit(rows), bin_size=bin_size,
                       lengths=lengths, anchor=anchor, contig=chosen,
                       fraction=fraction, zoom=zoom, title=title)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tsv", required=True, type=Path,
                    help="a .molecules.tsv (or .reads.tsv) from the mapper")
    ap.add_argument("--bin", type=int, default=20000, help="bp per bin (default 20000)")
    ap.add_argument("--ref", type=Path, help="genome FASTA, to set the x range")
    ap.add_argument("--guide", help="guide sequence or a file holding it, to mark the target")
    ap.add_argument("--contig", help="restrict to one contig")
    ap.add_argument("--fraction", action="store_true",
                    help="plot each bin as a fraction of the total")
    ap.add_argument("--zoom", type=int, help="plot only +/- this many bp around the guide")
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args(argv)

    try:
        summary = plot_tsv(args.tsv, args.out, bin_size=args.bin,
                           ref=args.ref, guide=args.guide, contig=args.contig,
                           fraction=args.fraction, zoom=args.zoom)
    except ValueError as exc:
        sys.exit(f"error: {exc}")
    print(f"{summary} -> {args.out}")


if __name__ == "__main__":
    main()
