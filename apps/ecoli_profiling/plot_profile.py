#!/usr/bin/env python3
"""Plot an insertion profile, per unique molecule or per read.

    python3 plot_profile.py --tsv out/sample.molecules.tsv --unit molecules \\
        --ref genome.fasta --guide ACGT... --out profile.png

`--unit molecules` gives every founding molecule one vote, which is what the
assay actually measured; `--unit reads` weights each molecule by how many times
it was sequenced, which is what the old gnuplot script showed and what PCR
duplication distorts. On IF3A the difference is dramatic -- 2,381 junction
reads collapse to 53 molecules, a 97.8% duplication rate -- so a read-weighted
profile there is largely a picture of one well-amplified molecule.

The companion `plot_profile.sh` reads column positions out of the old TSV and
is kept only for existing scripts. It cannot do either unit, because the old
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


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tsv", required=True, type=Path,
                    help="a .molecules.tsv (or .reads.tsv) from the mapper")
    ap.add_argument("--unit", choices=["molecules", "reads"], default="molecules")
    ap.add_argument("--bin", type=int, default=1000, help="bp per bin (default 1000)")
    ap.add_argument("--ref", type=Path, help="genome FASTA, to set the x range")
    ap.add_argument("--guide", help="guide sequence or a file holding it, to mark the target")
    ap.add_argument("--contig", help="restrict to one contig")
    ap.add_argument("--fraction", action="store_true",
                    help="plot each bin as a fraction of the total")
    ap.add_argument("--zoom", type=int, help="plot only +/- this many bp around the guide")
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args(argv)

    rows = load_rows(args.tsv)
    if not rows:
        sys.exit(f"error: no rows in {args.tsv}")
    entries = weights(rows, args.unit)
    if args.contig:
        entries = [e for e in entries if e[0] == args.contig]
    if not entries:
        sys.exit("error: nothing to plot")

    lengths = genome_lengths(args.ref)
    contig = args.contig or collections.Counter(e[0] for e in entries).most_common(1)[0][0]
    entries = [e for e in entries if e[0] == contig]

    anchor = None
    if args.guide:
        guide = args.guide
        if Path(guide).exists():
            guide = Path(guide).read_text().split()[0]
        if args.ref:
            sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
            from core import targeting
            genome = {}
            name = None
            parts: List[str] = []
            with args.ref.open() as fh:
                for line in fh:
                    if line.startswith(">"):
                        if name:
                            genome[name] = "".join(parts)
                        name, parts = line[1:].split()[0], []
                    else:
                        parts.append(line.strip())
            if name:
                genome[name] = "".join(parts)
            hits = targeting.find_anchors(guide, genome)
            anchor = next((h for h in hits if h.ref == contig), None)

    total = sum(w for _r, _p, _s, w in entries) or 1
    plus: collections.Counter = collections.Counter()
    minus: collections.Counter = collections.Counter()
    for _ref, pos, strand, w in entries:
        (minus if strand == "-" else plus)[(pos // args.bin) * args.bin] += w

    lo, hi = 0, lengths.get(contig) or max(p for _r, p, _s, _w in entries) + args.bin
    if args.zoom and anchor is not None:
        lo = max(0, anchor.frame_start - args.zoom)
        hi = anchor.frame_start + args.zoom

    scale = (1.0 / total) if args.fraction else 1.0
    fig, ax = plt.subplots(figsize=(14, 4.5))
    width = args.bin * 0.42
    for counter, colour, label in ((plus, "#1f6feb", "+ strand"),
                                   (minus, "#d1242f", "- strand")):
        xs = [b for b in sorted(counter) if lo <= b <= hi]
        if not xs:
            continue
        offset = -width / 2 if counter is plus else width / 2
        ax.bar([x + offset for x in xs], [counter[x] * scale for x in xs],
               width=width, color=colour, label=label, linewidth=0)

    if anchor is not None and lo <= anchor.frame_start <= hi:
        ax.axvline(anchor.frame_start, color="#8250df", linestyle="--",
                   linewidth=1.2, label="guide target")

    unit_label = "unique molecules" if args.unit == "molecules" else "reads"
    ax.set_xlabel(f"position on {contig} (bp)")
    ax.set_ylabel(f"fraction of {unit_label}" if args.fraction else unit_label)
    ax.set_title(f"{args.tsv.stem} - {total:,} {unit_label}, {args.bin} bp bins")
    ax.set_xlim(lo, hi)
    ax.legend(frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(args.out, dpi=150)
    print(f"{total:,} {unit_label} over {len(plus) + len(minus)} bins -> {args.out}")


if __name__ == "__main__":
    main()
