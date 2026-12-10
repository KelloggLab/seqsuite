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

    print(f"{args.reads.name}: {len(calls):,} junction reads")
    print_groups(groups, show_reads=not args.counts_only,
                 max_reads=args.max_reads_shown)
    summarise(groups)

    if args.tsv:
        with args.tsv.open("w", newline="") as fh:
            writer = csv.writer(fh, delimiter="\t")
            writer.writerow(SPAN_HEADER)
            writer.writerows(span_rows(groups))
        print(f"\nper-read table: {args.tsv}")


if __name__ == "__main__":
    main()
