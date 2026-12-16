#!/usr/bin/env python3
"""Convert a donor FASTA to GenBank and mark its transposon ends.

`map_junction_insertions.py` takes the transposon end from the donor's
annotation -- a single-base feature labelled `LE_end` or `RE_end` on the
transferred base -- because the end is a property of the construct and a
read-derived estimate varied by several bases between samples of one plasmid.
A FASTA cannot carry that mark, so a FASTA donor is refused outright. This
script is how a FASTA becomes usable, and how an end gets marked at all.

Three ways to say where the end is, in the order the script prefers them:

1. **Lifted from an annotated relative** (`--lift-from`). The sequence either
   side of each marked base in the reference is located in the target, and the
   mark is placed on the corresponding base. Exact and orientation-aware, and
   it refuses a context that matches more than once -- donor plasmids often
   keep a second copy of an end, and picking the first would mark a base no
   read ever ends on. Lifting the AcCAST mainstock's ends onto the 3,045 bp
   A24 donor puts LE_end at 759 and RE_end at 2968; 2968 is the end that
   donor's library actually reads out through, confirmed independently by its
   junction reads and by a BBDuk control script.

2. **Given outright** (`--le-end`, `--re-end`), the base's coordinate.

3. **Located from a sequence** (`--le-seq`, `--re-seq`), whose last base is
   taken as the transferred one.

What the script will not do is infer the base from an `LE`/`RE` *span*
feature. Which edge of an end repeat is transposed depends only on where base 1
was placed when the map was drawn: on the AcCAST donor the transposon lies
between the ends so LE's outward edge is its lower coordinate (336), while on
the ShCAST donor the numbering starts inside the transposon so LE's outward
edge is its higher one (1708). Both are 210-215 bp features of the same kind.
Asked to annotate a donor carrying only spans, the script reports both
candidate edges and stops.

    # FASTA -> GenBank, ends lifted from an annotated relative
    python3 annotate_donor_ends.py AcDonor_clean.fa \\
        --lift-from 03_acpdonor_mainstock.gb -o AcDonor_clean.gb

    # FASTA -> GenBank, nothing marked
    python3 annotate_donor_ends.py donor.fa -o donor.gb

    # mark an end on a GenBank already in hand, in place
    python3 annotate_donor_ends.py donor.gb --le-end 1708 --re-end 2516
"""

from __future__ import annotations

import argparse
import re
import shutil
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from apps.ecoli_profiling.junction import (END_FEATURE_LABELS,  # noqa: E402
                                           _is_end_label, revcomp)

FASTA_SUFFIXES = (".fa", ".fasta", ".fna", ".fas", ".seq", ".txt")
GENBANK_SUFFIXES = (".gb", ".gbk", ".genbank", ".ape")
#: Bases either side of a marked base used to recognise it in another plasmid.
#: Long enough to be unique in a few-kb donor, short enough to survive the
#: small differences between two constructs that share an end.
LIFT_FLANK = 25


# --------------------------------------------------------------------------
# reading
# --------------------------------------------------------------------------

def read_any(path: Path) -> Tuple[str, str, bool, Dict[str, int], List[str]]:
    """`(name, sequence, circular, end_marks, span_labels)` from any donor.

    Unlike `junction.load_donor` this accepts FASTA: converting one is the
    point. `span_labels` names the LE/RE-shaped features found, so an
    unmarkable donor can be reported usefully instead of just refused.
    """
    suffix = path.suffix.lower()
    if suffix in FASTA_SUFFIXES:
        name, seq = _read_fasta(path)
        return name or path.stem, seq, True, {}, []
    if suffix in GENBANK_SUFFIXES:
        return _read_genbank(path)
    if suffix == ".dna":
        from core.read_snapgene import read_dna
        seq, topology, feats = read_dna(str(path))
        ends, spans = {}, []
        for f in feats:
            if _is_end_label(f.get("name", "")):
                # directional: the arrowhead is the transferred base
                ends[f["name"].strip()] = (int(f["start"])
                                           if f.get("strand") == "-"
                                           else int(f["end"]))
            elif f.get("name", "").strip().upper() in ("LE", "RE") or \
                    f.get("name", "").strip().upper().endswith(("_LE", "_RE")):
                spans.append(f"{f['name']} {f['start']}..{f['end']}")
        return path.stem, seq.upper(), topology == "circular", ends, spans
    sys.exit(f"error: unrecognized donor format {path.suffix!r} for {path}")


def _read_fasta(path: Path) -> Tuple[str, str]:
    name, parts = "", []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if parts:
                break
            name = line[1:].split()[0] if len(line) > 1 else ""
        else:
            parts.append(line.strip())
    seq = "".join(parts).upper()
    if not seq:
        sys.exit(f"error: no sequence found in {path}")
    return name, seq


def _read_genbank(path: Path) -> Tuple[str, str, bool, Dict[str, int], List[str]]:
    seq_parts: List[str] = []
    circular = False
    in_origin = in_features = False
    ends: Dict[str, int] = {}
    spans: List[str] = []
    pending: Optional[str] = None
    for line in path.read_text().splitlines(keepends=True):
        if line.startswith("LOCUS"):
            circular = "circular" in line.lower()
        elif line.startswith("FEATURES"):
            in_features = True
        elif line.startswith("ORIGIN"):
            in_origin, in_features = True, False
        elif line.startswith("//"):
            break
        elif in_origin:
            seq_parts.append("".join(line.split()[1:]))
        elif in_features:
            if line.startswith(" " * 21):
                m = re.search(r'/label="([^"]*)"', line)
                if m and pending:
                    label = m.group(1).strip()
                    if _is_end_label(label):
                        nums = [int(x) for x in re.findall(r"\d+", pending)]
                        if not nums:
                            sys.exit(f"error: {path}: \"{label}\" has no "
                                     f"coordinates in \"{pending}\"")
                        ends[label] = (nums[0]
                                       if "complement" in pending.lower()
                                       else nums[-1])
                    elif label.upper() in ("LE", "RE") or \
                            label.upper().endswith(("_LE", "_RE")):
                        spans.append(f"{label} {pending}")
            elif line.startswith("     ") and line[5:6] != " ":
                parts = line.split(None, 1)
                pending = parts[1].strip() if len(parts) > 1 else None
    seq = "".join(seq_parts).upper()
    if not seq:
        sys.exit(f"error: no ORIGIN sequence found in {path}")
    return path.stem, seq, circular, ends, spans


# --------------------------------------------------------------------------
# finding the end
# --------------------------------------------------------------------------

def lift(ref_seq: str, coord: int, target: str, *, flank: int = LIFT_FLANK,
         circular: bool = True) -> int:
    """Where `ref_seq`'s base `coord` (1-based) sits in `target`.

    Matched by the sequence either side, forward and reverse-complement. A
    context that matches more than once is an error rather than a guess: the
    A24 donor keeps a second copy of its LE, and taking the first hit would
    mark a base no read ends on.
    """
    i = coord - 1
    doubled = ref_seq * 2 if circular else ref_seq
    lo = i - flank
    if lo < 0:
        if not circular:
            raise ValueError(f"base {coord} is within {flank} bp of the start")
        lo += len(ref_seq)
    ctx = doubled[lo:lo + 2 * flank + 1]
    if len(ctx) < 2 * flank + 1:
        raise ValueError(f"base {coord} has less than {flank} bp of context")

    hay = target * 2 if circular else target
    found = []
    for orientation, probe in (("+", ctx), ("-", revcomp(ctx))):
        for m in re.finditer(f"(?={re.escape(probe)})", hay):
            if m.start() >= len(target):
                continue
            off = flank if orientation == "+" else len(probe) - flank - 1
            found.append((m.start() + off) % len(target) + 1)
    found = sorted(set(found))
    if not found:
        raise ValueError(
            f"the {2 * flank + 1} bp around base {coord} is not in the target; "
            "the two constructs may not share this end")
    if len(found) > 1:
        raise ValueError(
            f"the sequence around base {coord} occurs more than once in the "
            f"target, at {found}. Mark the end explicitly with --le-end or "
            "--re-end, or raise --flank until it is unique.")
    return found[0]


def locate(seq: str, probe: str, *, circular: bool = True) -> int:
    """The coordinate of `probe`'s last base in `seq`, which must be unique."""
    probe = probe.strip().upper()
    hay = seq * 2 if circular else seq
    found = []
    for orientation, p in (("+", probe), ("-", revcomp(probe))):
        for m in re.finditer(f"(?={re.escape(p)})", hay):
            if m.start() >= len(seq):
                continue
            off = len(p) - 1 if orientation == "+" else 0
            found.append((m.start() + off) % len(seq) + 1)
    found = sorted(set(found))
    if not found:
        raise ValueError(f"{probe[:30]}... is not in the donor")
    if len(found) > 1:
        raise ValueError(f"{probe[:30]}... occurs more than once, at {found}")
    return found[0]


# --------------------------------------------------------------------------
# writing
# --------------------------------------------------------------------------

#: Bases of the transposon the end feature covers. A one-base feature is about
#: a third of a pixel on a 3 kb map, so SnapGene draws it as a hairline; given
#: a length and a strand it draws as an arrow whose head is the transferred
#: base, which can be checked by eye against the map.
END_FEATURE_LENGTH = 25
#: Red, in the ApE qualifiers SnapGene and Benchling both honour.
MARK_COLOR = "#ff0000"
#: The conserved last bases of a transposon end, read 5'->3' into the backbone.
#: Both CAST donors here terminate in one of these, which is how the strand is
#: inferred: finding it just below the transferred base means the transposon
#: lies below, finding it just above means it lies above.
TERMINAL_MOTIFS = ("TGTACA", "CGTACA")


def _window(seq: str, lo: int, hi: int, circular: bool) -> str:
    """`lo..hi`, 1-based inclusive, wrapping the origin when circular."""
    n = len(seq)
    if 1 <= lo and hi <= n:
        return seq[lo - 1:hi]
    if not circular:
        return ""
    return (seq * 3)[lo - 1 + n:hi + n]


def infer_strand(seq: str, coord: int, circular: bool = True) -> str:
    """Which side of `coord` the transposon lies on, as a feature strand.

    Returns "+" when the transposon lies below the transferred base, so a
    forward feature ends there, and "-" when it lies above, so a complement
    feature begins there. Either way the arrowhead is the transferred base and
    points out of the transposon.

    Decided by the conserved terminal motif, because the alternative -- the
    edge of an annotated end repeat -- carries no such information. Raises when
    the motif is on both sides or neither, rather than picking one.
    """
    below = _window(seq, coord - 5, coord, circular)
    above = _window(seq, coord, coord + 5, circular)
    hits = []
    if below in TERMINAL_MOTIFS:
        hits.append("+")
    if above in TERMINAL_MOTIFS:
        hits.append("-")
    if len(hits) == 1:
        return hits[0]
    seen = f"{below or '?'} below, {above or '?'} above"
    if not hits:
        raise ValueError(
            f"base {coord} is not flanked by a transposon terminus "
            f"({'/'.join(TERMINAL_MOTIFS)}): {seen}. Either the coordinate is "
            "not an end, or this construct terminates differently -- give the "
            "direction with --le-strand/--re-strand (+ if the transposon lies "
            "below the base, - if above).")
    raise ValueError(
        f"base {coord} has a terminus on both sides ({seen}), so which way the "
        "transposon lies cannot be told from the sequence; give it with "
        "--le-strand/--re-strand.")


def _color_lines() -> str:
    return (f'                     /ApEinfo_fwdcolor="{MARK_COLOR}"\n'
            f'                     /ApEinfo_revcolor="{MARK_COLOR}"\n')


def end_location(coord: int, strand: str, seq_len: int, length: int) -> str:
    """The feature's location, with its arrowhead on `coord`."""
    if length <= 1:
        return f"{coord}..{coord}"
    if strand == "-":
        return f"complement({coord}..{min(seq_len, coord + length - 1)})"
    return f"{max(1, coord - length + 1)}..{coord}"


def feature_lines(ends: Dict[str, int], seq: str = "", circular: bool = True,
                  length: int = END_FEATURE_LENGTH,
                  strands: Optional[Dict[str, str]] = None) -> str:
    """One directional feature per end, arrowhead on the transferred base."""
    out = []
    strands = strands or {}
    for label in sorted(ends):
        coord = ends[label]
        strand = strands.get(label) or (
            infer_strand(seq, coord, circular) if seq and length > 1 else "+")
        loc = end_location(coord, strand, len(seq) or coord, length)
        out.append(f"     misc_feature    {loc}\n")
        out.append(f'                     /label="{label}"\n')
        out.append('                     /note="transposon end; the arrowhead '
                   f'is the transferred base, {coord}, which '
                   'map_junction_insertions.py reads"\n')
        out.append(_color_lines())
    return "".join(out)


def _strip_blocks(text: str, label: str) -> str:
    """Remove a feature with exactly this label, and all of its qualifiers."""
    pattern = (r"^     \S+ +[^\n]*\n"
               r'                     /label="' + re.escape(label) + r'"\n'
               r"(?:                     [^\n]*\n)*")
    return re.sub(pattern, "", text, flags=re.MULTILINE)


def write_genbank(path: Path, name: str, seq: str, circular: bool,
                  ends: Dict[str, int],
                  length: int = END_FEATURE_LENGTH,
                  strands: Optional[Dict[str, str]] = None) -> None:
    """A minimal but valid GenBank: LOCUS, the end marks, then ORIGIN."""
    topology = "circular" if circular else "linear"
    with path.open("w") as fh:
        # GenBank fixes these columns: name at 13-28, length right-justified
        # at 30-40, "bp" at 42-43, molecule type at 48-53, topology at 55-63.
        # Biopython warns on a LOCUS line that does not honour them.
        fh.write(f"LOCUS       {name[:16]:<16} {len(seq):>11} bp    "
                 f"{'DNA':<6}  {topology:<8} SYN 01-JAN-1980\n")
        fh.write(f"DEFINITION  {name}, ends marked for map_junction_insertions.\n")
        fh.write("FEATURES             Location/Qualifiers\n")
        fh.write(f"     source          1..{len(seq)}\n")
        fh.write(f'                     /label="{name}"\n')
        fh.write(feature_lines(ends, seq, circular, length,
                               strands))
        fh.write("ORIGIN\n")
        low = seq.lower()
        for i in range(0, len(low), 60):
            row = " ".join(low[j:j + 10] for j in range(i, min(i + 60, len(low)), 10))
            fh.write(f"{i + 1:>9} {row}\n")
        fh.write("//\n")


def update_genbank(path: Path, ends: Dict[str, int], existing: Dict[str, int],
                   backup: bool = True, seq: str = "", circular: bool = True,
                   length: int = END_FEATURE_LENGTH,
                   strands: Optional[Dict[str, str]] = None) -> None:
    """Insert or correct end features in a GenBank, leaving the rest alone.

    Parsing a GenBank loosely and re-emitting it would quietly drop whatever
    the parser did not understand, so each end's own feature is stripped by
    label and written fresh, and nothing else is touched.
    """
    text = path.read_text()
    anchor = "FEATURES             Location/Qualifiers\n"
    if text.count(anchor) != 1:
        sys.exit(f"error: {path}: no unique FEATURES header to add to")
    for label, coord in sorted(ends.items()):
        text = _strip_blocks(text, label)
        # locators written by earlier versions of this script
        text = re.sub(r"^     \S+ +[^\n]*\n"
                      r'                     /label="' + re.escape(label) +
                      r' at \d+"\n(?:                     [^\n]*\n)*',
                      "", text, flags=re.MULTILINE)
        text = text.replace(
            anchor,
            anchor + feature_lines({label: coord}, seq, circular, length,
                                   strands), 1)
    if backup:
        shutil.copy(path, str(path) + ".before-end-mark")
    path.write_text(text)


# --------------------------------------------------------------------------
# cli
# --------------------------------------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        description="Convert a donor FASTA to GenBank and mark its ends.",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("donor", help="donor FASTA, GenBank or SnapGene .dna")
    ap.add_argument("-o", "--out", default=None,
                    help="GenBank to write (default: alongside the input for a "
                         "FASTA or .dna; in place for a GenBank)")
    ap.add_argument("--lift-from", default=None, metavar="REF",
                    help="an annotated relative to lift LE_end/RE_end from")
    ap.add_argument("--le-end", type=int, default=None,
                    help="coordinate of the LE's transferred base")
    ap.add_argument("--re-end", type=int, default=None,
                    help="coordinate of the RE's transferred base")
    ap.add_argument("--le-seq", default=None,
                    help="sequence whose last base is the LE's transferred base")
    ap.add_argument("--re-seq", default=None,
                    help="the same for the RE")
    ap.add_argument("--flank", type=int, default=LIFT_FLANK,
                    help=f"bases either side used to lift (default {LIFT_FLANK})")
    ap.add_argument("--linear", action="store_true",
                    help="treat the donor as linear (default: circular)")
    ap.add_argument("--no-backup", action="store_true",
                    help="do not keep a .before-end-mark copy when editing")
    ap.add_argument("--end-feature-length", type=int,
                    default=END_FEATURE_LENGTH,
                    help="bases of the transposon the end feature covers "
                         f"(default {END_FEATURE_LENGTH}); 1 writes a "
                         "single-base mark, which is a hairline on a map")
    ap.add_argument("--le-strand", choices=("+", "-"), default=None,
                    help="direction of the LE feature, when the terminal motif "
                         "cannot settle it: + if the transposon lies below the "
                         "transferred base, - if above")
    ap.add_argument("--re-strand", choices=("+", "-"), default=None,
                    help="the same for the RE")
    ap.add_argument("--force", action="store_true",
                    help="overwrite an existing output file")
    return ap


def resolve_ends(args, name, seq, circular, existing, spans) -> Dict[str, int]:
    """Every end mark to write, from whichever source was given."""
    ends: Dict[str, int] = {}

    if args.lift_from:
        ref = Path(args.lift_from)
        _, ref_seq, ref_circ, ref_ends, ref_spans = read_any(ref)
        if not ref_ends:
            extra = (f" It does carry {', '.join(ref_spans)}, but which edge of "
                     "an end repeat is transposed cannot be inferred -- it "
                     "depends only on where base 1 was placed, so mark the "
                     "reference first." if ref_spans else "")
            swapped = (
                f"\n       Note that {name} (the file being annotated) is "
                f"already marked {existing} while {ref.name} is not, so the "
                "two arguments may be the wrong way round: --lift-from takes "
                "the file the marks come FROM, and the positional argument is "
                f"the file being annotated. Did you mean:\n         "
                f"annotate_donor_ends.py {ref.name} --lift-from "
                f"{Path(args.donor).name}"
                if existing else "")
            sys.exit(f"error: {ref} carries no single-base LE_end or RE_end "
                     "feature to lift. An LE or RE span feature is not one: "
                     "the mark must be exactly one base, on the transferred "
                     f"base itself.{extra}{swapped}")
        for label, coord in sorted(ref_ends.items()):
            try:
                here = lift(ref_seq, coord, seq, flank=args.flank,
                            circular=ref_circ and circular)
            except ValueError as exc:
                sys.exit(f"error: lifting {label} from {ref.name}: {exc}")
            print(f"  {label}: {ref.name} {coord} -> {name} {here}")
            ends[label] = here

    for label, coord, probe in (("LE_end", args.le_end, args.le_seq),
                                ("RE_end", args.re_end, args.re_seq)):
        if coord is not None:
            ends[label] = coord
            print(f"  {label}: {coord} as given")
        elif probe:
            try:
                ends[label] = locate(seq, probe, circular=circular)
            except ValueError as exc:
                sys.exit(f"error: locating {label}: {exc}")
            print(f"  {label}: {ends[label]} from the sequence given")

    for label, coord in ends.items():
        if not 1 <= coord <= len(seq):
            sys.exit(f"error: {label} at {coord} is outside the donor's "
                     f"1..{len(seq)}")
    return ends


def main(argv=None) -> None:
    args = build_parser().parse_args(argv)
    path = Path(args.donor)
    if not path.exists():
        sys.exit(f"error: {path} does not exist")

    name, seq, circular, existing, spans = read_any(path)
    if args.linear:
        circular = False
    print(f"{path.name}: {len(seq)} bp, "
          f"{'circular' if circular else 'linear'}"
          f"{', already marked ' + str(existing) if existing else ''}")

    strands = {k: v for k, v in (("LE_end", args.le_strand),
                                 ("RE_end", args.re_strand)) if v}
    ends = resolve_ends(args, name, seq, circular, existing, spans)
    if not ends and not existing:
        if spans:
            print("\n  this donor has its end repeats annotated, but no "
                  "single-base end mark on a transferred base:",
                  file=sys.stderr)
            for s in spans:
                print(f"    {s}", file=sys.stderr)
            sys.exit(
                "error: which edge of an end repeat is the transferred base "
                "cannot be inferred -- it depends only on where base 1 was "
                "placed. Give --le-end/--re-end, or lift from a marked "
                "relative with --lift-from.")
        if path.suffix.lower() in GENBANK_SUFFIXES:
            sys.exit("error: nothing to do: no end given and none to lift")

    is_genbank = path.suffix.lower() in GENBANK_SUFFIXES
    out = Path(args.out) if args.out else (
        path if is_genbank else path.with_suffix(".gb"))
    if out != path and out.exists() and not args.force:
        sys.exit(f"error: {out} exists; pass --force to overwrite")

    try:
        _write(args, path, out, is_genbank, name, seq, circular, existing,
               ends, strands)
    except ValueError as exc:
        sys.exit(f"error: {exc}")


def _write(args, path, out, is_genbank, name, seq, circular, existing, ends,
           strands) -> None:
    if is_genbank and out == path:
        update_genbank(path, ends, existing, backup=not args.no_backup,
                       seq=seq, circular=circular,
                       length=args.end_feature_length, strands=strands)
        print(f"  updated {path}"
              f"{'' if args.no_backup else f' (kept {path.name}.before-end-mark)'}")
    else:
        write_genbank(out, name, seq, circular, {**existing, **ends},
                      length=args.end_feature_length, strands=strands)
        print(f"  wrote {out}")


if __name__ == "__main__":
    main()
