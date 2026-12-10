"""Fail-safe checks on the donor primer the pipeline detected.

Junction calling leans on the primer in two places: `judge_clusters` treats a
breakpoint at the primer's 3' end as mispriming rather than a transposon end,
and `min_beyond_primer` requires donor sequence past the primer before it will
believe a molecule really carried the donor. Both are only as good as the
primer, and `detect_primer` can return a prefix of the real oligo rather than
the whole thing: it grows the primer one base at a time and stops as soon as
agreement falls, which happens at the first branch even when the reads go on
agreeing for another sixty bases afterwards.

That failure is silent and it is not rare. Of the six real libraries this
module was checked against, five report a primer of 18-21 bp whose reads carry
a constant block three to four times longer. The consequence is not a wrong
answer so much as a dead safety net: when the reported primer stops 60 bp short
of the oligo's real end, every read -- genuine junction and mispriming alike --
has donor sequence "beyond the primer", so `min_beyond_primer` passes
everything and discriminates nothing.

Nothing here changes what the pipeline calls. The audit re-derives the constant
block independently, compares it with the primer in use, and reports what it
finds, so a primer that cannot do its job says so instead of failing quietly.
Where the audit cannot decide between two readings of the data it says that
too, and `--primer` is the way to settle it.
"""

from __future__ import annotations

import collections
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

from .junction import (DonorIndex, EndCluster, PrimerModel, circular_distance)

# A branch is "major" when this much of the surviving population leaves at one
# base. Sequencing error alone produces a few percent; a second species or the
# end of the synthetic oligo produces tens of percent.
MAJOR_BRANCH = 0.15

# Stop extending once fewer than this fraction of sampled reads still match.
# Below it the consensus is being fitted to a handful of reads.
CARRIER_FLOOR = 0.01

# A population leaving does not do so at a single clean base: sequencing
# error and microhomology smear it over two or three. Branches this close
# together are one event, and are merged so a shoulder cannot be mistaken for
# a separate candidate 3' end.
BRANCH_MERGE = 3

# Report an under-call only when the constant block is at least this much
# longer than the primer in use; a base or two is noise, not a finding.
MIN_UNDERCALL = 8


@dataclass
class Branch:
    """A position where a sizeable share of the reads stopped agreeing."""
    length: int             # primer length just before the divergence
    carriers: int           # reads still matching at that point
    agreement: float        # share of them that took the majority base
    donor_3p: Optional[int] = None

    @property
    def leaving(self) -> int:
        """Reads that stopped following the consensus at this base."""
        return int(round(self.carriers * (1.0 - self.agreement)))


@dataclass
class PrimerAudit:
    """What the reads say about one mate's primer, next to what is in use."""
    label: str
    in_use: Optional[str]
    in_use_3p: Optional[int]
    block: str                                  # the constant 5' block found
    block_3p: Optional[int]
    block_carriers: int
    sample_size: int
    branches: List[Branch] = field(default_factory=list)
    candidates: List[Branch] = field(default_factory=list)
    recommended: Optional[Branch] = None
    warnings: List[str] = field(default_factory=list)

    @property
    def undercalled_by(self) -> int:
        return 0 if self.in_use is None else len(self.block) - len(self.in_use)

    @property
    def ok(self) -> bool:
        return not self.warnings


def constant_block(reads: Sequence[str], *, min_len: int = 16,
                   max_stagger: int = 10, max_len: int = 120,
                   floor: float = CARRIER_FLOOR
                   ) -> Tuple[str, List[Branch], int, int]:
    """Grow the constant 5' block without stopping at the first disagreement.

    `detect_primer` stops the moment agreement dips, which on a library whose
    reads carry two oligos sharing a 5' handle happens about twenty bases in.
    Here the consensus keeps going as long as a meaningful number of reads
    still match it, and every place where the population split is recorded
    instead, so the caller can see the branches rather than silently inherit
    the first one.
    """
    sample = [r for r in reads if len(r) >= max_stagger + min_len]
    if not sample:
        return "", [], 0, 0

    counts: collections.Counter = collections.Counter()
    for read in sample:
        for off in range(max_stagger + 1):
            counts[read[off:off + min_len]] += 1
    seed = counts.most_common(1)[0][0]
    carriers = [r for r in sample if seed in r[:max_stagger + min_len]]
    if not carriers:
        return "", [], len(sample), 0

    stop = max(floor * len(sample), 100)
    block, branches = seed, []
    while len(block) < max_len:
        nxt: collections.Counter = collections.Counter()
        still = 0
        for read in carriers:
            at = read.find(block)
            if at < 0:
                continue
            still += 1
            tail = read[at + len(block): at + len(block) + 1]
            if tail:
                nxt[tail] += 1
        if not nxt or still < stop:
            break
        base, n = nxt.most_common(1)[0]
        agreement = n / still
        if agreement < 1.0 - MAJOR_BRANCH:
            branches.append(Branch(length=len(block), carriers=still,
                                   agreement=agreement))
        block += base
    return block, _merge_branches(branches), len(sample), len(carriers)


def _merge_branches(branches: List[Branch]) -> List[Branch]:
    """Collapse each run of adjacent divergences to its strongest base."""
    merged: List[Branch] = []
    for branch in sorted(branches, key=lambda b: b.length):
        if merged and branch.length - merged[-1].length <= BRANCH_MERGE:
            if branch.leaving > merged[-1].leaving:
                merged[-1] = branch
            continue
        merged.append(branch)
    return merged


def _place_3p(seq: str, index: DonorIndex) -> Optional[int]:
    if not seq:
        return None
    placement = index.place(seq, min_anchor=12)
    return None if placement is None else placement.donor_end


def audit_primer(label: str, primer: Optional[PrimerModel],
                 reads: Sequence[str], index: DonorIndex, *,
                 site: Optional[int] = None,
                 donor_len: Optional[int] = None,
                 primer_margin: int = 8,
                 artifacts: Sequence[EndCluster] = (),
                 called_reads: int = 0) -> PrimerAudit:
    """Check one mate's primer against the reads and the called junction."""
    block, branches, n_sample, _ = constant_block(reads)
    block_3p = _place_3p(block, index)
    for branch in branches:
        branch.donor_3p = _place_3p(block[:branch.length], index)

    audit = PrimerAudit(
        label=label,
        in_use=None if primer is None else primer.sequence,
        in_use_3p=None if primer is None else primer.donor_3p,
        block=block, block_3p=block_3p,
        block_carriers=branches[-1].carriers if branches else n_sample,
        sample_size=n_sample, branches=branches)

    if primer is None:
        # A purely genomic mate has no primer and needs none; only say
        # something if the reads do in fact start with a constant donor block.
        if block_3p is not None and len(block) >= 20:
            audit.warnings.append(
                f"no primer was detected, yet the reads begin with {len(block)} "
                f"constant bases that match the donor (3' end at donor "
                f"{block_3p}). If this mate is the primer side, pass "
                f"--primer {label}=<sequence>.")
        return audit

    # Each major divergence is a place where one population of reads stops
    # following the consensus: either a second oligo leaving, or the end of
    # this one with template beyond it. Both are candidate 3' ends, and the
    # audit's job is to show them rather than silently inherit the first.
    # Two divergences that land on the same donor base are the same 3' end
    # seen twice (the consensus wanders back onto the donor after a smeared
    # boundary), so keep only the strongest at each coordinate.
    by_coord: Dict[int, Branch] = {}
    for b in branches:
        if b.donor_3p is None:
            continue
        seen = by_coord.get(b.donor_3p)
        if seen is None or b.leaving > seen.leaving:
            by_coord[b.donor_3p] = b
    candidates = sorted(by_coord.values(), key=lambda b: b.length)
    audit.candidates = candidates

    def at_site(coord: Optional[int]) -> bool:
        return (coord is not None and site is not None and donor_len
                and circular_distance(coord, site, donor_len) <= primer_margin)

    # The best primer for finding junctions is the LONGEST candidate that
    # still stops short of the junction. Longest, because a longer primer is a
    # more specific anchor and leaves less of the oligo to be miscounted as
    # donor evidence; short of the junction, because a primer reaching it
    # leaves no donor between primer and insertion at all, which is a legal
    # design but costs the beyond-primer check entirely. Picking the branch
    # with the most reads instead would favour whichever oligo is commonest,
    # and on a library with a shared 5' handle that is the handle.
    clear = [b for b in candidates if not at_site(b.donor_3p)]
    best = max(clear, key=lambda b: b.length) if clear else None
    audit.recommended = best

    in_use_len = len(primer.sequence)
    if best is not None and abs(best.length - in_use_len) > MIN_UNDERCALL:
        audit.warnings.append(
            f"the primer in use is {in_use_len} bp, but the longest candidate "
            f"3' end that still stops short of the junction is {best.length} "
            f"bp (donor {best.donor_3p}), where {best.leaving:,} reads stop "
            f"following the consensus. A primer that stops short makes "
            f"--min-beyond-primer count the rest of the oligo as evidence the "
            f"molecule carried the donor, so the check passes reads it should "
            f"reject. If {best.length} bp is your oligo, re-run with "
            f"--primer {label}={audit.block[:best.length]}")

    # a candidate sitting on the junction: the beyond-primer test cannot work
    on_site = [b for b in candidates if at_site(b.donor_3p)]
    if at_site(primer.donor_3p):
        audit.warnings.append(
            f"the primer in use ends at donor {primer.donor_3p}, which is the "
            f"called junction at {site}. A junction read has no donor past the "
            f"primer at all, so --min-beyond-primer cannot tell a real "
            f"insertion from mispriming here and should be set to 0.")
    elif on_site:
        b = on_site[0]
        audit.warnings.append(
            f"{b.leaving:,} reads diverge at {b.length} bp, donor "
            f"{b.donor_3p}, which is the called junction at {site}. That is a "
            f"second oligo reading out to the transposon tip. The pipeline is "
            f"using a {in_use_len} bp primer instead, so those reads are "
            f"scored with --min-beyond-primer measured from the wrong place.")

    # no donor placement
    if primer.donor_3p is None:
        audit.warnings.append(
            "the primer in use does not match the donor, so breakpoints "
            "cannot be checked against it and mispriming will not be "
            "recognised.")

    # weak support
    if primer.support < 0.5:
        audit.warnings.append(
            f"only {primer.support * 100:.0f}% of reads carry the primer; "
            f"below half it is unlikely to be the library's real primer.")

    # An unexplained pile. A big mispriming cluster at the primer's own 3' end
    # is exactly what the primer is there to catch, so it is not a finding;
    # one that outweighs the called junction and sits somewhere else is.
    for cluster in artifacts:
        if not called_reads or cluster.reads <= called_reads:
            continue
        if (primer.donor_3p is not None and donor_len
                and circular_distance(cluster.coord, primer.donor_3p,
                                      donor_len) <= primer_margin):
            continue
        audit.warnings.append(
            f"the cluster at donor {cluster.coord} is discarded as mispriming "
            f"but carries {cluster.reads:,} reads, more than the "
            f"{called_reads:,} at the called junction, and it is not at the "
            f"primer's 3' end. If the primer is wrong, a real transposon end "
            f"is being thrown away.")
        break

    return audit


def audit_primers(primers: Dict[str, Optional[PrimerModel]],
                  reads_by_mate: Dict[str, Sequence[str]],
                  index: DonorIndex, *, site: Optional[int] = None,
                  donor_len: Optional[int] = None, primer_margin: int = 8,
                  artifacts: Sequence[EndCluster] = (),
                  called_reads: int = 0) -> List[PrimerAudit]:
    """Audit every mate that has reads, in label order."""
    out = []
    for label in sorted(reads_by_mate):
        out.append(audit_primer(
            label, primers.get(label), reads_by_mate[label], index,
            site=site, donor_len=donor_len, primer_margin=primer_margin,
            artifacts=artifacts, called_reads=called_reads))
    return out


def format_audit(audits: Sequence[PrimerAudit]) -> List[str]:
    """Render the audit as lines for the console and the QC file."""
    lines: List[str] = []
    for a in audits:
        in_use = (f"{a.in_use} ({len(a.in_use)} bp"
                  + (f", donor 3' end {a.in_use_3p}" if a.in_use_3p is not None
                     else ", not on the donor") + ")") if a.in_use else \
                 "none detected (expected on the tagmentation side)"
        lines.append(f"{a.label} primer in use: {in_use}")
        if a.candidates:
            spots = ", ".join(
                f"{b.length} bp -> donor {b.donor_3p} ({b.leaving:,} reads "
                f"diverge)" for b in a.candidates[:4])
            lines.append(f"{a.label} candidate 3' ends: {spots}")
        if a.in_use and a.recommended is not None:
            lines.append(f"{a.label} best supported: {a.recommended.length} bp, "
                         f"donor {a.recommended.donor_3p}")
        elif a.in_use and a.candidates:
            lines.append(f"{a.label} best supported: none -- every candidate "
                         f"3' end is at the junction itself")
        for w in a.warnings:
            lines.append(f"{a.label} WARNING: {w}")
        if a.ok and a.in_use:
            lines.append(f"{a.label} primer checks passed")
    return lines


def parse_primer_overrides(values: Sequence[str]) -> Dict[str, str]:
    """Turn `--primer R1=ACGT...` arguments into a mapping.

    Raises ValueError with a usable message rather than returning junk, so a
    typo stops the run instead of silently leaving the primer undetected.
    """
    out: Dict[str, str] = {}
    for value in values:
        if "=" not in value:
            raise ValueError(
                f"--primer wants LABEL=SEQUENCE (for example R1=ACGTACGT), "
                f"got {value!r}")
        label, _, seq = value.partition("=")
        label, seq = label.strip().upper(), seq.strip().upper()
        if label not in ("R1", "R2"):
            raise ValueError(f"--primer label must be R1 or R2, got {label!r}")
        if not seq or set(seq) - set("ACGTN"):
            raise ValueError(
                f"--primer {label} sequence must be DNA, got {seq!r}")
        out[label] = seq
    return out


def validate_override(label: str, seq: str, reads: Sequence[str],
                      index: DonorIndex, *, max_stagger: int = 10,
                      min_support: float = 0.05) -> Tuple[float, Optional[int]]:
    """Check a user-supplied primer really is in the reads and on the donor.

    Returns its support and donor 3' end. Raises ValueError when the primer is
    absent from the reads, which is almost always a copy-paste or
    reverse-complement mistake and is far better caught here than three steps
    later as an empty result.
    """
    sample = [r for r in reads if r]
    if not sample:
        raise ValueError(f"--primer {label}: no reads to check against")
    window = max_stagger + len(seq)
    carriers = sum(1 for r in sample if seq in r[:window])
    support = carriers / len(sample)
    donor_3p = _place_3p(seq, index)
    if support < min_support:
        rc = seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
        rc_support = sum(1 for r in sample if rc in r[:window]) / len(sample)
        # Only raise the strand if the complement really is the primer;
        # two sequences that are both absent says nothing useful.
        hint = (" Its reverse complement is in "
                f"{rc_support * 100:.0f}% of them -- you have pasted the "
                "wrong strand." if rc_support >= min_support else "")
        raise ValueError(
            f"--primer {label}: only {support * 100:.1f}% of sampled reads "
            f"start with that sequence.{hint}")
    return support, donor_3p
