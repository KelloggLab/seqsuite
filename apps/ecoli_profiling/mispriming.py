"""Where the donor primer annealed when it was not on the donor.

Two thirds of a tagmentation library can be primer-genome product: the oligo's
3' end finds a partial match somewhere on the chromosome, the polymerase
extends into genomic DNA, and the read comes back looking like a junction
because the oligo is its own 5' end. `map_junction_insertions.py` already
rejects those reads -- this is the view that says *where* they came from, so a
primer can be judged and redesigned instead of guessed at.

The diagnostic is the annotation: for each site, how much of the primer's 3'
end the genome actually matches there. A site matching the last 8-10 bases is
the expected mispriming mechanism. A site matching far more is a different
problem -- a real second copy of the primer's target, or contamination.
"""
from __future__ import annotations

import collections
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

#: Bases of flanking genome to quote for each site.
CONTEXT = 12
#: Sites closer than this are one priming event, smeared by the usual
#: boundary wobble rather than two independent ones.
CLUSTER_WINDOW = 5
#: How many sites to label on the figure before it turns into a wall of text.
LABEL_TOP = 12

SITE_HEADER = ["ref", "pos", "strand", "reads", "share",
               "primer_3p_match", "match_offset", "genome_context", "note"]
#: The recorded boundary wobbles by a few bases, the same smear that spreads
#: the donor coordinate over 393-399, so the comparison is allowed to slide.
MATCH_SLOP = 5


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def cluster(positions: Iterable[Tuple[str, int, str]], *,
            window: int = CLUSTER_WINDOW
            ) -> List[Tuple[str, int, str, int]]:
    """`(ref, pos, strand, reads)`, adjacent positions merged into one site."""
    counts: collections.Counter = collections.Counter()
    for ref, pos, strand in positions:
        if ref is None or pos is None:
            continue
        counts[(ref, pos, strand or "+")] += 1
    out: List[Tuple[str, int, str, int]] = []
    by_group: Dict[Tuple[str, str], List[Tuple[int, int]]] = (
        collections.defaultdict(list))
    for (ref, pos, strand), n in counts.items():
        by_group[(ref, strand)].append((pos, n))
    for (ref, strand), entries in by_group.items():
        entries.sort()
        current_pos, current_n = None, 0
        best_pos, best_n = None, 0
        for pos, n in entries:
            if current_pos is None or pos - current_pos > window:
                if current_pos is not None:
                    out.append((ref, best_pos, strand, current_n))
                current_pos, current_n = pos, n
                best_pos, best_n = pos, n
            else:
                current_n += n
                if n > best_n:
                    best_pos, best_n = pos, n
            current_pos = pos
        if current_pos is not None:
            out.append((ref, best_pos, strand, current_n))
    out.sort(key=lambda t: (-t[3], t[0], t[1]))
    return out


def _run_back(upstream: str, primer: str) -> int:
    n = 0
    while (n < len(primer) and n < len(upstream)
           and upstream[len(upstream) - 1 - n] == primer[len(primer) - 1 - n]):
        n += 1
    return n


def primer_3p_match(genome: Dict[str, str], ref: str, pos: int, strand: str,
                    primer: str, *, slop: int = MATCH_SLOP
                    ) -> Tuple[int, int, str]:
    """How many of the primer's 3'-most bases the genome matches here.

    This is the number that says whether a site is ordinary mispriming. The
    oligo extends from its 3' end, so that end is the part that has to be held
    down; the 5' end can dangle unmatched and often does.

    The boundary itself is only known to within a few bases, so the comparison
    slides over +/-`slop` and keeps the best. Without that, a site whose
    recorded position is three bases off reads as completely unexplained --
    PD3's second busiest site scores 0 pinned and 9 allowed to slide.

    Returns `(match length, offset used, genomic context)`.
    """
    seq = genome.get(ref)
    if not seq or not primer:
        return 0, 0, ""
    window = len(primer) + 2
    best = (0, 0)
    for off in range(-slop, slop + 1):
        if strand == "+":
            end = pos + off
            upstream = seq[max(0, end - window):end]
        else:
            start = pos + 1 - off
            upstream = revcomp(seq[max(0, start):start + window])
        n = _run_back(upstream.upper(), primer)
        if n > best[0]:
            best = (n, off)
    if strand == "+":
        context = seq[max(0, pos - CONTEXT):pos + CONTEXT]
    else:
        context = revcomp(seq[max(0, pos - CONTEXT + 1):pos + 1 + CONTEXT])
    return best[0], best[1], context.upper()


def annotate(sites: Sequence[Tuple[str, int, str, int]], *,
             genome: Dict[str, str], primer: Optional[str],
             total_reads: int) -> List[list]:
    rows = []
    for ref, pos, strand, reads in sites:
        n, off, context = (primer_3p_match(genome, ref, pos, strand, primer)
                           if primer else (0, 0, ""))
        if not primer:
            note = "no primer detected"
        elif n >= len(primer):
            note = "full primer match in the genome"
        elif n >= 8:
            note = "3' match: ordinary mispriming"
        elif n >= 5:
            note = "weak 3' match"
        else:
            note = "no 3' match; not explained by priming"
        share = reads / total_reads if total_reads else 0.0
        rows.append([ref, pos, strand, reads, f"{share:.4f}", n, off,
                     context, note])
    return rows


def summarise(rows: Sequence[list], primer: Optional[str],
              total: int, *, source: str = "") -> List[str]:
    """The lines the QC file carries, so the number is seen without the plot."""
    if not rows:
        return ["mispriming sites: none located"]
    explained = sum(r[3] for r in rows if r[5] >= 8)
    # With the comparison allowed to slide over 2*MATCH_SLOP+1 offsets, a site
    # with no real complementarity still scores a base or two by chance. The
    # baseline is what makes the headline number mean anything.
    tries = 2 * MATCH_SLOP + 1
    chance = 100.0 * tries * (0.25 ** 8)
    out = [f"mispriming sites: {len(rows):,} located from {total:,} "
           f"primer-genome reads",
           f"  reads at sites with an 8 bp or better 3' match: "
           f"{explained:,} ({100 * explained / total:.1f}%; "
           f"{chance:.3f}% expected by chance)"]
    top = rows[:5]
    out.append("  busiest sites:")
    for ref, pos, strand, reads, share, n, _off, _ctx, _note in top:
        out.append(f"    {ref}:{pos} {strand}  {reads:>7,} reads  "
                   f"{100 * float(share):5.1f}%  3' match {n} bp")
    if primer:
        out.append(f"  primer judged against: {primer} ({len(primer)} bp)"
                   + (f" -- {source}" if source else ""))
    return out


def plot_sites(rows: Sequence[list], out: Path, *,
               lengths: Dict[str, int], bin_size: int = 10_000,
               primer: Optional[str] = None,
               title: Optional[str] = None) -> str:
    """Genome-wide mispriming profile, with the busiest sites labelled.

    The lower panel is the test of the mechanism: if these are priming events,
    the reads pile up on sites whose genome matches the primer's 3' end. If
    that histogram is flat, something other than priming is going on.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if not rows:
        raise ValueError("no mispriming sites to plot")
    contigs = [c for c in lengths if any(r[0] == c for r in rows)]
    if not contigs:
        contigs = sorted({r[0] for r in rows})
        lengths = {c: max(r[1] for r in rows if r[0] == c) + 1 for c in contigs}
    contigs.sort()
    offset, offsets, total_len = 0, {}, 0
    for c in contigs:
        offsets[c] = offset
        offset += lengths.get(c, 0)
    total_len = offset or 1

    nbins = max(1, total_len // bin_size)
    binned = [0] * (nbins + 1)
    for ref, pos, _strand, reads, *_rest in rows:
        if ref not in offsets:
            continue
        binned[min(nbins, (offsets[ref] + pos) // bin_size)] += reads

    fig, (ax, ax2) = plt.subplots(
        2, 1, figsize=(13, 7), gridspec_kw={"height_ratios": [3, 1]})
    xs = [i * bin_size / 1e6 for i in range(len(binned))]
    ax.bar(xs, binned, width=bin_size / 1e6, color="#d1242f",
           edgecolor="none", align="edge")
    for c in contigs[1:]:
        ax.axvline(offsets[c] / 1e6, color="#8c959f", lw=0.8, ls=":")
    peak = max(binned) if binned else 1
    # Stagger the labels: the busiest sites cluster, and at one height they
    # overprint each other into an unreadable band.
    for i, row in enumerate(rows[:LABEL_TOP]):
        ref, pos, strand, reads, _share, n, _off, _ctx, _n2 = row
        if ref not in offsets:
            continue
        x = (offsets[ref] + pos) / 1e6
        lift = peak * (0.05 + 0.10 * (i % 3))
        ax.annotate(f"{ref}:{pos:,} {strand}\n{reads:,} rd, 3' {n} bp",
                    xy=(x, reads), xytext=(x, reads + lift),
                    ha="center", fontsize=6.5, color="#24292f",
                    arrowprops=dict(arrowstyle="-", lw=0.5, color="#8c959f"))
    ax.set_ylim(0, peak * 1.45)
    ax.set_xlabel("genome position (Mb)")
    ax.set_xlim(0, total_len / 1e6)
    ax.set_ylabel(f"primer-genome reads per {bin_size // 1000} kb")
    ax.set_title(title or "mispriming sites", fontsize=11)
    ax.spines[["top", "right"]].set_visible(False)

    # the mechanism panel
    by_match: Dict[int, int] = collections.defaultdict(int)
    for row in rows:
        by_match[row[5]] += row[3]
    ks = sorted(by_match)
    bars = ax2.bar([str(k) for k in ks], [by_match[k] for k in ks],
                   color=["#8c959f" if k < 8 else "#1f6feb" for k in ks],
                   edgecolor="none")
    ax2.set_xlabel("bases of the primer's 3' end that the genome matches "
                   "(blue = 8 bp or more, the expected priming mechanism)")
    ax2.set_ylabel("reads")
    ax2.spines[["top", "right"]].set_visible(False)
    if primer:
        ax2.axvline(len(primer) - 0.5 if len(primer) <= len(ks) else len(ks),
                    color="#d1242f", lw=0.8, ls="--")
    fig.tight_layout()
    fig.savefig(out, dpi=170)
    plt.close(fig)

    explained = sum(v for k, v in by_match.items() if k >= 8)
    total = sum(by_match.values()) or 1
    return (f"mispriming: {len(rows):,} sites, {total:,} reads, "
            f"{100 * explained / total:.0f}% on an 8 bp or better 3' match "
            f"-> {out.name}")
