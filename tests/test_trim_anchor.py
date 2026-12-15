"""The cut lands on the *called* transposon end, not where the match ran out.

`DonorIndex.place` tolerates mismatches while extending, so when the target's
sequence at the insertion point resembles the donor's sequence just past the
end, the donor match walks through the junction and the read is cut several
bases into the genome. The insertion is then reported that far downstream,
which looks exactly like a real adjacent integration site.

This was found on AcCAST plasmid-to-plasmid data: the donor reads
...CGTACA|ATAG, the target at the insertion point reads ...CGTACA|CTAG, and
472 of 1,662 junction reads were cut 4 bp late -- manufacturing a second peak
that carried 28% of junction reads and 40% of molecules.

The existing pipeline test cannot catch this: its genome and donor are both
random, so the coincidence never arises. Here it is planted on purpose.
"""

import collections
import random
import sys
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO))

from apps.ecoli_profiling import map_junction_insertions as M
from apps.ecoli_profiling import trim as T                      # noqa: E402
from apps.ecoli_profiling.junction import (Donor, DonorIndex,    # noqa: E402
                                           EndCluster, Placement,
                                           anchor_shift)


def rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def cluster(coord):
    return EndCluster(coord=coord, interior=coord, reads=100,
                      lo=coord, hi=coord)


class AnchorShiftTest(unittest.TestCase):
    """Sign and wrap arithmetic, independent of any read."""

    def shift(self, strand, bp, site, n=3000):
        p = Placement(strand=strand, read_start=0, read_end=50,
                      donor_start=1, donor_end=50)
        return anchor_shift(p, bp, site, n)

    def test_no_drift_means_no_shift(self):
        self.assertEqual(self.shift("+", 2968, 2968), 0)
        self.assertEqual(self.shift("-", 2968, 2968), 0)

    def test_on_the_plus_strand_a_late_boundary_pulls_back(self):
        """Read index rises with donor coordinate, so cut 4 bp earlier."""
        self.assertEqual(self.shift("+", 2972, 2968), -4)

    def test_on_the_minus_strand_the_sign_flips(self):
        """Read index falls as donor coordinate rises."""
        self.assertEqual(self.shift("-", 2972, 2968), 4)

    def test_a_boundary_across_the_origin_takes_the_short_way(self):
        """2 bp apart over the origin, not 2,998 the long way."""
        self.assertEqual(self.shift("+", 2, 3000, 3000), -2)
        self.assertEqual(self.shift("+", 3000, 2, 3000), 2)

    def test_a_linear_donor_does_not_wrap(self):
        self.assertEqual(self.shift("+", 2, 3000, 0), 2998)


class PathologicalJunctionTest(unittest.TestCase):
    """A read cut at the end, when the genome mimics the donor past it."""

    TIP = 600                       # transposon end: donor[:TIP] is the element

    def setUp(self):
        rng = random.Random(7)
        # donor: element, then backbone beginning with a known 4-mer
        element = "".join(rng.choice("ACGT") for _ in range(self.TIP))
        self.past_end = "ATAGCCTTTCTCACTCTAGT"
        backbone = self.past_end + "".join(rng.choice("ACGT") for _ in range(400))
        self.donor = Donor("d", element + backbone, True)
        self.index = DonorIndex(self.donor)
        self.site = cluster(self.TIP)
        self.rng = rng

    def genome(self, at_junction):
        """A genome whose sequence at the insertion point is `at_junction`."""
        rng = random.Random(11)
        pre = "".join(rng.choice("ACGT") for _ in range(200))
        post = "".join(rng.choice("ACGT") for _ in range(200))
        return pre + at_junction + post, len(pre)

    def read_for(self, at_junction, donor_bases=60, genome_bases=70):
        g, site0 = self.genome(at_junction)
        read = (self.donor.seq[self.TIP - donor_bases:self.TIP]
                + g[site0:site0 + genome_bases])
        return read, g, site0

    def kept_start(self, read):
        plan = T.plan_trim(read, self.index, self.site, min_tail=12,
                           tolerance=8, min_anchor=12)
        self.assertIsNotNone(plan, "the read should have been trimmed")
        return plan

    def test_a_genome_matching_the_donor_past_the_end_still_cuts_at_the_end(self):
        """The case that was wrong: one mismatch, then three agreeing bases."""
        read, _g, _s = self.read_for("CTAGGATACGTAGCTGTACTGATGACTAGC")
        start, stop, rec = self.kept_start(read)
        self.assertEqual(start, 60,
                         "cut must land on the end, not past the lookalike")
        self.assertEqual(read[start:start + 4], "CTAG")
        self.assertEqual(stop, len(read))

    def test_the_record_names_the_called_end(self):
        read, _g, _s = self.read_for("CTAGGATACGTAGCTGTACTGATGACTAGC")
        _start, _stop, rec = self.kept_start(read)
        self.assertEqual(rec.donor_coord, self.site.coord)

    def test_an_unambiguous_junction_is_unaffected(self):
        """Control: genome sharing nothing with the donor past the end."""
        read, _g, _s = self.read_for("GGGGTTTTGGGGTTTTGGGGTTTTGGGGTT")
        start, _stop, _rec = self.kept_start(read)
        self.assertEqual(start, 60)

    def test_a_longer_lookalike_is_dropped_rather_than_miscalled(self):
        """Known limit: anchoring fixes the coordinate, not the acceptance.

        With two mismatches and then sixteen agreeing bases, `place` runs 20
        bp past the end -- further than `--end-tolerance`, so the breakpoint
        is rejected and the read contributes nothing. That costs reads, but
        it never invents a site, which is the failure that matters. Widening
        the tolerance to rescue these reads would re-admit the mis-cut this
        module exists to prevent, so the read is left on the floor.
        """
        read, _g, _s = self.read_for("CTACCCTTTCTCACTCTAGTAAACCCGGGT")
        plan = T.plan_trim(read, self.index, self.site, min_tail=12,
                           tolerance=8, min_anchor=12)
        self.assertIsNone(plan)

    def test_a_lookalike_just_inside_the_tolerance_is_still_anchored(self):
        """Seven bases of agreement: accepted, and cut at the end anyway."""
        read, _g, _s = self.read_for("CTAGCCTGGGTTACCGTAAACCCGGGTACG")
        start, _stop, _rec = self.kept_start(read)
        self.assertEqual(start, 60)

    def test_the_genome_kept_is_exactly_the_genomic_part(self):
        at = "CTAGGATACGTAGCTGTACTGATGACTAGC"
        read, g, site0 = self.read_for(at)
        start, stop, _rec = self.kept_start(read)
        self.assertEqual(read[start:stop], g[site0:site0 + 70])

    def test_the_snap_is_counted(self):
        read, _g, _s = self.read_for("CTAGGATACGTAGCTGTACTGATGACTAGC")
        stats = collections.Counter()
        T.plan_trim(read, self.index, self.site, min_tail=12, tolerance=8,
                    min_anchor=12, stats=stats)
        self.assertEqual(stats["snapped_to_end"], 1)

    def test_nothing_is_counted_when_no_snap_was_needed(self):
        read, _g, _s = self.read_for("GGGGTTTTGGGGTTTTGGGGTTTTGGGGTT")
        stats = collections.Counter()
        T.plan_trim(read, self.index, self.site, min_tail=12, tolerance=8,
                    min_anchor=12, stats=stats)
        self.assertEqual(stats["snapped_to_end"], 0)

    def test_the_kept_slice_never_leaves_the_read(self):
        """Clamping: a large drift must not index outside the read."""
        read, _g, _s = self.read_for("CTAGGATACGTAGCTGTACTGATGACTAGC")
        plan = T.plan_trim(read, self.index, cluster(self.TIP - 7),
                           min_tail=12, tolerance=8, min_anchor=12)
        if plan is not None:
            start, stop, _rec = plan
            self.assertGreaterEqual(start, 0)
            self.assertLessEqual(stop, len(read))
            self.assertLessEqual(start, stop)


class SiteOverrideTest(unittest.TestCase):
    """`--site` names the end; it does not merely pick a nearby cluster.

    Found by running an independent BBDuk/BBMap analysis of the same AcCAST
    plasmid-to-plasmid reads. `--site 2968` selected a cluster whose modal
    coordinate was 2969 -- the mode is a vote over breakpoints that include
    mis-extended ones -- and because the called end is the anchor for every
    cut, all 2,085 junction reads came out 1 bp downstream of where the
    control put them. Honouring the given coordinate moved the peak back
    onto ins0 1077, which is what the control reports.
    """

    def setUp(self):
        self.said = []

    def resolve(self, clusters, requested, tolerance=8):
        return M.resolve_site(clusters, requested, tolerance,
                              announce=self.said.append)

    def test_a_named_site_replaces_the_cluster_s_modal_coordinate(self):
        got = self.resolve([cluster(2969)], 2968)
        self.assertEqual(got.coord, 2968)

    def test_the_cluster_s_support_survives_the_override(self):
        got = self.resolve([cluster(2969)], 2968)
        self.assertEqual(got.reads, 100)

    def test_the_override_is_announced(self):
        self.resolve([cluster(2969)], 2968)
        self.assertEqual(len(self.said), 1)
        self.assertIn("2968", self.said[0])
        self.assertIn("2969", self.said[0])

    def test_an_exact_match_is_returned_untouched_and_silently(self):
        c = cluster(2968)
        self.assertIs(self.resolve([c], 2968), c)
        self.assertEqual(self.said, [])

    def test_no_cluster_in_reach_is_None(self):
        self.assertIsNone(self.resolve([cluster(2500)], 2968))
        self.assertEqual(self.said, [])

    def test_the_nearest_cluster_within_tolerance_is_used(self):
        got = self.resolve([cluster(2500), cluster(2969), cluster(2968)], 2968)
        self.assertEqual(got.coord, 2968)

    def test_one_base_off_in_the_anchor_is_one_base_off_in_every_cut(self):
        p = Placement(strand="+", read_start=0, read_end=60,
                      donor_start=1, donor_end=2969)
        self.assertEqual(anchor_shift(p, 2969, 2969, 3045), 0)
        self.assertEqual(anchor_shift(p, 2969, 2968, 3045), -1)
