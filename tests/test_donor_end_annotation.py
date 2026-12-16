"""The transposon end comes from the donor's annotation, checked by the reads.

Discovery's modal coordinate is a vote over breakpoints that include ones the
mismatch-tolerant forward walk pushed past the real end. On a ShCAST donor that
vote landed on 1708, 1709, 1711 and 1712 across ten samples of one plasmid, and
because the called end is the trim anchor, every reported insertion moved with
it. The end is a property of the construct, so it is read from a curated file;
the reads only have to agree that a junction really is there.
"""

import collections
import tempfile
import types
import unittest
from pathlib import Path

from apps.ecoli_profiling import junction as J
from apps.ecoli_profiling import map_junction_insertions as M


def donor_file(tmp, name, features, length=600):
    """A GenBank donor whose FEATURES block is `features` (location, label)."""
    seq = "ACGT" * (length // 4)
    lines = [f"LOCUS       {name}    {len(seq)} bp    DNA     "
             "circular SYN 01-JAN-2026",
             "FEATURES             Location/Qualifiers"]
    for loc, label in features:
        lines.append(f"     misc_feature    {loc}")
        lines.append(f'                     /label="{label}"')
    lines.append("ORIGIN")
    for i in range(0, len(seq), 60):
        lines.append(f"{i + 1:>9} {seq[i:i + 60].lower()}")
    lines.append("//")
    p = Path(tmp) / f"{name}.gb"
    p.write_text("\n".join(lines) + "\n")
    return p


def cluster(coord, members, lo=None, hi=None):
    return J.EndCluster(
        coord=coord, interior=1, reads=sum(members.values()),
        lo=lo if lo is not None else min(members),
        hi=hi if hi is not None else max(members),
        members=collections.Counter(members))


class ReadingTheMarkTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def test_a_single_base_feature_is_read_as_the_end(self):
        p = donor_file(self.tmp, "d", [("336..336", "LE_end")])
        self.assertEqual(J.load_donor(p).ends, {"LE_end": 336})

    def test_a_bare_coordinate_is_accepted(self):
        p = donor_file(self.tmp, "d", [("336", "LE_end")])
        self.assertEqual(J.load_donor(p).ends, {"LE_end": 336})

    def test_the_label_is_matched_without_regard_to_case(self):
        p = donor_file(self.tmp, "d", [("336..336", "le_end")])
        self.assertEqual(J.load_donor(p).ends, {"le_end": 336})

    def test_other_features_are_not_mistaken_for_the_end(self):
        """Only the end mark counts, never a feature that looks end-shaped."""
        p = donor_file(self.tmp, "d", [("1..500", "AcCAST_LE"),
                                       ("20..40", "TnsB binding"),
                                       ("336..336", "LE_end")])
        self.assertEqual(J.load_donor(p).ends, {"LE_end": 336})

    def test_a_repeat_labelled_only_LE_is_still_not_an_end(self):
        """A directional feature says which edge, but only an end *label* makes
        it the end at all: the plain LE/RE repeats a map already carries are
        left alone."""
        p = donor_file(self.tmp, "d", [("336..550", "LE"),
                                       ("1..200", "RE")])
        self.assertEqual(J.load_donor(p).ends, {})

    def test_a_forward_feature_points_at_its_last_base(self):
        """The arrowhead is the transferred base, so an end repeat annotated
        5'->3' toward the end reports the end, not where the feature starts."""
        p = donor_file(self.tmp, "d", [("336..550", "LE_end")])
        self.assertEqual(J.load_donor(p).ends, {"LE_end": 550})

    def test_a_complement_feature_points_at_its_first_base(self):
        p = donor_file(self.tmp, "d", [("complement(336..550)", "LE_end")])
        self.assertEqual(J.load_donor(p).ends, {"LE_end": 336})

    def test_the_two_strands_pick_opposite_edges_of_one_span(self):
        """The strand is the whole disambiguation: same range, other edge."""
        fwd = donor_file(self.tmp, "f", [("336..550", "LE_end")])
        rev = donor_file(self.tmp, "r", [("complement(336..550)", "LE_end")])
        self.assertEqual(J.load_donor(fwd).ends["LE_end"], 550)
        self.assertEqual(J.load_donor(rev).ends["LE_end"], 336)

    def test_a_single_base_feature_still_means_that_base(self):
        """What was written before the features became directional."""
        for loc in ("336..336", "complement(336..336)"):
            p = donor_file(self.tmp, "d", [(loc, "LE_end")])
            self.assertEqual(J.load_donor(p).ends, {"LE_end": 336})

    def test_a_feature_wrapping_the_origin_points_at_the_right_base(self):
        fwd = donor_file(self.tmp, "w", [("join(580..600,1..12)", "LE_end")])
        rev = donor_file(self.tmp, "v",
                         [("complement(join(580..600,1..12))", "LE_end")])
        self.assertEqual(J.load_donor(fwd).ends["LE_end"], 12)
        self.assertEqual(J.load_donor(rev).ends["LE_end"], 580)


class ChoosingTheEndTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def test_an_unannotated_donor_is_an_error_naming_the_way_out(self):
        donor = J.load_donor(donor_file(self.tmp, "d", [("1..50", "Cargo")]))
        with self.assertRaises(ValueError) as caught:
            J.annotated_end(donor)
        said = str(caught.exception)
        self.assertIn("LE_end", said)
        self.assertIn("--site", said)

    def test_one_mark_needs_no_choosing(self):
        donor = J.load_donor(donor_file(self.tmp, "d", [("336..336", "LE_end")]))
        self.assertEqual(J.annotated_end(donor), ("LE_end", 336))

    def test_two_marks_without_a_choice_is_an_error(self):
        """Libraries read out through one end, but which end changes by run."""
        donor = J.load_donor(donor_file(self.tmp, "d", [("336..336", "LE_end"),
                                                       ("500..500", "RE_end")]))
        with self.assertRaises(ValueError) as caught:
            J.annotated_end(donor)
        self.assertIn("--donor-end", str(caught.exception))

    def test_two_marks_with_a_choice_resolve(self):
        donor = J.load_donor(donor_file(self.tmp, "d", [("336..336", "LE_end"),
                                                       ("500..500", "RE_end")]))
        self.assertEqual(J.annotated_end(donor, "RE_end"), ("RE_end", 500))

    def test_choosing_an_end_the_donor_does_not_mark_is_an_error(self):
        donor = J.load_donor(donor_file(self.tmp, "d", [("336..336", "LE_end")]))
        with self.assertRaises(ValueError) as caught:
            J.annotated_end(donor, "RE_end")
        self.assertIn("RE_end", str(caught.exception))


class SupportTest(unittest.TestCase):
    def test_support_counts_the_exact_coordinate(self):
        cs = [cluster(1711, {1708: 600, 1711: 900}), cluster(400, {400: 5})]
        self.assertEqual(J.end_support(cs, 1708), 600)
        self.assertEqual(J.end_support(cs, 1711), 900)

    def test_a_coordinate_inside_the_span_but_never_seen_has_no_support(self):
        """`lo`-`hi` only bounds the run; 1710 need never have been observed."""
        c = cluster(1711, {1708: 600, 1711: 900, 1714: 20}, lo=1708, hi=1714)
        self.assertLessEqual(c.lo, 1710)
        self.assertGreaterEqual(c.hi, 1710)
        self.assertEqual(J.end_support([c], 1710), 0)


class ResolveAnnotatedEndTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.said = []

    def _disc(self, ends, clusters):
        donor = types.SimpleNamespace(name="d", ends=ends)
        return types.SimpleNamespace(donor=donor, clusters=clusters)

    def test_the_annotated_base_is_reported_not_the_modal_one(self):
        disc = self._disc({"LE_end": 1708},
                          [cluster(1711, {1708: 600, 1711: 900}, 1708, 1714)])
        site = M.resolve_annotated_end(disc, None, announce=self.said.append)
        self.assertEqual(site.coord, 1708)
        self.assertEqual(site.lo, 1708)
        self.assertEqual(site.hi, 1714)

    def test_it_says_what_discovery_voted_for(self):
        disc = self._disc({"LE_end": 1708},
                          [cluster(1711, {1708: 600, 1711: 900}, 1708, 1714)])
        M.resolve_annotated_end(disc, None, announce=self.said.append)
        told = " ".join(self.said)
        self.assertIn("1708", told)
        self.assertIn("1711", told)

    def test_no_read_ending_on_the_mark_is_fatal(self):
        disc = self._disc({"LE_end": 1708},
                          [cluster(1712, {1712: 900, 1715: 40}, 1712, 1715)])
        with self.assertRaises(ValueError) as caught:
            M.resolve_annotated_end(disc, None, announce=self.said.append)
        said = str(caught.exception)
        self.assertIn("1708", said)
        self.assertIn("1712", said)

    def test_it_does_not_fall_back_to_the_modal_coordinate(self):
        """The whole point: a disagreement stops the run, it is not papered over."""
        disc = self._disc({"LE_end": 1708},
                          [cluster(1712, {1712: 900}, 1712, 1712)])
        with self.assertRaises(ValueError):
            M.resolve_annotated_end(disc, None, announce=self.said.append)

    def test_the_chosen_cluster_is_the_one_holding_the_mark(self):
        disc = self._disc({"LE_end": 400},
                          [cluster(1711, {1711: 9000}), cluster(400, {400: 7})])
        site = M.resolve_annotated_end(disc, None, announce=self.said.append)
        self.assertEqual(site.coord, 400)
        self.assertEqual(site.reads, 7)


if __name__ == "__main__":
    unittest.main()
