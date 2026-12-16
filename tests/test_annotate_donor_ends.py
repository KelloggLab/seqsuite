"""Converting a donor to GenBank and marking the transposed base.

The pipeline refuses a FASTA donor because it cannot carry the end mark, so
this script is the way in. The mark it writes decides every reported insertion
coordinate, which is why lifting one from a related plasmid refuses an
ambiguous match instead of taking the first: the A24 donor keeps a second copy
of its LE, and the first hit there is a base no read ever ends on.
"""

import random
import tempfile
import unittest
from pathlib import Path

from apps.ecoli_profiling import annotate_donor_ends as A
from apps.ecoli_profiling import junction as J

RC = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(RC)[::-1]


def random_seq(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def gb(tmp, name, seq, features=(), circular=True):
    lines = [f"LOCUS       {name}    {len(seq)} bp    DNA     "
             f"{'circular' if circular else 'linear'} SYN 01-JAN-1980",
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


def fasta(tmp, name, seq):
    p = Path(tmp) / f"{name}.fa"
    p.write_text(f">{name}\n" + "\n".join(
        seq[i:i + 70] for i in range(0, len(seq), 70)) + "\n")
    return p


class ConvertTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.seq = random_seq(900, 1)

    def test_a_fasta_becomes_a_genbank_the_pipeline_can_read(self):
        p = fasta(self.tmp, "d", self.seq)
        out = Path(self.tmp) / "d.gb"
        A.main([str(p), "-o", str(out), "--le-end", "400"])
        donor = J.load_donor(out)
        self.assertEqual(donor.seq, self.seq)
        self.assertEqual(donor.ends, {"LE_end": 400})
        self.assertTrue(donor.circular)

    def test_conversion_without_a_mark_still_writes_the_sequence(self):
        """A donor with no end yet is still worth converting; the pipeline
        will refuse it later, which is the intended order of events."""
        p = fasta(self.tmp, "d", self.seq)
        out = Path(self.tmp) / "d.gb"
        A.main([str(p), "-o", str(out)])
        donor = J.load_donor(out)
        self.assertEqual(donor.seq, self.seq)
        self.assertEqual(donor.ends, {})

    def test_linear_topology_is_carried_through(self):
        p = fasta(self.tmp, "d", self.seq)
        out = Path(self.tmp) / "d.gb"
        A.main([str(p), "-o", str(out), "--le-end", "400", "--linear"])
        self.assertFalse(J.load_donor(out).circular)

    def test_an_existing_output_is_not_clobbered_silently(self):
        p = fasta(self.tmp, "d", self.seq)
        out = Path(self.tmp) / "d.gb"
        out.write_text("precious\n")
        with self.assertRaises(SystemExit):
            A.main([str(p), "-o", str(out), "--le-end", "400"])
        self.assertEqual(out.read_text(), "precious\n")

    def test_a_coordinate_off_the_end_is_refused(self):
        p = fasta(self.tmp, "d", self.seq)
        with self.assertRaises(SystemExit):
            A.main([str(p), "-o", str(Path(self.tmp) / "x.gb"),
                    "--le-end", "9999"])


class LiftTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def test_the_mark_lands_on_the_matching_base(self):
        ref = random_seq(1200, 2)
        # a target that shares 300 bp around the reference's base 500
        target = random_seq(200, 3) + ref[350:650] + random_seq(200, 4)
        here = A.lift(ref, 500, target, flank=25, circular=False)
        self.assertEqual(target[here - 1], ref[499])
        self.assertEqual(here, 200 + (500 - 350))

    def test_a_reverse_complemented_target_is_found_too(self):
        ref = random_seq(1200, 5)
        target = random_seq(100, 6) + rc(ref[350:650]) + random_seq(100, 7)
        here = A.lift(ref, 500, target, flank=25, circular=False)
        self.assertEqual(target[here - 1], rc(ref[499]))

    def test_a_context_appearing_twice_is_refused_not_guessed(self):
        """The A24 donor keeps a second LE copy; the first hit is the wrong one."""
        ref = random_seq(1200, 8)
        shared = ref[400:600]
        target = random_seq(100, 9) + shared + random_seq(100, 10) + shared
        with self.assertRaises(ValueError) as caught:
            A.lift(ref, 500, target, flank=25, circular=False)
        self.assertIn("more than once", str(caught.exception))

    def test_a_context_that_is_absent_is_an_error(self):
        with self.assertRaises(ValueError) as caught:
            A.lift(random_seq(800, 11), 400, random_seq(800, 12),
                   flank=25, circular=False)
        self.assertIn("not in the target", str(caught.exception))

    def test_lifting_wraps_the_origin_on_a_circular_donor(self):
        ref = random_seq(600, 13)
        # base 5 has its context split across the origin
        target = ref[300:] + ref[:300]           # the same plasmid, rotated
        here = A.lift(ref, 5, target, flank=25, circular=True)
        self.assertEqual(target[here - 1], ref[4])

    def test_the_cli_lifts_both_ends(self):
        ref_seq = random_seq(1500, 14)
        ref = gb(self.tmp, "ref", ref_seq,
                 [("400..400", "LE_end"), ("1100..1100", "RE_end")])
        target_seq = random_seq(80, 15) + ref_seq[200:1300] + random_seq(80, 16)
        p = fasta(self.tmp, "target", target_seq)
        out = Path(self.tmp) / "target.gb"
        A.main([str(p), "--lift-from", str(ref), "-o", str(out), "--linear"])
        ends = J.load_donor(out).ends
        self.assertEqual(ends["LE_end"], 80 + (400 - 200))
        self.assertEqual(ends["RE_end"], 80 + (1100 - 200))

    def test_lifting_from_an_unmarked_reference_is_an_error(self):
        ref = gb(self.tmp, "ref", random_seq(900, 17), [("100..300", "LE")])
        p = fasta(self.tmp, "t", random_seq(900, 18))
        with self.assertRaises(SystemExit):
            A.main([str(p), "--lift-from", str(ref),
                    "-o", str(Path(self.tmp) / "t.gb")])


class SpansAreNotEndsTest(unittest.TestCase):
    """Which edge of an end repeat is transposed cannot be inferred: on one
    donor it is the feature's lower coordinate, on another the higher."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def test_a_donor_with_only_spans_is_refused_with_both_candidates(self):
        p = gb(self.tmp, "d", random_seq(900, 19),
               [("336..550", "AcCAST_LE"), ("700..880", "AcCAST_RE")])
        with self.assertRaises(SystemExit) as caught:
            A.main([str(p)])
        self.assertIn("cannot be inferred", str(caught.exception))

    def test_the_spans_are_reported_so_the_user_can_choose(self):
        p = gb(self.tmp, "d", random_seq(900, 20), [("336..550", "LE")])
        _, _, _, ends, spans = A.read_any(p)
        self.assertEqual(ends, {})
        self.assertEqual(spans, ["LE 336..550"])


class UpdateInPlaceTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def test_adding_a_mark_leaves_everything_else_byte_for_byte(self):
        seq = random_seq(900, 21)
        p = gb(self.tmp, "d", seq, [("1..500", "Cargo")])
        before = p.read_text()
        A.main([str(p), "--le-end", "336"])
        after = p.read_text()
        added = [l for l in after.splitlines() if l not in before.splitlines()]
        self.assertEqual(len(added), 2)
        self.assertEqual(J.load_donor(p).ends, {"LE_end": 336})
        self.assertEqual(J.load_donor(p).seq, seq)

    def test_a_backup_is_kept(self):
        p = gb(self.tmp, "d", random_seq(900, 22))
        A.main([str(p), "--le-end", "336"])
        self.assertTrue(Path(str(p) + ".before-end-mark").exists())

    def test_a_wrong_mark_is_corrected_in_place(self):
        p = gb(self.tmp, "d", random_seq(900, 23), [("500..500", "LE_end")])
        A.main([str(p), "--le-end", "336", "--no-backup"])
        self.assertEqual(J.load_donor(p).ends, {"LE_end": 336})

    def test_a_genbank_with_nothing_to_do_is_an_error(self):
        p = gb(self.tmp, "d", random_seq(900, 24))
        with self.assertRaises(SystemExit):
            A.main([str(p)])


class LocateFromSequenceTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def test_the_last_base_of_the_probe_is_the_mark(self):
        seq = random_seq(900, 25)
        self.assertEqual(A.locate(seq, seq[300:340], circular=False), 340)

    def test_a_probe_occurring_twice_is_refused(self):
        seq = random_seq(400, 26)
        with self.assertRaises(ValueError):
            A.locate(seq + seq, seq[100:140], circular=False)

    def test_the_cli_takes_a_sequence(self):
        seq = random_seq(900, 27)
        p = fasta(self.tmp, "d", seq)
        out = Path(self.tmp) / "d.gb"
        A.main([str(p), "-o", str(out), "--le-seq", seq[300:340], "--linear"])
        self.assertEqual(J.load_donor(out).ends, {"LE_end": 340})


if __name__ == "__main__":
    unittest.main()
