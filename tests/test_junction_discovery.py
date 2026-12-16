"""Unit tests for junction discovery, molecule collapse and targeting metrics.

The integration class at the bottom is the one that matters most: it runs
discovery against the three real datasets in `apps/ecoli_profiling/examples`
and asserts the junction site it finds matches that donor's own annotation --
which the code never reads. Those three cover a synthetic CAST, a natural
CAST whose junction is only ever in R2, and a bridge recombinase whose
junction sits across the plasmid origin. It skips when the examples are absent.
"""

import sys
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO))

from apps.ecoli_profiling import junction as J  # noqa: E402

EXAMPLES = REPO / "apps" / "ecoli_profiling" / "examples"


def write(path: Path, text: str) -> Path:
    path.write_text(text)
    return path


class DonorLoadingTest(unittest.TestCase):
    def setUp(self):
        import tempfile
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)

    def tearDown(self):
        self._tmp.cleanup()

    def test_fasta_is_refused_because_it_cannot_carry_the_end(self):
        """FASTA has no features, and the end now comes from the annotation."""
        p = write(self.tmp / "d.fasta", ">mydonor some text\nACGTACGTAA\nCCGG\n")
        with self.assertRaises(ValueError) as caught:
            J.load_donor(p)
        said = str(caught.exception)
        self.assertIn("FASTA", said)
        self.assertIn("LE_end", said)

    def test_genbank_sequence_and_topology(self):
        gb = ("LOCUS       toy    14 bp    DNA     circular SYN 01-JAN-2026\n"
              "FEATURES             Location/Qualifiers\n"
              "     misc_feature    1..4\n"
              '                     /label="Cargo"\n'
              "ORIGIN\n"
              "        1 acgtacgtaa ccgg\n"
              "//\n")
        donor = J.load_donor(write(self.tmp / "d.gb", gb))
        self.assertEqual(donor.seq, "ACGTACGTAACCGG")
        self.assertTrue(donor.circular)

    def test_linear_genbank_is_not_circular(self):
        gb = ("LOCUS       toy    4 bp    DNA     linear SYN 01-JAN-2026\n"
              "ORIGIN\n        1 acgt\n//\n")
        self.assertFalse(J.load_donor(write(self.tmp / "l.gb", gb)).circular)

    def test_unknown_extension_is_rejected(self):
        with self.assertRaises(ValueError):
            J.load_donor(write(self.tmp / "d.xyz", "ACGT"))

    def test_annotations_are_ignored(self):
        """The Cargo feature above must not influence anything."""
        gb = ("LOCUS       toy    14 bp    DNA     circular SYN 01-JAN-2026\n"
              "FEATURES             Location/Qualifiers\n"
              "     misc_feature    1..4\n"
              '                     /label="Cargo"\n'
              "ORIGIN\n        1 acgtacgtaa ccgg\n//\n")
        donor = J.load_donor(write(self.tmp / "d2.gb", gb))
        self.assertFalse(hasattr(donor, "features"))


class PlacementTest(unittest.TestCase):
    def setUp(self):
        # 120 bp with no internal repeats, so placements are unique
        import random
        rng = random.Random(7)
        self.seq = "".join(rng.choice("ACGT") for _ in range(120))
        self.donor = J.Donor("toy", self.seq, True)
        self.index = J.DonorIndex(self.donor)

    def test_plus_strand_placement_coordinates(self):
        read = self.seq[20:60]
        p = self.index.place(read)
        self.assertEqual(p.strand, "+")
        self.assertEqual(p.donor_start, 21)
        self.assertEqual(p.donor_end, 60)
        self.assertEqual((p.read_start, p.read_end), (0, 40))

    def test_minus_strand_placement_runs_backwards(self):
        p = self.index.place(J.revcomp(self.seq[20:60]))
        self.assertEqual(p.strand, "-")
        self.assertEqual(p.donor_start, 60)
        self.assertEqual(p.donor_end, 21)
        self.assertEqual(p.step, -1)

    def test_junction_across_the_plasmid_origin(self):
        """IS621's junction does this, so it is not a hypothetical."""
        read = self.seq[-25:] + self.seq[:25]
        p = self.index.place(read)
        self.assertEqual(p.donor_start, len(self.seq) - 24)
        self.assertEqual(p.donor_end, 25)
        self.assertEqual(p.length, 50)

    def test_donor_segment_at_the_read_3_prime_end(self):
        """The mate that reads *into* the transposon, as IF3A's R2 does."""
        # the flank's last base must differ from the donor base before the
        # junction, or the match legitimately extends into it -- see below
        before = self.seq[39]
        pad = next(b for b in "ACGT" if b != before) * 20
        read = pad + self.seq[40:80]
        p = self.index.place(read)
        self.assertEqual(p.read_start, 20)
        self.assertEqual(p.donor_start, 41)

    def test_a_matching_flank_base_extends_the_boundary(self):
        """Microhomology: where the flank happens to continue the donor, the
        boundary really is ambiguous, and the match runs one base further.
        With one dominant insertion site this is systematic, which is why ends
        are reported as a span and compared with a tolerance."""
        read = self.seq[39] + self.seq[40:80]
        p = self.index.place(read)
        self.assertEqual(p.read_start, 0)
        self.assertEqual(p.donor_start, 40)

    def test_short_match_below_min_anchor_is_not_placed(self):
        self.assertIsNone(self.index.place(self.seq[:8]))

    def test_repeat_makes_a_placement_ambiguous(self):
        """A transposon end is an array of binding sites; a short segment in
        one copy genuinely belongs to several, and must not be assigned."""
        unit = "ACGTTGCATTGACCTAGGAT"
        seq = "TTTT" + unit + "GGGG" + unit + "TTTT"
        index = J.DonorIndex(J.Donor("rep", seq, False))
        p = index.place(unit)
        self.assertTrue(p.ambiguous)
        self.assertEqual(p.alternatives, 1)

    def test_unique_match_is_not_ambiguous(self):
        self.assertFalse(self.index.place(self.seq[10:50]).ambiguous)


class PrimerTest(unittest.TestCase):
    def test_primer_found_through_a_stagger(self):
        primer = "ACGGTCATTGACCTAGGATC"
        reads = []
        for i, pad in enumerate(["", "A", "GG", "TCA", "GGCA"]):
            reads += [pad + primer + "ACGT" * (5 + i)] * 10
        model = J.detect_primer(reads, min_len=16)
        self.assertIn(primer[:16], model.sequence)
        self.assertGreaterEqual(model.max_stagger, 4)
        self.assertGreater(model.support, 0.9)

    def test_no_primer_on_the_tagmentation_side(self):
        import random
        rng = random.Random(3)
        reads = ["".join(rng.choice("ACGT") for _ in range(80)) for _ in range(200)]
        self.assertIsNone(J.detect_primer(reads))

    def test_donor_beyond_primer_counts_only_what_is_past_it(self):
        primer = J.PrimerModel("AAAACCCCGGGGTTTT", 0, 1.0)
        read = "AAAACCCCGGGGTTTT" + "ACGTACGTAC"
        placement = J.Placement("+", 0, len(read), 1, len(read))
        self.assertEqual(J.donor_beyond_primer(read, placement, primer), 10)

    def test_donor_beyond_primer_is_zero_for_a_primer_only_read(self):
        primer = J.PrimerModel("AAAACCCCGGGGTTTT", 0, 1.0)
        read = "AAAACCCCGGGGTTTT" + "ACGTACGTAC"
        placement = J.Placement("+", 0, 16, 1, 16)
        self.assertEqual(J.donor_beyond_primer(read, placement, primer), 0)


class ClusteringTest(unittest.TestCase):
    def make(self, coords, interior=1):
        return [J.Breakpoint(c, interior, 20, 40, "R1") for c in coords]

    def test_nearby_breakpoints_merge_on_the_mode(self):
        breaks = self.make([100] * 50 + [101] * 20 + [99] * 5)
        clusters = J.cluster_breakpoints(breaks, 1000)
        self.assertEqual(len(clusters), 1)
        self.assertEqual(clusters[0].coord, 100)
        self.assertEqual(clusters[0].reads, 75)

    def test_a_dense_run_does_not_chain_two_peaks_together(self):
        """Single linkage merged NovoCAST's primer artifact into its real end,
        because the coordinates between them were populated the whole way."""
        breaks = self.make([100] * 40 + list(range(101, 130)) + [130] * 40)
        clusters = J.cluster_breakpoints(breaks, 1000, window=3)
        peaks = sorted(c.coord for c in clusters if c.reads >= 40)
        self.assertEqual(peaks, [100, 130])

    def test_opposite_body_directions_do_not_merge(self):
        breaks = self.make([100] * 10, interior=1) + self.make([100] * 10, interior=-1)
        self.assertEqual(len(J.cluster_breakpoints(breaks, 1000)), 2)

    def test_a_boundary_at_the_primer_is_called_priming(self):
        clusters = J.cluster_breakpoints(self.make([500] * 40 + [620] * 40), 4000)
        primer = J.PrimerModel("ACGT", 0, 1.0,
                               placement=J.Placement("+", 0, 4, 497, 500))
        J.judge_clusters(clusters, {"R1": primer}, 4000)
        verdicts = {c.coord: c.verdict for c in clusters}
        self.assertEqual(verdicts[500], "primer-locked")
        self.assertEqual(verdicts[620], "end")

    def test_circular_distance_wraps(self):
        self.assertEqual(J.circular_distance(5, 3995, 4000), 10)


class BreakpointGeometryTest(unittest.TestCase):
    def test_donor_at_read_start_points_the_body_backwards(self):
        placement = J.Placement("+", 0, 30, 100, 129)
        bps = J.breakpoints_of("A" * 60, placement)
        self.assertEqual(len(bps), 1)
        self.assertEqual(bps[0].coord, 129)
        self.assertEqual(bps[0].interior, -1)
        self.assertEqual(bps[0].tail, 30)

    def test_donor_at_read_end_points_the_body_forwards(self):
        placement = J.Placement("+", 30, 60, 100, 129)
        bps = J.breakpoints_of("A" * 60, placement)
        self.assertEqual(bps[0].coord, 100)
        self.assertEqual(bps[0].interior, 1)

    def test_a_read_that_is_all_donor_has_no_boundary(self):
        placement = J.Placement("+", 0, 60, 100, 159)
        self.assertEqual(J.breakpoints_of("A" * 60, placement), [])


class ConsensusTest(unittest.TestCase):
    def test_constant_donor_then_divergence(self):
        """The cross-read comparison: reads share the donor and differ after it."""
        import random
        rng = random.Random(11)
        primer = "ACGTTGCATTGACCTAGGAT"
        shared = "TTACCGGATCAGGTTACCAG"          # 20 bp of donor past the primer
        reads = [primer + shared + "".join(rng.choice("ACGT") for _ in range(40))
                 for _ in range(300)]
        cons = J.consensus_from_anchor(reads, primer)
        self.assertGreaterEqual(cons.agreement_break(0.8), len(primer) + len(shared))

    def test_immediate_divergence_when_nothing_is_shared(self):
        import random
        rng = random.Random(12)
        primer = "ACGTTGCATTGACCTAGGAT"
        reads = [primer + "".join(rng.choice("ACGT") for _ in range(40))
                 for _ in range(300)]
        self.assertLessEqual(J.consensus_from_anchor(reads, primer).agreement_break(0.8),
                             len(primer) + 2)


class RepeatProfileTest(unittest.TestCase):
    def test_a_tandem_repeat_scores_high_at_its_period(self):
        unit = "ACGTTGCATTGACCTAGGAT"          # 20 bp
        donor = J.Donor("rep", unit * 6, False)
        profile = dict(J.repeat_profile(donor, 1, 1))
        self.assertGreater(profile[20], 0.95)

    def test_random_sequence_scores_low(self):
        import random
        rng = random.Random(5)
        donor = J.Donor("rnd", "".join(rng.choice("ACGT") for _ in range(200)), False)
        self.assertLess(max(v for _o, v in J.repeat_profile(donor, 1, 1)), 0.6)


class TargetingTest(unittest.TestCase):
    def setUp(self):
        import random
        rng = random.Random(2)
        self.genome = {"chr": "".join(rng.choice("ACGT") for _ in range(50000))}
        self.guide = self.genome["chr"][10000:10020]

    def test_anchor_found_on_the_plus_strand(self):
        from core import targeting
        hits = targeting.find_anchors(self.guide, self.genome)
        self.assertEqual(len(hits), 1)
        self.assertEqual((hits[0].start, hits[0].strand), (10000, "+"))
        self.assertEqual(hits[0].frame_start, 10019)

    def test_anchor_found_on_the_minus_strand(self):
        from core import targeting
        hits = targeting.find_anchors(targeting.revcomp(self.guide), self.genome)
        self.assertEqual(hits[0].strand, "-")
        self.assertEqual(hits[0].frame_start, 10000)

    def test_offsets_have_the_same_sign_on_both_strands(self):
        """Without the frame flip, plus- and minus-strand targets give mirror
        histograms that cancel when pooled."""
        from core import targeting
        plus = targeting.find_anchors(self.guide, self.genome)[0]
        minus = targeting.find_anchors(targeting.revcomp(self.guide), self.genome)[0]
        self.assertEqual(targeting.signed_offset(plus.frame_start + 71, plus), 71)
        self.assertEqual(targeting.signed_offset(minus.frame_start - 71, minus), 71)

    def test_fitted_mode_recovers_a_planted_offset(self):
        """The replacement for INSERTION_DISTANCE: the number is measured."""
        from core import targeting
        import random
        rng = random.Random(4)
        offsets = [71 + int(rng.gauss(0, 4)) for _ in range(400)]
        mode = targeting.fitted_mode(offsets)
        self.assertTrue(mode.reliable)
        self.assertLessEqual(abs(mode.centre - 71), 10)

    def test_fitted_mode_recovers_a_zero_offset(self):
        """A bridge recombinase inserts within its target site, not 71 bp away."""
        from core import targeting
        import random
        rng = random.Random(4)
        offsets = [int(rng.gauss(0, 3)) for _ in range(400)]
        self.assertLessEqual(abs(targeting.fitted_mode(offsets).centre), 10)

    def test_mode_is_flagged_unreliable_when_thin(self):
        from core import targeting
        self.assertFalse(targeting.fitted_mode([71, 72, 70]).reliable)

    def test_window_fraction_and_curve(self):
        from core import targeting
        offsets = [0, 10, 400, 600, 20000]
        self.assertAlmostEqual(targeting.window_fraction(offsets, 500), 0.6)
        curve = dict(targeting.window_curve(offsets))
        self.assertAlmostEqual(curve[100], 0.4)
        self.assertAlmostEqual(curve[1000], 0.8)

    def test_fold_enrichment_is_above_one_when_concentrated(self):
        from core import targeting
        offsets = [0] * 100
        self.assertGreater(targeting.fold_enrichment(offsets, 4_600_000), 1000)

    def test_report_skips_cleanly_when_the_guide_is_absent(self):
        from core import targeting
        rep = targeting.report("TTTTTTTTTTTTTTTTTTTTTTTT", [], self.genome)
        self.assertIn("not found", rep.note)
        self.assertIsNone(rep.anchor)


class MoleculeTest(unittest.TestCase):
    def calls(self, specs):
        from apps.ecoli_profiling.molecules import PairCall
        out = []
        for i, (ins, distal) in enumerate(specs):
            out.append(PairCall(name=f"r{i}", cls="junction", ref="chr",
                                ins0=ins, strand="+", distal0=distal))
        return out

    def test_duplicates_sharing_a_cut_site_collapse(self):
        from apps.ecoli_profiling import molecules as M
        mols = M.collapse(self.calls([(100, 400)] * 5), window=0)
        self.assertEqual(len(mols), 1)
        self.assertEqual(mols[0].reads, 5)

    def test_different_cut_sites_are_different_molecules(self):
        from apps.ecoli_profiling import molecules as M
        mols = M.collapse(self.calls([(100, 400), (100, 500)]), window=0)
        self.assertEqual(len(mols), 2)

    def test_boundary_smear_merges_within_the_window(self):
        """A recombinase's core makes the same event read 2-3 bp apart."""
        from apps.ecoli_profiling import molecules as M
        mols = M.collapse(self.calls([(100, 400)] * 4 + [(102, 400)]), window=3)
        self.assertEqual(len(mols), 1)
        self.assertEqual(mols[0].reads, 5)
        self.assertEqual(mols[0].ins0, 100)

    def test_smear_is_kept_apart_with_window_zero(self):
        from apps.ecoli_profiling import molecules as M
        self.assertEqual(len(M.collapse(self.calls([(100, 400), (102, 400)]),
                                        window=0)), 2)

    def test_smear_does_not_merge_across_cut_sites(self):
        from apps.ecoli_profiling import molecules as M
        self.assertEqual(len(M.collapse(self.calls([(100, 400), (102, 900)]),
                                        window=3)), 2)

    def test_duplication_summary(self):
        from apps.ecoli_profiling import molecules as M
        mols = M.collapse(self.calls([(100, 400)] * 9 + [(200, 700)]), window=0)
        s = M.duplication_summary(mols)
        self.assertEqual(s["molecules"], 2)
        self.assertEqual(s["reads"], 10)
        self.assertAlmostEqual(s["duplication_rate"], 0.8)

    def test_site_counts_aggregate_molecules_and_reads(self):
        from apps.ecoli_profiling import molecules as M
        mols = M.collapse(self.calls([(100, 400), (100, 500), (100, 500)]), window=0)
        sites = M.site_counts(mols)
        self.assertEqual(len(sites), 1)
        self.assertEqual(sites[0][3], 2)      # molecules
        self.assertEqual(sites[0][4], 3)      # reads


@unittest.skipUnless(EXAMPLES.exists(), "example datasets not present")
class RealDatasetDiscoveryTest(unittest.TestCase):
    """Discovery must land on each donor's annotated site, having read none.

    These three are the regression anchor for the whole approach. If a change
    moves any of these coordinates, it has changed what the pipeline calls a
    junction.
    """

    CASES = [
        # folder, donor file, R1, R2, expected site, tolerance, note
        ("novoCAST_flit03", "novoCAST_donor.gb",
         "29_S29_L001_R1_001.fastq.gz", "29_S29_L001_R2_001.fastq.gz",
         2343, 3, "annotated misc_feature 2212..2343"),
        ("if3a", "if3a_sternberg_pdonor.gb",
         "IF3A-D1A-TnSeq_S8_L001_R1_001.fastq.gz",
         "IF3A-D1A-TnSeq_S8_L001_R2_001.fastq.gz",
         1010, 3, "annotated LE tip 1010; junction only ever in R2"),
        ("IS621", "022_is621donor_kanr_jab.gb",
         "IS621-t4_S4_L001_R1_001.fastq.gz", "IS621-t4_S4_L001_R2_001.fastq.gz",
         2963, 4, "annotated misc_feature 2961..2974; spans the plasmid origin"),
    ]

    def _discover(self, folder, donor, r1, r2):
        base = EXAMPLES / folder
        for f in (donor, r1, r2):
            if not (base / f).exists():
                self.skipTest(f"missing {base / f}")
        return J.discover(base / donor, base / r1, base / r2, sample=20000)

    def test_each_dataset_finds_its_annotated_site(self):
        for folder, donor, r1, r2, expected, tol, note in self.CASES:
            with self.subTest(folder):
                disc = self._discover(folder, donor, r1, r2)
                site = disc.primed_end
                self.assertIsNotNone(site, f"{folder}: no site called")
                self.assertLessEqual(
                    abs(site.coord - expected), tol,
                    f"{folder}: called donor {site.coord}, expected ~{expected} ({note})")

    def test_if3a_junction_is_carried_only_by_r2(self):
        """Its primer is 72 bp inside the end and the reads are 76 nt, so R1
        cannot reach the genome. If this ever flips, the geometry changed."""
        disc = self._discover("if3a", "if3a_sternberg_pdonor.gb",
                              "IF3A-D1A-TnSeq_S8_L001_R1_001.fastq.gz",
                              "IF3A-D1A-TnSeq_S8_L001_R2_001.fastq.gz")
        self.assertEqual(set(disc.primed_end.mates), {"R2"})

    def test_novocast_junction_is_carried_by_both_mates(self):
        disc = self._discover("novoCAST_flit03", "novoCAST_donor.gb",
                              "29_S29_L001_R1_001.fastq.gz",
                              "29_S29_L001_R2_001.fastq.gz")
        self.assertEqual(set(disc.primed_end.mates), {"R1", "R2"})

    def test_priming_artifacts_are_separated_not_called_as_ends(self):
        """On IF3A the artifact outnumbers the real end; if it is ever promoted
        to a called end, the pipeline is reporting mispriming as insertions."""
        disc = self._discover("if3a", "if3a_sternberg_pdonor.gb",
                              "IF3A-D1A-TnSeq_S8_L001_R1_001.fastq.gz",
                              "IF3A-D1A-TnSeq_S8_L001_R2_001.fastq.gz")
        self.assertTrue(disc.artifacts, "expected a primer-locked pile")
        self.assertGreater(disc.artifacts[0].reads, disc.primed_end.reads)
        for cluster in disc.ends:
            self.assertGreater(cluster.primer_distance, 12)

    def test_if3a_end_is_flagged_as_repetitive(self):
        """Three TnsB sites, 60% self-identity at a 20 bp offset."""
        disc = self._discover("if3a", "if3a_sternberg_pdonor.gb",
                              "IF3A-D1A-TnSeq_S8_L001_R1_001.fastq.gz",
                              "IF3A-D1A-TnSeq_S8_L001_R2_001.fastq.gz")
        site = disc.primed_end
        worst = J.repeat_profile(disc.donor, site.coord, site.interior)[0]
        self.assertGreaterEqual(worst[1], 0.5)


if __name__ == "__main__":
    unittest.main(verbosity=2)
