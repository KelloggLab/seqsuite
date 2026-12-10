"""End-to-end test: does the pipeline recover insertions we planted ourselves?

This runs the real `apps/ecoli_profiling/map_junction_insertions.py` -- real
bwa, real samtools -- over a synthetic paired dataset with known insertion
sites, known PCR duplicates and three kinds of planted decoy, then checks the
output against the answer key.

It replaces the test of the same name that drove the old single-read,
cutadapt-based interface (`--fastq`, `--donor-seq`, `--donor-side`). That
interface is gone: it required the user to paste a junction-proximal donor
sequence, and got no warning when the paste was wrong. The decoys here are the
failure modes that cost us on real data:

* **primer-only pairs** -- the primer followed straight by genomic sequence,
  with no donor beyond the primer. On the IF3A dataset these are 68% of reads,
  and the old pipeline reported them as insertions because cutadapt trimmed
  the primer and kept whatever followed. They must not be called junctions.
* **donor-only pairs** -- free plasmid, no genomic sequence at all.
* **genome-only pairs** -- background with no donor.

`tests/test_junction_discovery.py` covers the units, and checks discovery
against the three real example datasets.

Needs bwa, samtools and pysam; skips without them.
"""

import csv
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO))

REQUIRED_TOOLS = ["bwa", "samtools"]


def missing_requirements():
    missing = [t for t in REQUIRED_TOOLS if shutil.which(t) is None]
    try:
        import pysam  # noqa: F401
    except ImportError:
        missing.append("pysam")
    return missing


_MISSING = missing_requirements()

GENOME_LEN = 60_000
DONOR_LEN = 3_000
#: The transposon end the library reads out through, 1-based on the donor.
TIP = 2_000
#: The primer sits this far inside the end, so R1 crosses the junction -- the
#: NovoCAST geometry. (IF3A's primer is 72 bp inside with 76 nt reads, so its
#: R1 never arrives; that case is covered against the real data.)
PRIMER_INSET = 30
PRIMER_LEN = 20
READ_LEN = 120
FLANK = 60

SITES = [8_000, 17_500, 29_000, 41_250, 52_000]
FRAGMENTS = [220, 300, 380]        # one molecule per fragment length per site
DUPES = [3, 2, 4]                  # reads sequenced from each of them

N_PRIMER_ONLY = 12
N_DONOR_ONLY = 9
N_GENOME_ONLY = 8

_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(_COMPLEMENT)[::-1]


def build(outdir: Path) -> dict:
    """Write genome, donor and paired FASTQs; return the answer key."""
    rng = random.Random(20260101)
    genome = "".join(rng.choice("ACGT") for _ in range(GENOME_LEN))
    donor = "".join(rng.choice("ACGT") for _ in range(DONOR_LEN))

    primer = donor[TIP - PRIMER_INSET - PRIMER_LEN:TIP - PRIMER_INSET]
    inside = donor[TIP - PRIMER_INSET:TIP]          # donor between primer and tip

    r1_records, r2_records = [], []

    def emit(name, s1, s2):
        r1_records.append((name, s1))
        r2_records.append((name, s2))

    expected = []
    for site in SITES:
        for frag, dupes in zip(FRAGMENTS, DUPES):
            cut = site + frag - 1
            expected.append({"ins0": site, "distal0": cut, "reads": dupes})
            for k in range(dupes):
                stagger = "ACGT"[:k % 4]
                r1 = (stagger + primer + inside + genome[site:site + FLANK])[:READ_LEN]
                r2 = rc(genome[site:cut + 1])[:READ_LEN]
                emit(f"ins_{site}_{frag}_{k}", r1, r2)

    # decoy 1: primer, then genomic sequence, no donor beyond the primer
    for i in range(N_PRIMER_ONLY):
        pos = 3_000 + i * 311
        r1 = (primer + genome[pos:pos + READ_LEN])[:READ_LEN]
        r2 = rc(genome[pos:pos + 250])[:READ_LEN]
        emit(f"decoy_primer_only_{i}", r1, r2)

    # decoy 2: free donor plasmid, no genomic sequence anywhere
    for i in range(N_DONOR_ONLY):
        start = TIP - PRIMER_INSET - PRIMER_LEN
        r1 = (primer + donor[start + PRIMER_LEN:start + PRIMER_LEN + READ_LEN])[:READ_LEN]
        r2 = rc(donor[start:start + 260])[:READ_LEN]
        emit(f"decoy_donor_only_{i}", r1, r2)

    # decoy 3: plain genomic background, no donor at all
    for i in range(N_GENOME_ONLY):
        pos = 1_000 + i * 907
        emit(f"decoy_genome_only_{i}",
             genome[pos:pos + READ_LEN], rc(genome[pos:pos + 280])[:READ_LEN])

    genome_fa = outdir / "toy_genome.fasta"
    with genome_fa.open("w") as fh:
        fh.write(">chrTest\n")
        for i in range(0, len(genome), 70):
            fh.write(genome[i:i + 70] + "\n")

    donor_gb = outdir / "toy_donor.gb"
    with donor_gb.open("w") as fh:
        fh.write(f"LOCUS       toy_donor    {len(donor)} bp    DNA     "
                 "circular SYN 01-JAN-2026\n")
        # A deliberately misleading annotation: nothing may read it.
        fh.write("FEATURES             Location/Qualifiers\n")
        fh.write("     misc_feature    1..500\n")
        fh.write('                     /label="Cargo"\n')
        fh.write("ORIGIN\n")
        for i in range(0, len(donor), 60):
            fh.write(f"{i + 1:>9} {donor[i:i + 60].lower()}\n")
        fh.write("//\n")

    for path, records in ((outdir / "toy_R1.fastq", r1_records),
                          (outdir / "toy_R2.fastq", r2_records)):
        with path.open("w") as fh:
            for name, seq in records:
                fh.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")

    return {
        "genome_fasta": genome_fa, "donor_gb": donor_gb,
        "r1": outdir / "toy_R1.fastq", "r2": outdir / "toy_R2.fastq",
        "expected": expected, "tip": TIP, "primer": primer,
        "n_pairs": len(r1_records),
        "n_junction_reads": sum(d for _ in SITES for d in DUPES),
        "n_molecules": len(SITES) * len(FRAGMENTS),
    }


@unittest.skipIf(_MISSING, f"missing: {', '.join(_MISSING)}")
class JunctionPipelineTest(unittest.TestCase):
    """One pipeline run, many assertions about its output."""

    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory()
        work = Path(cls._tmp.name)
        cls.truth = build(work)
        cls.outdir = work / "out"
        proc = subprocess.run(
            [sys.executable,
             str(REPO / "apps" / "ecoli_profiling" / "map_junction_insertions.py"),
             "--donor", str(cls.truth["donor_gb"]),
             "--ref", str(cls.truth["genome_fasta"]),
             "--r1", str(cls.truth["r1"]), "--r2", str(cls.truth["r2"]),
             "--outdir", str(cls.outdir), "--cores", "2", "--sample", "500"],
            capture_output=True, text=True)
        if proc.returncode != 0:
            raise AssertionError(
                f"pipeline failed (exit {proc.returncode}):\n{proc.stderr[-4000:]}")
        cls.stdout = proc.stdout
        cls.molecules = cls._read(cls.outdir / "toy_R1.molecules.tsv")
        cls.reads = cls._read(cls.outdir / "toy_R1.reads.tsv")
        cls.sites = cls._read(cls.outdir / "toy_R1.sites.tsv")

    @staticmethod
    def _read(path):
        with path.open() as fh:
            return list(csv.DictReader(fh, delimiter="\t"))

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()

    # -- discovery -------------------------------------------------------

    def test_the_planted_end_is_discovered(self):
        self.assertIn(f"donor junction site used: {self.truth['tip']}", self.stdout)

    def test_the_misleading_cargo_annotation_is_ignored(self):
        """The donor says Cargo is 1..500; the end is at 2000. If anything ever
        starts reading annotations, this catches it."""
        self.assertNotIn("donor junction site used: 500", self.stdout)

    # -- schema ----------------------------------------------------------

    def test_molecule_columns(self):
        self.assertEqual(list(self.molecules[0].keys()),
                         ["ref", "ins0", "ins1", "strand", "distal0",
                          "frag_len", "reads"])

    def test_expected_output_files_exist(self):
        for name in ["toy_R1.molecules.tsv", "toy_R1.reads.tsv",
                     "toy_R1.sites.tsv", "toy_R1.bounded.tsv", "toy_R1.qc.txt"]:
            self.assertTrue((self.outdir / name).exists(), f"missing {name}")

    def test_ins1_is_ins0_plus_one(self):
        for row in self.molecules:
            self.assertEqual(int(row["ins1"]), int(row["ins0"]) + 1)

    def test_bam_is_cleaned_up(self):
        self.assertFalse((self.outdir / "toy_R1.namesorted.bam").exists())

    # -- the insertions themselves ---------------------------------------

    def test_every_planted_site_is_recovered(self):
        got = {int(r["ins0"]) for r in self.molecules}
        for site in SITES:
            self.assertTrue(any(abs(site - g) <= 2 for g in got),
                            f"planted site {site} not recovered; got {sorted(got)}")

    def test_no_unplanted_sites_are_reported(self):
        for row in self.molecules:
            pos = int(row["ins0"])
            self.assertTrue(any(abs(pos - s) <= 2 for s in SITES),
                            f"unexpected insertion called at {pos}")

    def test_molecule_count_matches_what_was_planted(self):
        self.assertEqual(len(self.molecules), self.truth["n_molecules"])

    def test_fragment_lengths_are_recovered(self):
        got = sorted({int(r["frag_len"]) for r in self.molecules})
        for frag in FRAGMENTS:
            self.assertTrue(any(abs(frag - g) <= 2 for g in got),
                            f"fragment length {frag} not recovered; got {got}")

    def test_duplicates_collapse_onto_their_molecule(self):
        """The point of counting molecules rather than reads."""
        self.assertEqual(sum(int(r["reads"]) for r in self.molecules),
                         self.truth["n_junction_reads"])
        self.assertGreater(self.truth["n_junction_reads"], len(self.molecules))

    def test_read_counts_per_molecule_are_exact(self):
        got = sorted(int(r["reads"]) for r in self.molecules)
        self.assertEqual(got, sorted(DUPES * len(SITES)))

    def test_sites_aggregate_the_molecules(self):
        self.assertEqual(len(self.sites), len(SITES))
        for row in self.sites:
            self.assertEqual(int(row["molecules"]), len(FRAGMENTS))

    # -- the decoys ------------------------------------------------------

    def test_no_decoy_is_called_a_junction(self):
        leaked = sorted(r["read_id"] for r in self.reads
                        if not r["read_id"].startswith("ins_"))
        self.assertEqual(leaked, [])

    def test_primer_only_decoys_are_classified_as_such(self):
        """The failure that made the old pipeline report mispriming as signal."""
        self.assertIn(f"primer_only    {N_PRIMER_ONLY:>10,}".replace(",", ","),
                      self.stdout.replace("  primer_only", "primer_only"))

    def test_donor_only_decoys_are_counted_and_discarded(self):
        self.assertRegex(self.stdout, rf"donor_only\s+{N_DONOR_ONLY}\b")

    def test_genome_only_decoys_are_counted_and_discarded(self):
        self.assertRegex(self.stdout, rf"genome_only\s+{N_GENOME_ONLY}\b")

    def test_every_pair_is_classified_exactly_once(self):
        import re
        total = 0
        for cls in ("junction", "bounded", "donor_only", "primer_only",
                    "backbone", "genome_only", "unassignable"):
            m = re.search(rf"{cls}\s+([\d,]+)", self.stdout)
            self.assertIsNotNone(m, f"{cls} missing from the QC summary")
            total += int(m.group(1).replace(",", ""))
        self.assertEqual(total, self.truth["n_pairs"])

    # -- quality control -------------------------------------------------

    def test_qc_reports_duplication(self):
        self.assertIn("duplication rate:", self.stdout)
        self.assertIn("reads per molecule:", self.stdout)

    def test_qc_notes_the_absent_guide(self):
        self.assertIn("no --guide given", self.stdout)


try:
    import matplotlib  # noqa: F401
    _HAS_MPL = True
except ImportError:
    _HAS_MPL = False


@unittest.skipIf(_MISSING, f"missing: {', '.join(_MISSING)}")
@unittest.skipUnless(_HAS_MPL, "matplotlib is not installed")
class ProfilePlotTest(unittest.TestCase):
    """The mapper draws the reads-and-molecules profile without being asked."""

    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory()
        work = Path(cls._tmp.name)
        cls.truth = build(work)
        cls.outdir = work / "out"
        proc = subprocess.run(
            [sys.executable,
             str(REPO / "apps" / "ecoli_profiling" / "map_junction_insertions.py"),
             "--donor", str(cls.truth["donor_gb"]),
             "--ref", str(cls.truth["genome_fasta"]),
             "--r1", str(cls.truth["r1"]), "--r2", str(cls.truth["r2"]),
             "--outdir", str(cls.outdir), "--cores", "2", "--sample", "500",
             "--plot-bin", "5000"],
            capture_output=True, text=True)
        if proc.returncode != 0:
            raise AssertionError(
                f"pipeline failed (exit {proc.returncode}):\n{proc.stderr[-4000:]}")
        cls.stdout = proc.stdout

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()

    def test_a_profile_png_is_written(self):
        png = self.outdir / "toy_R1.profile.png"
        self.assertTrue(png.exists(), "no profile PNG")
        self.assertGreater(png.stat().st_size, 5000, "PNG looks empty")

    def test_the_png_is_a_png(self):
        png = self.outdir / "toy_R1.profile.png"
        self.assertEqual(png.read_bytes()[:8], b"\x89PNG\r\n\x1a\n")

    def test_the_run_reports_both_units(self):
        self.assertRegex(self.stdout,
                         r"profile: [\d,]+ reads / [\d,]+ molecules")

    def test_no_plot_suppresses_it(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            subprocess.run(
                [sys.executable,
                 str(REPO / "apps" / "ecoli_profiling" / "map_junction_insertions.py"),
                 "--donor", str(self.truth["donor_gb"]),
                 "--ref", str(self.truth["genome_fasta"]),
                 "--r1", str(self.truth["r1"]), "--r2", str(self.truth["r2"]),
                 "--outdir", str(out), "--cores", "2", "--sample", "500",
                 "--no-plot"],
                capture_output=True, text=True, check=True)
            self.assertFalse((out / "toy_R1.profile.png").exists())

    def test_the_two_axes_are_locked_to_the_duplication_rate(self):
        """The summary states the ratio the right axis is divided by."""
        sys.path.insert(0, str(REPO / "apps" / "ecoli_profiling"))
        import plot_profile
        with tempfile.TemporaryDirectory() as tmp:
            png = Path(tmp) / "p.png"
            summary = plot_profile.plot_tsv(
                self.outdir / "toy_R1.molecules.tsv", png,
                unit="both", bin_size=5000)
            self.assertIn("reads per molecule", summary)
            self.assertTrue(png.exists())

    def test_fraction_is_refused_for_both(self):
        """Two locked axes cannot each be a fraction of their own total."""
        sys.path.insert(0, str(REPO / "apps" / "ecoli_profiling"))
        import plot_profile
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(SystemExit):
                plot_profile.main([
                    "--tsv", str(self.outdir / "toy_R1.molecules.tsv"),
                    "--unit", "both", "--fraction",
                    "--out", str(Path(tmp) / "p.png")])


#: A long-primer library: the donor side of R1 is longer than the genomic side,
#: which is the geometry that sends the whole read to the donor contig. The
#: AcCAST libraries are built this way -- 80 nt primer, at most 70 bp of genome
#: after it -- and the aligner put 100% of their junction reads on the donor.
LP_PRIMER_LEN = 80
LP_FLANK = 30
LP_SITES = [9_000, 23_500, 44_000]


def build_long_primer(outdir: Path) -> dict:
    """Like `build`, but with the donor side of R1 longer than the genomic side."""
    rng = random.Random(20260615)
    genome = "".join(rng.choice("ACGT") for _ in range(GENOME_LEN))
    donor = "".join(rng.choice("ACGT") for _ in range(DONOR_LEN))

    primer = donor[TIP - PRIMER_INSET - LP_PRIMER_LEN:TIP - PRIMER_INSET]
    inside = donor[TIP - PRIMER_INSET:TIP]

    r1_records, r2_records, expected = [], [], []
    for site in LP_SITES:
        for frag, dupes in zip(FRAGMENTS, DUPES):
            cut = site + frag - 1
            expected.append({"ins0": site, "distal0": cut, "reads": dupes})
            for k in range(dupes):
                r1 = (primer + inside + genome[site:site + LP_FLANK])
                r2 = rc(genome[site:cut + 1])[:READ_LEN]
                r1_records.append((f"lp_{site}_{frag}_{k}", r1))
                r2_records.append((f"lp_{site}_{frag}_{k}", r2))

    genome_fa = outdir / "lp_genome.fasta"
    with genome_fa.open("w") as fh:
        fh.write(">chrLP\n")
        for i in range(0, len(genome), 70):
            fh.write(genome[i:i + 70] + "\n")

    donor_gb = outdir / "lp_donor.gb"
    with donor_gb.open("w") as fh:
        fh.write(f"LOCUS       lp_donor    {len(donor)} bp    DNA     "
                 "circular SYN 01-JAN-2026\n")
        fh.write("ORIGIN\n")
        for i in range(0, len(donor), 60):
            fh.write(f"{i + 1:>9} {donor[i:i + 60].lower()}\n")
        fh.write("//\n")

    for path, records in ((outdir / "lp_R1.fastq", r1_records),
                          (outdir / "lp_R2.fastq", r2_records)):
        with path.open("w") as fh:
            for name, seq in records:
                fh.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")

    return {"genome_fasta": genome_fa, "donor_gb": donor_gb,
            "r1": outdir / "lp_R1.fastq", "r2": outdir / "lp_R2.fastq",
            "donor": donor, "genome": genome, "primer": primer,
            "inside": inside, "expected": expected,
            "sites": LP_SITES,
            "n_junction_reads": len(LP_SITES) * sum(DUPES),
            "n_molecules": len(LP_SITES) * len(FRAGMENTS)}


class TrimPlanTest(unittest.TestCase):
    """`plan_trim` decides where to cut from the donor index alone."""

    @classmethod
    def setUpClass(cls):
        from apps.ecoli_profiling import junction as J
        with tempfile.TemporaryDirectory() as tmp:
            cls.truth = build_long_primer(Path(tmp))
            cls.donor_seq = cls.truth["donor"]
            cls.genome = cls.truth["genome"]
        cls.J = J
        cls.donor = J.Donor(seq=cls.donor_seq, circular=True, name="lp")
        cls.index = J.DonorIndex(cls.donor)
        cls.site = J.EndCluster(coord=TIP, interior=-1, reads=100,
                                lo=TIP, hi=TIP)

    def _plan(self, read, **kw):
        from apps.ecoli_profiling import trim as T
        kw.setdefault("min_tail", 12)
        kw.setdefault("tolerance", 8)
        kw.setdefault("min_anchor", 12)
        return T.plan_trim(read, self.index, self.site, **kw)

    def test_a_junction_read_is_cut_at_the_tip(self):
        site = self.truth["sites"][0]
        read = (self.truth["primer"] + self.truth["inside"]
                + self.genome[site:site + LP_FLANK])
        plan = self._plan(read)
        self.assertIsNotNone(plan, "a read crossing the tip should be trimmed")
        start, stop, rec = plan
        genomic = self.genome[site:site + LP_FLANK]
        # The donor match runs on past the tip for as long as the genome
        # happens to agree with it -- microhomology, which is why the pipeline
        # carries END_TOLERANCE at all. So what is kept is a suffix of the
        # genomic part, not necessarily all of it.
        self.assertTrue(genomic.endswith(read[start:stop]),
                        f"kept {read[start:stop]!r} is not a suffix of {genomic!r}")
        self.assertLessEqual(LP_FLANK - rec.kept, 8,
                             "the donor match should not run far past the tip")
        self.assertTrue(rec.donor_is_5p)
        self.assertEqual(rec.trimmed + rec.kept, len(read))
        self.assertEqual(stop, len(read), "the genomic side runs to the read's end")

    def test_the_donor_side_is_longer_than_what_is_kept(self):
        """The premise of the whole fix: the aligner would pick the donor."""
        site = self.truth["sites"][0]
        read = (self.truth["primer"] + self.truth["inside"]
                + self.genome[site:site + LP_FLANK])
        _s, _e, rec = self._plan(read)
        self.assertGreater(rec.trimmed, rec.kept)

    def test_a_read_with_no_donor_is_left_alone(self):
        self.assertIsNone(self._plan(self.genome[5_000:5_120]))

    def test_a_read_that_is_all_donor_is_left_alone(self):
        start = TIP - PRIMER_INSET - LP_PRIMER_LEN
        self.assertIsNone(self._plan(self.donor_seq[start:start + 120]))

    def test_a_boundary_away_from_the_site_is_left_alone(self):
        """A backbone junction is not this site, so it must not be trimmed."""
        far = 700
        read = self.donor_seq[far - 90:far] + self.genome[12_000:12_000 + 40]
        self.assertIsNone(self._plan(read))

    def test_too_little_genome_to_align_is_not_trimmed_but_is_counted(self):
        site = self.truth["sites"][1]
        # Comfortably over min_tail even after microhomology eats a few bases,
        # and still under MIN_KEPT, so it is the kept-length check that fires.
        short = 18
        read = (self.truth["primer"] + self.truth["inside"]
                + self.genome[site:site + short])
        stats = {"too_short": 0}
        self.assertIsNone(self._plan(read, stats=stats))
        self.assertEqual(stats["too_short"], 1,
                         "a read at the site kept too short should be counted")

    def test_trim_pair_fastqs_records_only_what_it_cut(self):
        from apps.ecoli_profiling import trim as T
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            truth = build_long_primer(work)
            donor = self.J.Donor(seq=truth["donor"], circular=True, name="lp")
            index = self.J.DonorIndex(donor)
            trims, stats = T.trim_pair_fastqs(
                truth["r1"], truth["r2"], work / "t1.fastq", work / "t2.fastq",
                index=index, site=self.site, min_tail=12, tolerance=8)
            self.assertEqual(stats["trimmed_R1"], truth["n_junction_reads"],
                             "every planted R1 carries the junction")
            self.assertEqual(stats["trimmed_R2"], 0,
                             "R2 is pure genome here and must be untouched")
            self.assertEqual(len(trims), truth["n_junction_reads"])
            self.assertTrue(all(m == "R1" for _n, m in trims))
            # both files keep every record, trimmed or not
            for path in (work / "t1.fastq", work / "t2.fastq"):
                lines = path.read_text().splitlines()
                self.assertEqual(len(lines) // 4, truth["n_junction_reads"])


@unittest.skipIf(_MISSING, f"missing: {', '.join(_MISSING)}")
class LongPrimerPipelineTest(unittest.TestCase):
    """The regression the trimming fix exists for, end to end.

    With the donor side of R1 longer than the genomic side, aligning the read
    whole sends it to the donor contig and the insertion is lost. Trimming
    first recovers it. Both runs are made here so the difference is asserted
    rather than assumed.
    """

    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory()
        work = Path(cls._tmp.name)
        cls.truth = build_long_primer(work)
        cls.trimmed = cls._run(work / "trimmed", [])
        cls.whole = cls._run(work / "whole", ["--no-trim-junctions"])

    @classmethod
    def _run(cls, outdir: Path, extra):
        proc = subprocess.run(
            [sys.executable,
             str(REPO / "apps" / "ecoli_profiling" / "map_junction_insertions.py"),
             "--donor", str(cls.truth["donor_gb"]),
             "--ref", str(cls.truth["genome_fasta"]),
             "--r1", str(cls.truth["r1"]), "--r2", str(cls.truth["r2"]),
             "--outdir", str(outdir), "--cores", "2", "--sample", "500",
             "--no-plot"] + extra,
            capture_output=True, text=True)
        if proc.returncode != 0:
            raise AssertionError(
                f"pipeline failed (exit {proc.returncode}):\n{proc.stderr[-4000:]}")
        rows = []
        path = outdir / "lp_R1.molecules.tsv"
        if path.exists():
            with path.open() as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
        return rows

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()

    def test_trimming_recovers_every_planted_molecule(self):
        self.assertEqual(len(self.trimmed), self.truth["n_molecules"])

    def test_trimming_puts_them_at_the_planted_coordinates(self):
        """Within the microhomology smear the boundary genuinely has.

        A random genome agrees with the donor's next few bases about a quarter
        of the time per base, so the donor match runs past the tip and the
        called insertion sits a few bp downstream. That is the ambiguity
        END_TOLERANCE exists for, and it is a property of the junction, not of
        the trimming.
        """
        got = sorted({int(r["ins0"]) for r in self.trimmed})
        self.assertEqual(len(got), len(self.truth["sites"]))
        for planted, called in zip(sorted(self.truth["sites"]), got):
            self.assertLessEqual(
                abs(called - planted), 8,
                f"called {called} is more than 8 bp from planted {planted}")

    def test_trimming_gets_the_read_counts_right(self):
        total = sum(int(r["reads"]) for r in self.trimmed)
        self.assertEqual(total, self.truth["n_junction_reads"])

    def test_aligning_whole_reads_loses_them(self):
        """Without the fix this library yields nothing. This is the bug."""
        self.assertLess(len(self.whole), self.truth["n_molecules"])

    def test_the_fix_is_what_makes_the_difference(self):
        self.assertGreater(len(self.trimmed), len(self.whole))


@unittest.skipIf(_MISSING, f"missing: {', '.join(_MISSING)}")
class FixtureGeneratorTest(unittest.TestCase):
    """The fixtures are only useful if they are reproducible."""

    def test_two_builds_are_identical(self):
        with tempfile.TemporaryDirectory() as a, tempfile.TemporaryDirectory() as b:
            build(Path(a))
            build(Path(b))
            for name in ("toy_R1.fastq", "toy_R2.fastq", "toy_genome.fasta",
                         "toy_donor.gb"):
                self.assertEqual((Path(a) / name).read_text(),
                                 (Path(b) / name).read_text(), name)


if __name__ == "__main__":
    unittest.main(verbosity=2)
