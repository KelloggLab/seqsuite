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

import collections
import csv
import inspect
from collections import Counter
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

# Neither module needs bwa, samtools or pysam, so these import cleanly
# even where the pipeline tests are skipped for a missing tool.
from apps.ecoli_profiling import (inspect_molecules, junction,  # noqa: E402
                                  mispriming, molecules, primer_audit)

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
        fh.write("FEATURES             Location/Qualifiers\n")
        # A misleading span, kept on purpose: only the end mark below may be
        # read, never a feature that merely looks end-shaped.
        fh.write("     misc_feature    1..500\n")
        fh.write('                     /label="Cargo"\n')
        # The transferred base itself. The pipeline takes the end from here.
        fh.write(f"     misc_feature    {TIP}..{TIP}\n")
        fh.write('                     /label="LE_end"\n')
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
                          "frag_len"])

    def test_the_molecule_table_carries_no_read_count(self):
        """A row is one founding molecule. A read count beside it invites
        weighting a de-duplicated table by depth, which is the thing the
        de-duplication removed; depth lives in .reads.tsv and .sites.tsv."""
        self.assertNotIn("reads", self.molecules[0])

    def test_expected_output_files_exist(self):
        for name in ["toy_R1.molecules.tsv", "toy_R1.reads.tsv",
                     "toy_R1.sites.tsv", "toy_R1.bounded.tsv",
                     "toy_R1.unused.tsv", "toy_R1.qc.txt"]:
            self.assertTrue((self.outdir / name).exists(), f"missing {name}")

    # -- the reads that yielded no junction ------------------------------

    def _unused(self):
        return self._read(self.outdir / "toy_R1.unused.tsv")

    def _qc_class_counts(self):
        """The class table the run printed, as {class: count}."""
        qc = (self.outdir / "toy_R1.qc.txt").read_text()
        body = qc.split("read pairs:", 1)[1]
        out = {}
        for line in body.splitlines()[1:]:
            parts = line.split()
            if len(parts) != 3 or not parts[1].replace(",", "").isdigit():
                break
            out[parts[0]] = int(parts[1].replace(",", ""))
        return out

    def test_unused_columns(self):
        rows = self._unused()
        self.assertTrue(rows)
        self.assertEqual(list(rows[0].keys()),
                         ["read_id", "class", "ref", "pos", "donor_coord",
                          "mate", "mapq"])

    def test_no_junction_read_is_in_the_unused_file(self):
        junction_ids = {r["read_id"] for r in self.reads}
        for row in self._unused():
            self.assertNotIn(row["read_id"], junction_ids)
            self.assertNotEqual(row["class"], "junction")

    def test_the_census_accounts_for_every_pair(self):
        """junction reads + unused rows == the pair count the QC reports."""
        qc = (self.outdir / "toy_R1.qc.txt").read_text()
        stated = int(qc.split("read pairs:", 1)[1].split()[0].replace(",", ""))
        self.assertEqual(len(self.reads) + len(self._unused()), stated)

    def test_every_unused_class_the_qc_counts_is_present(self):
        seen = Counter(r["class"] for r in self._unused())
        for cls, n in self._qc_class_counts().items():
            if cls == "junction" or n == 0:
                continue
            self.assertEqual(seen[cls], n, f"{cls} miscounted")

    def test_a_genome_only_pair_carries_a_position(self):
        rows = [r for r in self._unused() if r["class"] == "genome_only"]
        if not rows:
            self.skipTest("no genome_only pairs in this fixture")
        self.assertTrue(all(r["pos"] and r["ref"] for r in rows))

    def test_a_decoy_read_is_accounted_for_somewhere(self):
        """The fixture's decoys are the point of this file: they must appear."""
        ids = {r["read_id"] for r in self._unused()}
        decoys = [n for n in ids if "decoy" in n or "donoronly" in n]
        self.assertTrue(decoys, "no decoy reached the unused census")

    # -- the sequences behind the unused pairs ---------------------------

    @staticmethod
    def _fasta(path):
        """[(id, mate, seq, attrs)] from a wrapped FASTA."""
        out = []
        name = mate = None
        attrs = {}
        buf = []
        for line in path.read_text().splitlines():
            if line.startswith(">"):
                if name:
                    out.append((name, mate, "".join(buf), attrs))
                head = line[1:].split()
                name, mate = head[0].rsplit("/", 1)
                attrs = dict(kv.split("=", 1) for kv in head[1:] if "=" in kv)
                buf = []
            else:
                buf.append(line.strip())
        if name:
            out.append((name, mate, "".join(buf), attrs))
        return out

    def _class_fastas(self):
        return sorted(self.outdir.glob("toy_R1.unused.*.fasta"))

    def test_a_fasta_is_written_for_every_class_seen(self):
        present = {c for c, n in self._qc_class_counts().items()
                   if n and c != "junction"}
        written = {p.name.split(".")[-2] for p in self._class_fastas()}
        self.assertEqual(written, present)

    def test_the_fastas_are_not_empty(self):
        for path in self._class_fastas():
            self.assertTrue(self._fasta(path), f"{path.name} has no records")

    def test_every_sequence_is_dna(self):
        for path in self._class_fastas():
            for name, mate, seq, _ in self._fasta(path):
                self.assertTrue(seq, f"{name} has an empty sequence")
                self.assertFalse(set(seq) - set("ACGTN"),
                                 f"{name} is not DNA: {seq[:20]}")

    def test_both_mates_are_written(self):
        mates = {m for p in self._class_fastas()
                 for _, m, _, _ in self._fasta(p)}
        self.assertEqual(mates, {"1", "2"})

    def test_the_header_names_the_class_and_the_class_total(self):
        counts = self._qc_class_counts()
        for path in self._class_fastas():
            cls = path.name.split(".")[-2]
            for name, _, _, attrs in self._fasta(path):
                self.assertEqual(attrs.get("class"), cls)
                self.assertEqual(attrs.get("of"), str(counts[cls]))

    def test_the_fasta_ids_are_all_in_the_census(self):
        census = {r["read_id"] for r in self._unused()}
        for path in self._class_fastas():
            for name, _, _, _ in self._fasta(path):
                self.assertIn(name, census)

    def test_a_fasta_holds_only_its_own_class(self):
        by_id = {r["read_id"]: r["class"] for r in self._unused()}
        for path in self._class_fastas():
            cls = path.name.split(".")[-2]
            for name, _, _, _ in self._fasta(path):
                self.assertEqual(by_id[name], cls)

    def test_no_junction_read_leaks_into_a_fasta(self):
        junction_ids = {r["read_id"] for r in self.reads}
        for path in self._class_fastas():
            for name, _, _, _ in self._fasta(path):
                self.assertNotIn(name, junction_ids)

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
        """The point of counting molecules rather than reads. Counted from
        .sites.tsv, which names molecules and reads side by side, now that the
        molecule table carries no read count."""
        self.assertEqual(sum(int(r["reads"]) for r in self.sites),
                         self.truth["n_junction_reads"])
        self.assertGreater(self.truth["n_junction_reads"], len(self.molecules))

    def test_read_counts_per_molecule_are_exact(self):
        """Recovered from .reads.tsv by the key that defines a molecule."""
        counts = collections.Counter(
            (r["ref"], r["ins0"], r["strand"], r["distal0"])
            for r in self.reads if r.get("ins0"))
        self.assertEqual(sorted(counts.values()), sorted(DUPES * len(SITES)))
        self.assertEqual(len(counts), len(self.molecules))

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

    def test_the_run_reports_unique_molecules(self):
        """The built-in profile counts molecules; read depth is not plotted
        against them, because the table it is drawn from no longer claims a
        read count per molecule."""
        self.assertRegex(self.stdout,
                         r"profile: [\d,]+ unique molecules over \d+ bins")

    def test_a_pileup_png_is_written(self):
        png = self.outdir / "toy_R1.pileup.png"
        self.assertTrue(png.exists(), "no pileup PNG")
        self.assertEqual(png.read_bytes()[:8], b"\x89PNG\r\n\x1a\n")

    def test_the_run_reports_the_pileup(self):
        self.assertRegex(self.stdout,
                         r"pileup: [\d,]+ molecules in \S+:\d+-\d+")

    def test_no_plot_suppresses_the_pileup_too(self):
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
            self.assertFalse((out / "toy_R1.pileup.png").exists())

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

    def test_the_table_decides_what_is_counted(self):
        """No unit to pass, and no way to ask a table to be the other one: the
        molecule table counts molecules, the read table counts reads."""
        sys.path.insert(0, str(REPO / "apps" / "ecoli_profiling"))
        import plot_profile
        self.assertNotIn(
            "unit", inspect.signature(plot_profile.plot_tsv).parameters)
        with tempfile.TemporaryDirectory() as tmp:
            mol = plot_profile.plot_tsv(
                self.outdir / "toy_R1.molecules.tsv",
                Path(tmp) / "m.png", bin_size=5000)
            rds = plot_profile.plot_tsv(
                self.outdir / "toy_R1.reads.tsv",
                Path(tmp) / "r.png", bin_size=5000)
        self.assertIn("unique molecules", mol)
        self.assertIn("reads", rds)
        self.assertNotIn("unique molecules", rds)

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
#: Chosen so the genomic flank disagrees with the donor's first three bases
#: past the tip. With only three sites, a flank that happens to match lets
#: `DonorIndex.place`'s mismatch-tolerant forward walk run past the end at
#: *every* site, so no read ends on the real tip and the end check has nothing
#: to agree with -- a property of three random sites, not of the long primer
#: this fixture exists to test. Real libraries have thousands of sites and
#: thousands of reads ending exactly on the tip.
LP_SITES = [9_002, 23_502, 44_001]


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
        fh.write("FEATURES             Location/Qualifiers\n")
        fh.write(f"     misc_feature    {TIP}..{TIP}\n")
        fh.write('                     /label="LE_end"\n')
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
        cls.trimmed_dir = work / "trimmed"
        cls.trimmed = cls._run(cls.trimmed_dir, [])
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
        """From the per-read table: the molecule table no longer counts reads."""
        with (self.trimmed_dir / "lp_R1.reads.tsv").open() as fh:
            reads = list(csv.DictReader(fh, delimiter="\t"))
        total = sum(1 for r in reads if r.get("ins0"))
        self.assertEqual(total, self.truth["n_junction_reads"])

    def test_aligning_whole_reads_loses_them(self):
        """Without the fix this library yields nothing. This is the bug."""
        self.assertLess(len(self.whole), self.truth["n_molecules"])

    def test_the_fix_is_what_makes_the_difference(self):
        self.assertGreater(len(self.trimmed), len(self.whole))


# --------------------------------------------------------------------------
# fail-safe checks on the donor primer
# --------------------------------------------------------------------------

PA_TIP = 1200
PA_LONG = 80          # the real oligo, ending exactly at the tip
PA_HANDLE = 21        # a second oligo sharing the first 21 bases
#: Where the long oligo stops when it misprimes -- short of the tip, so the
#: audit has a candidate 3' end that is not the junction.
PA_INSET_END = 60


def build_two_primer_reads(seed: int = 20260720):
    """Reads from two oligos that share a 5' handle.

    This is the shape that defeated the old detector: it grew the primer one
    base at a time and stopped at the first disagreement, which here is where
    the shorter oligo's carriers leave -- twenty-one bases in, with the real
    eighty-base oligo still to come.
    """
    rng = random.Random(seed)
    donor = "".join(rng.choice("ACGT") for _ in range(3000))
    genome = "".join(rng.choice("ACGT") for _ in range(4000))
    long_oligo = donor[PA_TIP - PA_LONG:PA_TIP]
    short_oligo = long_oligo[:PA_HANDLE]

    reads = []
    # the long oligo reads out of the tip straight into genome
    for _ in range(600):
        at = rng.randrange(0, len(genome) - 60)
        reads.append(long_oligo + genome[at:at + 40])
    # the same oligo mispriming on genomic DNA: it stops at its own 3' end,
    # which is what makes that end visible as a divergence at all
    for _ in range(400):
        at = rng.randrange(0, len(genome) - 60)
        reads.append(long_oligo[:PA_INSET_END] + genome[at:at + 60])
    # a second, shorter oligo sharing the first 21 bases
    for _ in range(1400):
        at = rng.randrange(0, len(genome) - 60)
        reads.append(short_oligo + genome[at:at + 60])
    rng.shuffle(reads)
    return {"donor": junction.Donor(name="pa", seq=donor, circular=True),
            "genome": genome, "reads": reads,
            "long": long_oligo, "short": short_oligo}


class PrimerOverrideParsingTest(unittest.TestCase):
    """--primer is the escape hatch, so it has to reject nonsense loudly."""

    def test_a_label_and_sequence_are_accepted(self):
        self.assertEqual(primer_audit.parse_primer_overrides(["R1=acgtACGT"]),
                         {"R1": "ACGTACGT"})

    def test_both_mates_can_be_given(self):
        got = primer_audit.parse_primer_overrides(["R1=AAAA", "R2=CCCC"])
        self.assertEqual(got, {"R1": "AAAA", "R2": "CCCC"})

    def test_a_missing_equals_is_rejected(self):
        with self.assertRaises(ValueError):
            primer_audit.parse_primer_overrides(["ACGT"])

    def test_an_unknown_label_is_rejected(self):
        with self.assertRaises(ValueError):
            primer_audit.parse_primer_overrides(["R3=ACGT"])

    def test_a_non_dna_sequence_is_rejected(self):
        with self.assertRaises(ValueError):
            primer_audit.parse_primer_overrides(["R1=hello"])


class PrimerOverrideValidationTest(unittest.TestCase):
    def setUp(self):
        self.fx = build_two_primer_reads()
        self.index = junction.DonorIndex(self.fx["donor"])

    def test_a_primer_that_is_in_the_reads_passes(self):
        support, donor_3p = primer_audit.validate_override(
            "R1", self.fx["long"], self.fx["reads"], self.index)
        self.assertGreater(support, 0.2)
        self.assertIsNotNone(donor_3p)

    def test_a_primer_that_is_absent_is_rejected(self):
        with self.assertRaises(ValueError):
            primer_audit.validate_override(
                "R1", "GGGGGGGGGGGGGGGGGGGG", self.fx["reads"], self.index)

    def test_the_wrong_strand_is_called_out_by_name(self):
        rc_primer = rc(self.fx["long"])
        with self.assertRaises(ValueError) as caught:
            primer_audit.validate_override(
                "R1", rc_primer, self.fx["reads"], self.index)
        self.assertIn("reverse complement", str(caught.exception))


class ConstantBlockTest(unittest.TestCase):
    """The detector must not stop at the first branch."""

    def setUp(self):
        self.fx = build_two_primer_reads()

    def test_it_runs_past_the_first_divergence(self):
        block, _branches, _n, _c = primer_audit.constant_block(self.fx["reads"])
        self.assertGreater(len(block), PA_HANDLE + 20)

    def test_the_block_starts_with_the_shared_handle(self):
        block, _b, _n, _c = primer_audit.constant_block(self.fx["reads"])
        self.assertTrue(block.startswith(self.fx["short"][:16]))

    def test_both_oligo_ends_are_recorded_as_divergences(self):
        _block, branches, _n, _c = primer_audit.constant_block(self.fx["reads"])
        lengths = [b.length for b in branches]
        self.assertTrue(any(abs(L - PA_HANDLE) <= 2 for L in lengths),
                        f"no divergence near the handle in {lengths}")
        self.assertTrue(any(abs(L - PA_LONG) <= 2 for L in lengths),
                        f"no divergence near the oligo end in {lengths}")

    def test_a_single_primer_library_has_one_divergence(self):
        rng = random.Random(7)
        genome = self.fx["genome"]
        oligo = self.fx["long"]
        reads = [oligo + genome[rng.randrange(0, 3900):][:40] for _ in range(800)]
        _block, branches, _n, _c = primer_audit.constant_block(reads)
        near = [b for b in branches if abs(b.length - PA_LONG) <= 2]
        self.assertTrue(near, f"expected a divergence at {PA_LONG}")


class PrimerAuditTest(unittest.TestCase):
    def setUp(self):
        self.fx = build_two_primer_reads()
        self.index = junction.DonorIndex(self.fx["donor"])
        self.donor_len = len(self.fx["donor"])

    def _model(self, seq):
        model = junction.PrimerModel(sequence=seq, max_stagger=10, support=1.0)
        junction.locate_primers({"R1": model}, self.index)
        return model

    def _audit(self, seq, site):
        return primer_audit.audit_primer(
            "R1", self._model(seq), self.fx["reads"], self.index,
            site=site, donor_len=self.donor_len, called_reads=600)

    def test_a_short_primer_is_reported_as_under_called(self):
        audit = self._audit(self.fx["short"], site=PA_TIP)
        self.assertTrue(any("longest candidate" in w for w in audit.warnings),
                        audit.warnings)

    def test_the_under_call_warning_quotes_a_usable_primer_flag(self):
        audit = self._audit(self.fx["short"], site=PA_TIP)
        joined = " ".join(audit.warnings)
        self.assertIn("--primer R1=", joined)

    def test_a_primer_ending_at_the_junction_is_flagged(self):
        """It is a legal design, but it silently voids --min-beyond-primer."""
        audit = self._audit(self.fx["long"], site=PA_TIP)
        self.assertTrue(
            any("min-beyond-primer" in w for w in audit.warnings),
            audit.warnings)

    def test_candidate_three_prime_ends_are_reported(self):
        audit = self._audit(self.fx["short"], site=PA_TIP)
        self.assertGreaterEqual(len(audit.candidates), 2)
        self.assertTrue(all(c.donor_3p is not None for c in audit.candidates))

    def test_a_primer_absent_from_the_donor_is_flagged(self):
        audit = self._audit("GGGGGGGGGGGGGGGGGGGGGG", site=PA_TIP)
        self.assertTrue(any("does not match the donor" in w
                            for w in audit.warnings), audit.warnings)

    def test_the_audit_renders_to_lines(self):
        audit = self._audit(self.fx["short"], site=PA_TIP)
        lines = primer_audit.format_audit([audit])
        self.assertTrue(any(l.startswith("R1 primer in use:") for l in lines))
        self.assertTrue(any("WARNING" in l for l in lines))


@unittest.skipIf(_MISSING, f"missing: {', '.join(_MISSING)}")
class UnusedSeqsCapTest(unittest.TestCase):
    """--unused-seqs caps the sample, and 0 turns the FASTAs off."""

    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory()
        root = Path(cls._tmp.name)
        cls.truth = build(root)
        cls.capped = cls._run(root / "capped", ["--unused-seqs", "1"])
        cls.off = cls._run(root / "off", ["--unused-seqs", "0"])

    @classmethod
    def _run(cls, outdir, extra):
        subprocess.run(
            [sys.executable,
             str(REPO / "apps" / "ecoli_profiling" / "map_junction_insertions.py"),
             "--donor", str(cls.truth["donor_gb"]),
             "--ref", str(cls.truth["genome_fasta"]),
             "--r1", str(cls.truth["r1"]), "--r2", str(cls.truth["r2"]),
             "--outdir", str(outdir), "--cores", "2", "--sample", "500",
             "--no-plot"] + extra,
            capture_output=True, text=True, check=True)
        return outdir

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()

    def test_the_cap_limits_each_class_to_one_pair(self):
        files = sorted(self.capped.glob("toy_R1.unused.*.fasta"))
        self.assertTrue(files)
        for path in files:
            ids = {line.split()[0][1:].rsplit("/", 1)[0]
                   for line in path.read_text().splitlines()
                   if line.startswith(">")}
            self.assertEqual(len(ids), 1, f"{path.name} kept {len(ids)} pairs")

    def test_the_census_is_still_complete_when_capped(self):
        """Capping the FASTAs must not cap the TSV."""
        qc = (self.capped / "toy_R1.qc.txt").read_text()
        stated = int(qc.split("read pairs:", 1)[1].split()[0].replace(",", ""))
        rows = sum(1 for _ in (self.capped / "toy_R1.unused.tsv").open()) - 1
        junction = sum(1 for _ in (self.capped / "toy_R1.reads.tsv").open()) - 1
        self.assertEqual(rows + junction, stated)

    def test_zero_writes_no_fastas(self):
        self.assertEqual(list(self.off.glob("toy_R1.unused.*.fasta")), [])

    def test_zero_still_writes_the_census(self):
        self.assertTrue((self.off / "toy_R1.unused.tsv").exists())


# --------------------------------------------------------------------------
# choosing which transposon end the library reads out through
# --------------------------------------------------------------------------


def _breaks(coord, n, tail, *, interior=-1, mate="R1", overlap=30):
    return [junction.Breakpoint(coord=coord, interior=interior,
                                overlap=overlap, tail=tail, mate=mate)
            for _ in range(n)]


class EndRankingTest(unittest.TestCase):
    """Ends are ranked by reads that can actually be placed on the genome.

    The ShCAST regression. A cluster 1,322 bp from the primer drew 14,456
    reads whose non-donor tails were 13 bp -- adapter and low-quality run-off,
    over `min_tail` but under bwa's 19 bp seed, so unplaceable -- and outvoted
    the real end 24 bp away whose reads carry 29 bp. The run called 54
    junctions where the real end gives 32,263.
    """

    DONOR_LEN = 3017
    REAL, DECOY = 1709, 3006

    def _clusters(self):
        breaks = (_breaks(self.REAL, 5_056, 29)
                  + _breaks(self.DECOY, 14_456, 13))
        return junction.cluster_breakpoints(breaks, self.DONOR_LEN)

    def test_the_decoy_really_does_have_more_reads(self):
        """Guard the premise: without it the test proves nothing."""
        by_coord = {c.coord: c for c in self._clusters()}
        self.assertGreater(by_coord[self.DECOY].reads,
                           by_coord[self.REAL].reads)

    def test_a_short_tailed_cluster_contributes_no_callable_reads(self):
        by_coord = {c.coord: c for c in self._clusters()}
        self.assertEqual(by_coord[self.DECOY].callable_reads, 0)
        self.assertEqual(by_coord[self.REAL].callable_reads, 5_056)

    def test_the_real_end_is_ranked_first_despite_fewer_reads(self):
        self.assertEqual(self._clusters()[0].coord, self.REAL)

    def test_the_threshold_sits_at_the_aligner_seed(self):
        """19 bp cannot seed, 20 bp can; the boundary is not arbitrary."""
        self.assertEqual(junction.MIN_MAPPABLE_TAIL, 20)
        short = junction.cluster_breakpoints(_breaks(500, 10, 19),
                                             self.DONOR_LEN)[0]
        ok = junction.cluster_breakpoints(_breaks(500, 10, 20),
                                          self.DONOR_LEN)[0]
        self.assertEqual(short.callable_reads, 0)
        self.assertEqual(ok.callable_reads, 10)

    def test_read_count_still_breaks_ties(self):
        """With both placeable, the deeper cluster wins as before."""
        breaks = _breaks(1000, 50, 40) + _breaks(2000, 500, 40)
        self.assertEqual(
            junction.cluster_breakpoints(breaks, self.DONOR_LEN)[0].coord,
            2000)

    def test_an_all_short_library_still_ranks_by_reads(self):
        """Nothing placeable anywhere: fall back rather than order at random."""
        breaks = _breaks(1000, 50, 13) + _breaks(2000, 500, 13)
        ranked = junction.cluster_breakpoints(breaks, self.DONOR_LEN)
        self.assertEqual([c.coord for c in ranked], [2000, 1000])

    def test_a_mixed_cluster_counts_only_its_placeable_reads(self):
        breaks = _breaks(1500, 100, 13) + _breaks(1500, 7, 30)
        cluster = junction.cluster_breakpoints(breaks, self.DONOR_LEN)[0]
        self.assertEqual(cluster.reads, 107)
        self.assertEqual(cluster.callable_reads, 7)


class PrimerOverExtensionTest(unittest.TestCase):
    """The primer must not grow past the oligo into shared donor template.

    The in vitro psP3 failure. A junction read is oligo + the donor between
    oligo and element end + target, so every junction read shares that middle
    stretch. At a 0.9 agreement bar the primer grew 24 bp and ended on the
    element end itself, leaving no donor beyond it; --min-beyond-primer then
    rejected all 24,208 junction reads as "no evidence" and the mispriming
    diagnostic reported the real insertion site as a mispriming hotspot.
    """

    OLIGO = "ACATTAATCTGTCACCGA"            # 18 bp, what the library primed with
    #: Donor between the oligo's 3' end and the element end: shared by every
    #: junction read, which is exactly why a majority vote walks through it.
    SHARED = "CGACAGATAATTTGTCACTGTACACTAA"
    RNG = random.Random(20261213)

    def _pool(self, mispriming_fraction=0.015, n=4_000):
        """Junction reads plus a small genuine primer-genome population."""
        reads = []
        for i in range(n):
            if i < int(n * mispriming_fraction):
                # Mispriming: oligo straight onto target, no donor after it.
                tail = "".join(self.RNG.choice("ACGT") for _ in range(60))
                reads.append(self.OLIGO + tail)
            else:
                # Junction: oligo, the shared donor stretch, then target.
                tail = "".join(self.RNG.choice("ACGT") for _ in range(50))
                reads.append(self.OLIGO + self.SHARED + tail)
        self.RNG.shuffle(reads)
        return reads

    def test_extension_stops_at_the_oligo(self):
        primer = junction.detect_primer(self._pool()).sequence
        self.assertLessEqual(
            len(primer), len(self.OLIGO) + 4,
            f"grew {len(primer) - len(self.OLIGO)} bp past the oligo: {primer}")

    def test_it_does_not_reach_the_element_end(self):
        """What breaks the pipeline: no donor left beyond the primer."""
        primer = junction.detect_primer(self._pool()).sequence
        beyond = len(self.OLIGO) + len(self.SHARED) - len(primer)
        self.assertGreaterEqual(beyond, 10,
                                "nothing left for --min-beyond-primer to see")

    def test_a_loose_bar_would_run_past_it(self):
        """Guard the premise: 0.9 is what this library defeats."""
        saved = junction.EXTEND_AGREEMENT
        junction.EXTEND_AGREEMENT = 0.9
        try:
            primer = junction.detect_primer(self._pool()).sequence
        finally:
            junction.EXTEND_AGREEMENT = saved
        self.assertGreater(len(primer), len(self.OLIGO) + 4)

    def test_the_bar_is_near_unanimous(self):
        self.assertGreaterEqual(junction.EXTEND_AGREEMENT, 0.99)


def build_far_decoy(outdir: Path) -> dict:
    """A library whose busiest donor boundary is out of the primer's reach.

    The ShCAST sample 30 geometry, in miniature. Besides the real end at TIP
    there is a boundary FAR_COORD bases away -- further than one read -- with
    long, perfectly placeable tails and more reads than the real end, carried
    only by the tagmentation mate. Ranking candidates by read count picks it;
    ranking by placeable reads still picks it, because its tails are long.
    Only asking whether a primed read could reach it rules it out.
    """
    rng = random.Random(20261212)
    genome = "".join(rng.choice("ACGT") for _ in range(GENOME_LEN))
    donor = "".join(rng.choice("ACGT") for _ in range(DONOR_LEN))
    primer = donor[TIP - PRIMER_INSET - PRIMER_LEN:TIP - PRIMER_INSET]
    inside = donor[TIP - PRIMER_INSET:TIP]

    r1_records, r2_records = [], []

    def emit(name, s1, s2):
        r1_records.append((name, s1))
        r2_records.append((name, s2))

    real_reads = 0
    for site in SITES:
        for frag, dupes in zip(FRAGMENTS, DUPES):
            cut = site + frag - 1
            for k in range(dupes):
                stagger = "ACGT"[:k % 4]
                r1 = (stagger + primer + inside + genome[site:site + FLANK])[:READ_LEN]
                r2 = rc(genome[site:cut + 1])[:READ_LEN]
                emit(f"ins_{site}_{frag}_{k}", r1, r2)
                real_reads += 1

    # The out-of-reach pile: donor sequence ending at FAR_COORD, then a long
    # genomic tail, on the tagmentation mate only. R1 is a free-donor read
    # carrying the primer and no boundary, so the primer is still detected on
    # nearly every read -- as on ShCAST, where support was 95%. Giving these
    # reads a genomic R1 instead drops support below the detection threshold,
    # no primer is found, and the reach rule correctly declines to fire.
    far_reads = real_reads * 3
    for i in range(far_reads):
        pos = 5_000 + i * 97
        # Traverses the donor downward to FAR_COORD, so the boundary -- where
        # donor matching stops -- sits at FAR_COORD itself. The 5' extent
        # varies: identical reads here look like a constant primer on R2, and
        # detect_primer then anchors 20 bp from this very cluster and calls it
        # reachable. Real tagmentation mates have no constant prefix.
        r2 = (rc(donor[FAR_COORD - 1:FAR_COORD - 1 + 40 + i % 30])
              + genome[pos:pos + 55])[:READ_LEN]
        # Primer, then genome: these diverge right after the primer, so the
        # consensus cannot creep past it. A donor continuation here extends
        # the detected primer to within 10 bp of the real end, which then
        # reads as a priming artifact instead of an end.
        r1 = (primer + genome[pos + 200:pos + 200 + READ_LEN])[:READ_LEN]
        emit(f"far_{i}", r1, r2)

    genome_path = outdir / "genome.fasta"
    genome_path.write_text(">chr\n" + genome + "\n")
    donor_path = outdir / "donor.gb"
    with donor_path.open("w") as fh:
        fh.write(f"LOCUS       DONOR    {len(donor)} bp    DNA     "
                 "circular SYN 01-JAN-2026\n")
        fh.write("FEATURES             Location/Qualifiers\n")
        fh.write(f"     misc_feature    {TIP}..{TIP}\n")
        fh.write('                     /label="LE_end"\n')
        fh.write("ORIGIN\n")
        for i in range(0, len(donor), 60):
            fh.write(f"{i + 1:>9} {donor[i:i + 60].lower()}\n")
        fh.write("//\n")
    r1_path, r2_path = outdir / "far_R1.fastq", outdir / "far_R2.fastq"
    for path, records in ((r1_path, r1_records), (r2_path, r2_records)):
        with open(path, "w") as fh:
            for name, seq in records:
                fh.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")
    return {"genome": genome_path, "donor": donor_path,
            "r1": r1_path, "r2": r2_path,
            "real_reads": real_reads, "far_reads": far_reads}


#: Far enough from the primer that no READ_LEN read primed at the oligo can
#: span from primer to boundary, as ShCAST's 2937 is 1,253 bp from its primer.
FAR_COORD = TIP + 800


@unittest.skipIf(_MISSING, f"missing {_MISSING}")
class FarEndIsOutOfReachTest(unittest.TestCase):
    """End to end: discover() must derive the reach bound and apply it.

    The unit tests pass `max_primer_distance` to judge_clusters by hand, so
    they still pass if discover() never derives it. This one fails if the
    wiring is missing, which is how the bug would come back.
    """

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.key = build_far_decoy(Path(cls.tmp))
        cls.disc = junction.discover(cls.key["donor"], cls.key["r1"],
                                     cls.key["r2"], sample=20_000)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def _by_coord(self, coord, tol=4):
        hits = [c for c in self.disc.clusters
                if abs(c.coord - coord) <= tol]
        self.assertTrue(hits, f"no cluster near donor {coord}")
        return hits[0]

    def test_the_decoy_has_more_reads_than_the_real_end(self):
        """Guard the premise."""
        self.assertGreater(self._by_coord(FAR_COORD).reads,
                           self._by_coord(TIP).reads)

    def test_the_decoy_reads_are_placeable(self):
        """So the short-tail rule is not what rules it out."""
        self.assertGreater(self._by_coord(FAR_COORD).callable_reads, 0)

    def test_the_real_end_is_called(self):
        self.assertIsNotNone(self.disc.primed_end)
        self.assertLessEqual(abs(self.disc.primed_end.coord - TIP), 4)

    def test_the_decoy_is_labelled_out_of_reach(self):
        self.assertEqual(self._by_coord(FAR_COORD).verdict, "out of reach")


class EndReachabilityTest(unittest.TestCase):
    """An end further from the primer than one read cannot be the primed end.

    ShCAST sample 30. A cluster 1,253 bp from the primer, supported entirely
    by the tagmentation mate, drew 3,584 reads against the real end's 1,047
    and won on count. Its tails are 34 bp, so the short-tail rule does not
    touch it. The run called 7 junctions where the real end gives 9,306.

    Sample 4 masked this: there the real end happened to outrank the decoy on
    reads, so the automatic choice looked correct.
    """

    DONOR_LEN = 3017
    PRIMER_3P, REAL, FAR = 1684, 1708, 2937
    READ_LEN = 151

    def _judged(self, max_primer_distance=READ_LEN):
        clusters = junction.cluster_breakpoints(
            _breaks(self.REAL, 1_047, 22) + _breaks(self.FAR, 3_584, 34),
            self.DONOR_LEN)
        junction.judge_clusters(clusters, self._primers(), self.DONOR_LEN,
                                max_primer_distance=max_primer_distance)
        return clusters

    def _primers(self):
        """A primer whose 3' end sits at PRIMER_3P, extending upward."""
        placement = junction.Placement(
            strand="+", read_start=0, read_end=18,
            donor_start=self.PRIMER_3P - 17, donor_end=self.PRIMER_3P)
        return {"R1": junction.PrimerModel(sequence="A" * 18, max_stagger=10,
                                           support=0.95, placement=placement)}

    def test_the_decoy_outranks_the_real_end_on_reads(self):
        """Guard the premise."""
        by = {c.coord: c for c in self._judged()}
        self.assertGreater(by[self.FAR].reads, by[self.REAL].reads)

    def test_both_clusters_have_placeable_tails(self):
        """So the short-tail rule cannot be what saves this case."""
        by = {c.coord: c for c in self._judged()}
        self.assertGreater(by[self.FAR].callable_reads, 0)
        self.assertGreater(by[self.REAL].callable_reads, 0)

    def test_the_far_cluster_is_ruled_out_of_reach(self):
        by = {c.coord: c for c in self._judged()}
        self.assertEqual(by[self.FAR].verdict, "out of reach")
        self.assertEqual(by[self.REAL].verdict, "end")

    def test_the_real_end_is_the_only_call_left(self):
        ends = junction.called_ends(self._judged())
        self.assertEqual([c.coord for c in ends], [self.REAL])

    def test_without_the_bound_the_decoy_still_wins(self):
        """What the bug looked like."""
        ends = junction.called_ends(self._judged(max_primer_distance=None))
        self.assertEqual(ends[0].coord, self.FAR)

    def test_nothing_in_reach_leaves_the_calls_alone(self):
        """An unreachable end beats no end at all."""
        clusters = junction.cluster_breakpoints(
            _breaks(self.FAR, 3_584, 34), self.DONOR_LEN)
        junction.judge_clusters(clusters, self._primers(), self.DONOR_LEN,
                                max_primer_distance=self.READ_LEN)
        self.assertEqual([c.coord for c in junction.called_ends(clusters)],
                         [self.FAR])

    def test_every_verdict_can_be_printed(self):
        """A verdict with no label crashed print_discovery with a KeyError."""
        import io, contextlib
        clusters = self._judged()
        disc = junction.Discovery(
            donor=junction.Donor(seq="A" * self.DONOR_LEN, circular=True,
                                 name="d"),
            index=None, primers={}, clusters=clusters,
            stats=collections.Counter(), reads={})
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            junction.print_discovery(disc, show=6)
        self.assertIn("too far from the primer", buf.getvalue())


# --------------------------------------------------------------------------
# where the primer went when it missed the donor
# --------------------------------------------------------------------------

PRIMER_21 = "CTGAAAAACAACCACCACGAC"


class MisprimingClusterTest(unittest.TestCase):

    def test_adjacent_positions_are_one_site(self):
        hits = [("c", 1000, "+")] * 3 + [("c", 1002, "+")] * 2
        sites = mispriming.cluster(hits)
        self.assertEqual(len(sites), 1)
        self.assertEqual(sites[0][3], 5)

    def test_the_busiest_position_names_the_site(self):
        hits = [("c", 1000, "+")] + [("c", 1002, "+")] * 9
        self.assertEqual(mispriming.cluster(hits)[0][1], 1002)

    def test_distant_positions_stay_apart(self):
        hits = [("c", 1000, "+"), ("c", 9000, "+")]
        self.assertEqual(len(mispriming.cluster(hits)), 2)

    def test_strands_are_not_merged(self):
        hits = [("c", 1000, "+"), ("c", 1000, "-")]
        self.assertEqual(len(mispriming.cluster(hits)), 2)

    def test_sites_come_back_busiest_first(self):
        hits = [("c", 100, "+")] + [("c", 9000, "+")] * 4
        self.assertEqual(mispriming.cluster(hits)[0][1], 9000)

    def test_positions_without_a_coordinate_are_dropped(self):
        self.assertEqual(mispriming.cluster([("c", None, "+"),
                                             (None, 5, "+")]), [])


class Primer3pMatchTest(unittest.TestCase):
    """The number that says whether a site is explained by priming."""

    def setUp(self):
        # a genome whose base 300 is preceded by the primer's 3' 12 bases
        filler = "TTTT" * 100
        self.genome = {"c": filler + PRIMER_21[-12:] + "GGGGCCCCAAAATTTT" * 4}
        self.pos = len(filler) + 12          # first copied base

    def test_a_matching_site_scores_its_overlap(self):
        n, off, ctx = mispriming.primer_3p_match(
            self.genome, "c", self.pos, "+", PRIMER_21)
        self.assertGreaterEqual(n, 12)
        self.assertEqual(off, 0)
        self.assertTrue(ctx)

    def test_an_unrelated_site_scores_low(self):
        n, _off, _ctx = mispriming.primer_3p_match(
            self.genome, "c", 40, "+", PRIMER_21)
        self.assertLess(n, 8)

    def test_the_match_slides_over_a_boundary_that_is_a_few_bases_off(self):
        """PD3's second busiest site scores 0 pinned and 10 allowed to slide."""
        pinned = mispriming.primer_3p_match(
            self.genome, "c", self.pos + 3, "+", PRIMER_21, slop=0)[0]
        slid = mispriming.primer_3p_match(
            self.genome, "c", self.pos + 3, "+", PRIMER_21)[0]
        self.assertLess(pinned, 8)
        self.assertGreaterEqual(slid, 12)
        self.assertEqual(
            mispriming.primer_3p_match(self.genome, "c", self.pos + 3, "+",
                                       PRIMER_21)[1], -3)

    def test_a_truncated_primer_misses_the_match(self):
        """Why the annotation uses the audited primer, not the one in use.

        Pinned to the boundary, a 3'-truncated primer scores almost nothing:
        its 3' end is the whole basis of the comparison. On PD3 the 18 bp call
        scored 2 bp at the busiest site where the audited 21 bp scores 12.

        Measured with slop=0 deliberately. Where a site is an exact copy of
        the primer's 3' end, as in this fixture, sliding can re-find the match
        at an offset and hide the truncation; real flanking sequence usually
        does not allow that, but the pinned comparison is what isolates it.
        """
        short = PRIMER_21[:-3]
        full = mispriming.primer_3p_match(
            self.genome, "c", self.pos, "+", PRIMER_21, slop=0)[0]
        cut = mispriming.primer_3p_match(
            self.genome, "c", self.pos, "+", short, slop=0)[0]
        self.assertGreaterEqual(full, 12)
        self.assertLess(cut, 8)

    def test_a_missing_contig_is_not_an_error(self):
        self.assertEqual(
            mispriming.primer_3p_match({}, "nope", 10, "+", PRIMER_21),
            (0, 0, ""))


class MisprimingAnnotationTest(unittest.TestCase):

    def setUp(self):
        filler = "TTTT" * 100
        self.genome = {"c": filler + PRIMER_21[-12:] + "GGGGCCCCAAAATTTT" * 4}
        self.pos = len(filler) + 12

    def test_a_matching_site_is_called_ordinary_mispriming(self):
        rows = mispriming.annotate([("c", self.pos, "+", 10)],
                                   genome=self.genome, primer=PRIMER_21,
                                   total_reads=10)
        self.assertIn("mispriming", rows[0][-1])

    def test_an_unexplained_site_says_so(self):
        rows = mispriming.annotate([("c", 40, "+", 10)], genome=self.genome,
                                   primer=PRIMER_21, total_reads=10)
        self.assertIn("not explained", rows[0][-1])

    def test_rows_match_the_header(self):
        rows = mispriming.annotate([("c", self.pos, "+", 10)],
                                   genome=self.genome, primer=PRIMER_21,
                                   total_reads=10)
        self.assertEqual(len(rows[0]), len(mispriming.SITE_HEADER))

    def test_the_share_is_of_all_priming_reads(self):
        rows = mispriming.annotate([("c", self.pos, "+", 25)],
                                   genome=self.genome, primer=PRIMER_21,
                                   total_reads=100)
        self.assertEqual(float(rows[0][4]), 0.25)

    def test_without_a_primer_nothing_is_claimed(self):
        rows = mispriming.annotate([("c", self.pos, "+", 10)],
                                   genome=self.genome, primer=None,
                                   total_reads=10)
        self.assertIn("no primer", rows[0][-1])

    def test_the_summary_quotes_the_chance_baseline(self):
        rows = mispriming.annotate([("c", self.pos, "+", 10)],
                                   genome=self.genome, primer=PRIMER_21,
                                   total_reads=10)
        text = " ".join(mispriming.summarise(rows, PRIMER_21, 10))
        self.assertIn("expected by chance", text)
        self.assertIn("busiest sites", text)


# --------------------------------------------------------------------------
# a circular target: plasmid profiling
# --------------------------------------------------------------------------

PL_LEN = 5_000
PL_DONOR_LEN = 3_000
PL_TIP = 2_000
PL_INSET = 30
#: One ordinary insertion, and one close enough to coordinate 0 that its
#: fragments run across the origin.
PL_SITES = [2_500, 30]


def build_plasmid(outdir: Path) -> dict:
    """A circular plasmid target with an insertion sitting over the origin.

    On a chromosome an insertion within a fragment of coordinate 0 is a
    rounding error. On a 5 kb plasmid it is several percent of the sequence,
    and measuring its fragment the long way round reports the length of the
    whole replicon.
    """
    rng = random.Random(20261211)
    plasmid = "".join(rng.choice("ACGT") for _ in range(PL_LEN))
    donor = "".join(rng.choice("ACGT") for _ in range(PL_DONOR_LEN))
    primer = donor[PL_TIP - PL_INSET - 40:PL_TIP - PL_INSET]
    inside = donor[PL_TIP - PL_INSET:PL_TIP]

    r1_records, r2_records = [], []
    for site in PL_SITES:
        for frag in (180, 240, 300):
            cut = (site - frag) % PL_LEN
            for k in range(12):
                flank = "".join(plasmid[(site + i) % PL_LEN] for i in range(60))
                body = "".join(plasmid[(cut + i) % PL_LEN]
                               for i in range((site - cut) % PL_LEN + 1))
                name = f"pl_{site}_{frag}_{k}"
                r1_records.append((name, primer + inside + flank))
                r2_records.append((name, rc(body)[:150]))

    genome_fa = outdir / "pl_target.fasta"
    with genome_fa.open("w") as fh:
        fh.write(">pTarget\n")
        for i in range(0, len(plasmid), 70):
            fh.write(plasmid[i:i + 70] + "\n")

    donor_gb = outdir / "pl_donor.gb"
    with donor_gb.open("w") as fh:
        fh.write(f"LOCUS       pl_donor    {len(donor)} bp    DNA     "
                 "circular SYN 01-JAN-2026\n")
        fh.write("FEATURES             Location/Qualifiers\n")
        fh.write(f"     misc_feature    {PL_TIP}..{PL_TIP}\n")
        fh.write('                     /label="LE_end"\n')
        fh.write("ORIGIN\n")
        for i in range(0, len(donor), 60):
            fh.write(f"{i + 1:>9} {donor[i:i + 60].lower()}\n")
        fh.write("//\n")

    for path, records in ((outdir / "pl_R1.fastq", r1_records),
                          (outdir / "pl_R2.fastq", r2_records)):
        with path.open("w") as fh:
            for name, seq in records:
                fh.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")

    return {"genome_fasta": genome_fa, "donor_gb": donor_gb,
            "r1": outdir / "pl_R1.fastq", "r2": outdir / "pl_R2.fastq",
            "plasmid_len": PL_LEN, "sites": PL_SITES}


class CircularArithmeticTest(unittest.TestCase):
    """The coordinate maths, without needing an aligner."""

    def test_a_linear_separation_is_the_plain_difference(self):
        self.assertEqual(molecules.ref_separation(100, 400, None), 300)

    def test_a_circular_separation_takes_the_short_way(self):
        self.assertEqual(molecules.ref_separation(10, 4_990, 5_000), 20)

    def test_the_short_way_is_never_longer_than_half(self):
        for a in range(0, 5_000, 311):
            self.assertLessEqual(
                molecules.ref_separation(a, 0, 5_000), 2_500)

    def test_fragment_length_wraps_when_the_contig_is_circular(self):
        mol = molecules.Molecule(ref="p", ins0=31, strand="+", distal0=4_881,
                                 reads=1, ref_len=5_000)
        self.assertEqual(mol.frag_len, 151)

    def test_fragment_length_does_not_wrap_without_a_length(self):
        mol = molecules.Molecule(ref="p", ins0=31, strand="+", distal0=4_881,
                                 reads=1)
        self.assertEqual(mol.frag_len, 4_851)

    def test_the_far_end_is_the_far_end_around_the_circle(self):
        """Linearly 4999 looks furthest from 31; around the circle it is 32 away."""
        intervals = [("p", 4_850, 4_999)]
        self.assertEqual(
            molecules.distal_coordinate(intervals, "p", 31), 4_999)
        self.assertEqual(
            molecules.distal_coordinate(intervals, "p", 31, 5_000), 4_850)

    def test_molecules_either_side_of_the_origin_collapse(self):
        calls = [molecules.PairCall(name=f"r{i}", cls="junction", ref="p",
                                    ins0=pos, strand="+", distal0=400)
                 for i, pos in enumerate((4_999, 4_999, 1, 1))]
        linear = molecules.collapse(calls)
        circular = molecules.collapse(calls, circular_refs={"p": 5_000})
        self.assertEqual(len(linear), 2)
        self.assertEqual(len(circular), 1)
        self.assertEqual(circular[0].reads, 4)


@unittest.skipIf(_MISSING, f"missing: {', '.join(_MISSING)}")
class PlasmidTargetTest(unittest.TestCase):
    """End to end on a circular target, with and without --circular-ref."""

    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory()
        root = Path(cls._tmp.name)
        cls.truth = build_plasmid(root)
        cls.linear = cls._run(root / "linear", [])
        cls.circular = cls._run(root / "circular", ["--circular-ref"])

    @classmethod
    def _run(cls, outdir: Path, extra):
        subprocess.run(
            [sys.executable,
             str(REPO / "apps" / "ecoli_profiling" / "map_junction_insertions.py"),
             "--donor", str(cls.truth["donor_gb"]),
             "--ref", str(cls.truth["genome_fasta"]),
             "--r1", str(cls.truth["r1"]), "--r2", str(cls.truth["r2"]),
             "--outdir", str(outdir), "--cores", "2", "--sample", "400",
             "--no-plot"] + extra,
            capture_output=True, text=True, check=True)
        rows = []
        with (outdir / "pl_R1.molecules.tsv").open(newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                rows.append({k: (int(v) if v.lstrip("-").isdigit() else v)
                             for k, v in row.items()})
        return rows

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()

    def _near_origin(self, rows):
        return [r for r in rows
                if min(r["ins0"], self.truth["plasmid_len"] - r["ins0"]) < 500]

    def _ordinary(self, rows):
        return [r for r in rows if r not in self._near_origin(rows)]

    def test_both_insertions_are_found_either_way(self):
        self.assertEqual(len(self.linear), 2)
        self.assertEqual(len(self.circular), 2)

    def test_the_insertion_over_the_origin_is_located_correctly(self):
        """The coordinate survives even linearly; it is the fragment that does not."""
        for rows in (self.linear, self.circular):
            near = self._near_origin(rows)
            self.assertEqual(len(near), 1)
            self.assertLess(near[0]["ins0"], 50)

    def test_linearly_the_fragment_is_measured_the_long_way(self):
        """This is the bug --circular-ref exists for."""
        near = self._near_origin(self.linear)[0]
        self.assertGreater(near["frag_len"], self.truth["plasmid_len"] // 2)

    def test_circularly_it_is_measured_the_short_way(self):
        near = self._near_origin(self.circular)[0]
        self.assertLess(near["frag_len"], 500)

    def test_the_two_sites_agree_once_wrapped(self):
        """An origin-spanning fragment is an ordinary fragment, drawn wrapped."""
        near = self._near_origin(self.circular)[0]["frag_len"]
        ordinary = self._ordinary(self.circular)[0]["frag_len"]
        self.assertLess(abs(near - ordinary), 60)

    def test_the_ordinary_insertion_is_untouched_by_the_flag(self):
        self.assertEqual(self._ordinary(self.linear),
                         self._ordinary(self.circular))


# --------------------------------------------------------------------------
# the per-molecule read-span diagnostic
# --------------------------------------------------------------------------

IM_HEADER = ["read_id", "class", "ref", "ins0", "ins1", "strand",
             "distal0", "frag_len", "donor_coord", "mate", "mapq"]


def write_reads_tsv(path, rows):
    """Write a reads.tsv of the shape map_junction_insertions.py emits."""
    with open(path, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(IM_HEADER)
        for name, cls, ref, ins0, strand, distal0, mate in rows:
            frag = abs(distal0 - ins0) + 1 if ins0 is not None else ""
            writer.writerow([name, cls, ref or "", ins0 if ins0 is not None
                             else "", (ins0 + 1) if ins0 is not None else "",
                             strand or "", distal0 if distal0 is not None
                             else "", frag, 336, mate, 60])


class InspectMoleculesTest(unittest.TestCase):
    """The diagnostic must agree with the collapse it is meant to explain."""

    def setUp(self):
        self.dir = Path(tempfile.mkdtemp())
        self.tsv = self.dir / "sample.reads.tsv"
        # two PCR duplicates of one molecule, one of them smeared by 2 bp;
        # a second molecule at the same locus with a different cut site;
        # and a non-junction row that must be ignored.
        write_reads_tsv(self.tsv, [
            ("r1", "junction", "chr1", 1000, "+", 1200, "R1"),
            ("r2", "junction", "chr1", 1000, "+", 1200, "R1"),
            ("r3", "junction", "chr1", 1002, "+", 1200, "R1"),
            ("r4", "junction", "chr1", 1000, "+", 1500, "R1"),
            ("r5", "primer_only", None, None, None, None, "R1"),
        ])

    def tearDown(self):
        shutil.rmtree(self.dir, ignore_errors=True)

    def test_only_junction_rows_are_read(self):
        calls = inspect_molecules.read_calls(self.tsv)
        self.assertEqual(len(calls), 4)
        self.assertTrue(all(c.cls == "junction" for c in calls))

    def test_a_shared_cut_site_collapses_the_duplicates(self):
        calls = inspect_molecules.read_calls(self.tsv)
        groups = molecules.collapse_members(calls)
        self.assertEqual(len(groups), 2)

    def test_the_smeared_read_joins_its_molecule(self):
        calls = inspect_molecules.read_calls(self.tsv)
        groups = molecules.collapse_members(calls)
        biggest = max(groups, key=lambda g: g[0].reads)
        self.assertEqual(biggest[0].reads, 3)
        self.assertEqual({c.name for c in biggest[1]}, {"r1", "r2", "r3"})

    def test_a_different_cut_site_is_a_different_molecule(self):
        calls = inspect_molecules.read_calls(self.tsv)
        groups = molecules.collapse_members(calls)
        cut_sites = sorted(m.distal0 for m, _r in groups)
        self.assertEqual(cut_sites, [1200, 1500])

    def test_boundary_spread_measures_the_smear(self):
        calls = inspect_molecules.read_calls(self.tsv)
        groups = molecules.collapse_members(calls)
        biggest = max(groups, key=lambda g: g[0].reads)
        self.assertEqual(inspect_molecules.boundary_spread(biggest[1]), 2)

    def test_every_molecule_has_exactly_one_cut_site(self):
        calls = inspect_molecules.read_calls(self.tsv)
        for _mol, reads in molecules.collapse_members(calls):
            self.assertEqual(inspect_molecules.cut_sites(reads), 1)

    def test_span_rows_carry_one_row_per_read(self):
        calls = inspect_molecules.read_calls(self.tsv)
        groups = molecules.collapse_members(calls)
        rows = inspect_molecules.span_rows(groups)
        self.assertEqual(len(rows), 4)
        self.assertEqual(len(rows[0]), len(inspect_molecules.SPAN_HEADER))

    def test_the_offset_column_is_relative_to_the_molecule(self):
        calls = inspect_molecules.read_calls(self.tsv)
        groups = molecules.collapse_members(calls)
        rows = inspect_molecules.span_rows(groups)
        offsets = {r[6]: r[10] for r in rows}        # read_id -> offset
        self.assertEqual(offsets["r1"], 0)
        self.assertEqual(offsets["r3"], 2)

    def test_window_zero_keeps_coordinates_exact(self):
        calls = inspect_molecules.read_calls(self.tsv)
        groups = molecules.collapse_members(calls, window=0)
        self.assertEqual(len(groups), 3)

    def test_collapse_and_collapse_members_agree(self):
        """The refactor must not have changed what the pipeline counts."""
        calls = inspect_molecules.read_calls(self.tsv)
        plain = molecules.collapse(calls)
        paired = [m for m, _r in molecules.collapse_members(calls)]
        self.assertEqual(plain, paired)

    def test_read_counts_match_the_members_handed_back(self):
        calls = inspect_molecules.read_calls(self.tsv)
        for mol, reads in molecules.collapse_members(calls):
            self.assertEqual(mol.reads, len(reads))

    def test_a_file_without_the_right_columns_is_refused(self):
        bad = self.dir / "bad.tsv"
        bad.write_text("a\tb\n1\t2\n")
        with self.assertRaises(SystemExit):
            inspect_molecules.read_calls(bad)

    def test_the_cli_writes_a_per_read_table(self):
        out = self.dir / "spans.tsv"
        inspect_molecules.main(["--reads", str(self.tsv), "--tsv", str(out)])
        self.assertTrue(out.exists())
        with out.open() as fh:
            rows = list(csv.reader(fh, delimiter="\t"))
        self.assertEqual(rows[0], inspect_molecules.SPAN_HEADER)
        self.assertEqual(len(rows), 5)           # header + four reads

    def test_lanes_are_reused_when_fragments_do_not_overlap(self):
        spans = [(100, 200, "a"), (400, 500, "b"), (800, 900, "c")]
        placed = inspect_molecules.pack_lanes(spans, gap=2)
        self.assertEqual({row for row, _l, _h, _p in placed}, {0})

    def test_overlapping_fragments_get_their_own_lanes(self):
        spans = [(100, 500, "a"), (200, 600, "b"), (300, 700, "c")]
        placed = inspect_molecules.pack_lanes(spans, gap=2)
        self.assertEqual(sorted(row for row, _l, _h, _p in placed), [0, 1, 2])

    def test_pack_lanes_keeps_the_order_it_is_given(self):
        """The caller sorts by strand; re-sorting here would undo that."""
        spans = [(800, 900, "late"), (100, 200, "early")]
        placed = inspect_molecules.pack_lanes(spans, gap=2)
        self.assertEqual([p for _r, _l, _h, p in placed], ["late", "early"])

    def test_one_span_per_molecule_by_default(self):
        calls = inspect_molecules.read_calls(self.tsv)
        groups = molecules.collapse_members(calls)
        spans = inspect_molecules.pileup_spans(groups, "molecules")
        self.assertEqual(len(spans), len(groups))

    def test_one_span_per_read_when_asked(self):
        calls = inspect_molecules.read_calls(self.tsv)
        groups = molecules.collapse_members(calls)
        spans = inspect_molecules.pileup_spans(groups, "reads")
        self.assertEqual(len(spans), 4)

    def test_a_span_runs_from_insertion_to_cut_site(self):
        calls = inspect_molecules.read_calls(self.tsv)
        groups = molecules.collapse_members(calls)
        spans = inspect_molecules.pileup_spans(groups, "molecules")
        for lo, hi, (ins0, _strand, _reads) in spans:
            self.assertIn(ins0, (lo, hi))
            self.assertLess(lo, hi)

    def test_the_cli_writes_a_pileup_png(self):
        out = self.dir / "pileup.png"
        inspect_molecules.main(["--reads", str(self.tsv), "--out", str(out)])
        self.assertTrue(out.exists())
        self.assertGreater(out.stat().st_size, 1000)

    def test_a_read_level_pileup_is_also_drawn(self):
        out = self.dir / "reads.png"
        inspect_molecules.main(["--reads", str(self.tsv), "--unit", "reads",
                                "--out", str(out)])
        self.assertTrue(out.exists())

    def test_no_plot_leaves_no_png(self):
        out = self.dir / "none.png"
        inspect_molecules.main(["--reads", str(self.tsv), "--no-plot",
                                "--out", str(out)])
        self.assertFalse(out.exists())

    def test_a_window_with_nothing_in_it_is_an_error(self):
        with self.assertRaises(SystemExit):
            inspect_molecules.main(["--reads", str(self.tsv),
                                    "--at", "500000", "--near", "100"])

    def test_the_cli_can_filter_to_one_locus(self):
        out = self.dir / "near.tsv"
        inspect_molecules.main(["--reads", str(self.tsv), "--at", "1000",
                                "--near", "10", "--no-plot",
                                "--tsv", str(out)])
        with out.open() as fh:
            rows = list(csv.reader(fh, delimiter="\t"))
        self.assertEqual(len(rows), 5)           # header + four reads

    def test_the_default_window_is_sized_from_the_fragments(self):
        """A symmetric window gives each strand half the width and clips."""
        out = self.dir / "auto.png"
        info = inspect_molecules.plot_pileup(
            molecules.collapse_members(
                inspect_molecules.read_calls(self.tsv)), out)
        self.assertGreater(info["span"], 0)
        self.assertEqual(info["overflowing"], 0,
                         "the auto window should fit its own fragments")

    def test_a_forced_span_is_obeyed(self):
        out = self.dir / "forced.png"
        info = inspect_molecules.plot_pileup(
            molecules.collapse_members(
                inspect_molecules.read_calls(self.tsv)), out, span=2000)
        self.assertEqual(info["hi"] - info["lo"], 2000)

    def test_nothing_drawn_runs_past_the_window(self):
        groups = molecules.collapse_members(
            inspect_molecules.read_calls(self.tsv))
        info = inspect_molecules.plot_pileup(groups, self.dir / "fit.png")
        spans = inspect_molecules.pileup_spans(groups, "molecules")
        inside = [t for t in spans
                  if t[0] >= info["lo"] and t[1] <= info["hi"]]
        self.assertEqual(info["drawn"], len(inside))

    def test_a_filter_that_matches_nothing_is_an_error(self):
        """Better to stop than to hand back an empty table that looks real."""
        with self.assertRaises(SystemExit):
            inspect_molecules.main(["--reads", str(self.tsv), "--at", "9000",
                                    "--near", "10", "--no-plot"])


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
