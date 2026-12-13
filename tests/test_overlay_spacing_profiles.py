"""Tests for the overlapping density view.

Overlaying is the layout that answers "are these at the same place?", so
the tests concentrate on the two ways it could lie: a curve that does not
sit where its counts sit, and a deep library drawn taller than a shallow
one for reasons of sequencing rather than biology.
"""

import re
import sys
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO))

import numpy as np  # noqa: E402

from apps.ecoli_profiling import overlay_spacing_profiles as O  # noqa: E402
from apps.ecoli_profiling import compare_spacing_profiles as C  # noqa: E402
from apps.ecoli_profiling import plot_spacing_window as W  # noqa: E402

from tests.test_compare_spacing_profiles import counts_file  # noqa: E402


class DensityTest(unittest.TestCase):

    def setUp(self):
        self.grid = np.arange(0, 81)
        self.points = np.linspace(0, 80, 641)

    def test_a_density_integrates_to_one(self):
        counts = np.zeros(81)
        counts[40] = 10
        counts[50] = 30
        d = O.density(self.grid, counts, self.points, 1.5)
        self.assertAlmostEqual(np.trapz(d, self.points), 1.0, places=3)

    def test_the_curve_peaks_where_the_counts_peak(self):
        counts = np.zeros(81)
        counts[55] = 100
        d = O.density(self.grid, counts, self.points, 1.5)
        self.assertAlmostEqual(self.points[d.argmax()], 55, delta=0.2)

    def test_depth_does_not_change_the_curve(self):
        """A library sequenced twice as deep must not draw twice as tall;
        that is the whole reason for normalising to unit area."""
        a = np.zeros(81)
        a[40], a[50] = 10, 30
        d1 = O.density(self.grid, a, self.points, 1.5)
        d2 = O.density(self.grid, a * 7, self.points, 1.5)
        self.assertTrue(np.allclose(d1, d2))

    def test_a_narrow_kernel_keeps_adjacent_peaks_apart(self):
        """4-6 bp periodicity is a finding; it must survive the default."""
        counts = np.zeros(81)
        counts[[44, 49, 54]] = 10
        d = O.density(self.grid, counts, self.points, O.DEFAULT_BANDWIDTH)
        peaks = [i for i in range(1, len(d) - 1)
                 if d[i] > d[i - 1] and d[i] > d[i + 1]]
        self.assertEqual(len(peaks), 3)

    def test_a_wide_kernel_merges_them(self):
        counts = np.zeros(81)
        counts[[44, 49, 54]] = 10
        d = O.density(self.grid, counts, self.points, 8.0)
        peaks = [i for i in range(1, len(d) - 1)
                 if d[i] > d[i - 1] and d[i] > d[i + 1]]
        self.assertEqual(len(peaks), 1)

    def test_an_empty_profile_gives_a_flat_zero(self):
        d = O.density(self.grid, np.zeros(81), self.points, 1.5)
        self.assertTrue(np.all(d == 0))


class OverlayTest(unittest.TestCase):

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.files = [
            counts_file(self.tmp / "a.txt",
                        [(x, 50 if x == 45 else 0) for x in range(81)]),
            counts_file(self.tmp / "b.txt",
                        [(x, 50 if x == 55 else 0) for x in range(81)]),
            counts_file(self.tmp / "c.txt",
                        [(x, 50 if x == 65 else 0) for x in range(81)]),
        ]

    def _run(self, files=None, name="o.pdf", **kw):
        kw.setdefault("also_png", False)
        return O.overlay(files or self.files, self.tmp / name, **kw)

    def test_three_profiles_share_one_axis(self):
        info = self._run()
        self.assertEqual(len(info["curves"]), 3)
        self.assertTrue((self.tmp / "o.pdf").exists())

    def test_each_curve_sits_at_its_own_peak(self):
        info = self._run()
        at = [info["points"][c.argmax()] for c in info["curves"]]
        for got, want in zip(at, (45, 55, 65)):
            self.assertAlmostEqual(got, want, delta=0.3)

    def test_the_curves_are_on_one_axes_not_separate_panels(self):
        """The point of this script: one set of axes, three curves.

        This asks the figure how many axes it drew. An earlier version
        counted matplotlib's process-wide open figures, which is global
        state owned by every other test in the suite -- it passed or
        failed depending on what ran before it, and said nothing about
        the layout it claimed to check.
        """
        info = self._run(name="ax.pdf")
        self.assertEqual(info["n_axes"], 1)
        self.assertEqual(len(info["curves"]), 3)
        self.assertIn("# layout\toverlay", (self.tmp / "ax.txt").read_text())

    def test_the_canvas_keeps_the_house_aspect(self):
        self._run(name="r.pdf")
        m = re.search(rb"/MediaBox \[ ([\d.]+) ([\d.]+) ([\d.]+) ([\d.]+) \]",
                      (self.tmp / "r.pdf").read_bytes())
        x0, y0, x1, y1 = (float(v) for v in m.groups())
        self.assertAlmostEqual((x1 - x0) / (y1 - y0),
                               W.ASPECT[0] / W.ASPECT[1], places=3)

    def test_a_deep_library_is_not_drawn_taller(self):
        deep = counts_file(self.tmp / "deep.txt",
                           [(x, 5000 if x == 45 else 0) for x in range(81)])
        info = self._run(files=[self.files[0], deep], name="d.pdf")
        self.assertAlmostEqual(info["curves"][0].max(),
                               info["curves"][1].max(), places=9)

    def test_colours_default_to_distinct_palette_entries(self):
        self.assertEqual(len(set(self._run(name="p.pdf")["colours"])), 3)

    def test_unlabelled_profiles_still_get_a_name(self):
        info = self._run(name="u.pdf")
        self.assertEqual(info["labels"][1], "profile 2")

    def test_the_counts_file_holds_one_column_per_curve(self):
        info = self._run(name="h.pdf", labels=["x", "y", "z"])
        header = [l for l in info["counts_path"].read_text().splitlines()
                  if l.startswith("distance_bp")][0]
        self.assertEqual(header.split("\t"), ["distance_bp", "x", "y", "z"])

    def test_the_bandwidth_is_recorded(self):
        info = self._run(name="bw.pdf", bandwidth=2.5)
        self.assertIn("# bandwidth_bp\t2.5",
                      info["counts_path"].read_text())

    def test_a_mismatched_profile_is_refused(self):
        odd = counts_file(self.tmp / "odd.txt", [(x, 1) for x in range(81)],
                          measured_from="3p")
        with self.assertRaises(SystemExit):
            self._run(files=self.files[:2] + [odd], name="m.pdf")

    def test_cropping_moves_the_evaluation_grid(self):
        info = self._run(name="x.pdf", xlim=(40, 70))
        self.assertEqual(info["xlim"], (40, 70))
        self.assertAlmostEqual(info["points"][0], 40)
        self.assertAlmostEqual(info["points"][-1], 70)


class OverlayCliTest(unittest.TestCase):

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.files = [str(counts_file(self.tmp / f"{c}.txt",
                                      [(x, 1) for x in range(81)]))
                      for c in "abc"]

    def test_it_runs_with_options_before_the_files(self):
        out = self.tmp / "s.pdf"
        O.main(["--out", str(out), "--no-png", "--labels", "a,b,c"]
               + self.files)
        self.assertTrue(out.exists())

    def test_a_single_file_is_refused(self):
        with self.assertRaises(SystemExit):
            O.main([self.files[0], "--out", str(self.tmp / "x.pdf")])

    def test_a_non_positive_bandwidth_is_refused(self):
        with self.assertRaises(SystemExit) as cm:
            O.main(self.files + ["--bandwidth", "0",
                                 "--out", str(self.tmp / "x.pdf")])
        self.assertEqual(cm.exception.code, 2)

    def test_label_count_must_match(self):
        with self.assertRaises(SystemExit) as cm:
            O.main(self.files + ["--labels", "one,two",
                                 "--out", str(self.tmp / "x.pdf")])
        self.assertEqual(cm.exception.code, 2)

    def test_a_bad_colour_is_refused(self):
        with self.assertRaises(SystemExit) as cm:
            O.main(self.files + ["--colours", "#zzz,#111111,#222222",
                                 "--out", str(self.tmp / "x.pdf")])
        self.assertEqual(cm.exception.code, 2)

    def test_it_shares_the_loader_with_the_other_comparison_script(self):
        """One reader, so a header change cannot drift between them."""
        self.assertIs(O.C.read_counts, C.read_counts)
        self.assertIs(O.C.load_all, C.load_all)


if __name__ == "__main__":
    unittest.main(verbosity=2)
