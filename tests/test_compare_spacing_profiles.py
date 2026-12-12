"""Tests for the back-to-back spacing comparison.

The input is the counts .txt that plot_spacing_window writes, so the two
halves are exactly the numbers already plotted. The mirror only means
something if both were measured the same way, which this script checks
rather than assumes.
"""

import re
import sys
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO))

from apps.ecoli_profiling import compare_spacing_profiles as C  # noqa: E402
from apps.ecoli_profiling import plot_spacing_window as W  # noqa: E402


def counts_file(path, counts, **header):
    head = {"unit": "molecules", "window": 80, "bin_bp": 1,
            "measured_from": "5p"}
    head.update(header)
    lines = [f"# {k}\t{v}" for k, v in head.items()]
    lines.append("distance_bp\tcount")
    lines += [f"{x}\t{n:g}" for x, n in counts]
    path.write_text("\n".join(lines) + "\n")
    return path


class ReadCountsTest(unittest.TestCase):

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())

    def test_it_reads_header_and_counts(self):
        p = counts_file(self.tmp / "a.txt", [(0, 0), (1, 5), (2, 3)])
        head, x, c = C.read_counts(p)
        self.assertEqual(head["unit"], "molecules")
        self.assertEqual(x.tolist(), [0, 1, 2])
        self.assertEqual(c.tolist(), [0.0, 5.0, 3.0])

    def test_it_reads_the_plotted_column_not_the_raw_one(self):
        """With background subtraction the file carries count/raw/background;
        the figure showed `count`, so that is what gets mirrored."""
        p = self.tmp / "b.txt"
        p.write_text("# unit\tmolecules\n"
                     "distance_bp\tcount\traw\tbackground\n"
                     "0\t7\t10\t3.0\n1\t2\t5\t3.0\n")
        _h, x, c = C.read_counts(p)
        self.assertEqual(c.tolist(), [7.0, 2.0])

    def test_a_table_that_is_not_a_counts_file_is_refused(self):
        p = self.tmp / "c.txt"
        p.write_text("ref\tins0\tstrand\nc\t100\t+\n")
        with self.assertRaises(SystemExit):
            C.read_counts(p)

    def test_an_empty_counts_file_is_refused(self):
        p = self.tmp / "d.txt"
        p.write_text("# unit\tmolecules\ndistance_bp\tcount\n")
        with self.assertRaises(SystemExit):
            C.read_counts(p)


class AlignmentTest(unittest.TestCase):
    """Two profiles measured differently do not share an x axis."""

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.rows = [(x, x) for x in range(0, 81)]

    def _pair(self, **b_header):
        a = counts_file(self.tmp / "a.txt", self.rows)
        b = counts_file(self.tmp / "b.txt", self.rows, **b_header)
        return a, b

    def _compare(self, a, b, name="f.pdf", **kw):
        kw.setdefault("also_png", False)
        return C.compare(a, b, self.tmp / name, **kw)

    def test_matching_profiles_are_accepted(self):
        a, b = self._pair()
        self.assertTrue(self._compare(a, b))

    def test_a_different_window_is_refused(self):
        a, b = self._pair(window=100)
        with self.assertRaises(SystemExit):
            self._compare(a, b)

    def test_a_different_bin_size_is_refused(self):
        a, b = self._pair(bin_bp=5)
        with self.assertRaises(SystemExit):
            self._compare(a, b)

    def test_a_different_guide_end_is_refused(self):
        """A 3p profile against a 5p one is offset by the spacer length."""
        a, b = self._pair(measured_from="3p")
        with self.assertRaises(SystemExit):
            self._compare(a, b)

    def test_mixing_molecules_with_raw_reads_is_refused(self):
        """One de-duplicated and one not is the mistake worth catching."""
        a, b = self._pair(unit="reads")
        with self.assertRaises(SystemExit):
            self._compare(a, b)

    def test_force_overrides_the_check(self):
        a, b = self._pair(unit="reads")
        self.assertTrue(self._compare(a, b, "forced.pdf", force=True))


class ColourTest(unittest.TestCase):
    """Hex codes are checked before any counts are read."""

    def test_hex_codes_of_each_length_are_accepted(self):
        for v in ("#76c05f", "#abc", "#76c05fff", "#AABBCC"):
            self.assertEqual(C.check_colour(v, "top"), v)

    def test_named_colours_still_work(self):
        self.assertEqual(C.check_colour("tomato", "top"), "tomato")

    def test_a_bad_hex_code_is_refused(self):
        import argparse
        for v in ("#zzz", "76c05f", "#12345", "notacolour"):
            with self.assertRaises(argparse.ArgumentTypeError):
                C.check_colour(v, "top")

    def test_the_message_names_which_half_was_wrong(self):
        import argparse
        with self.assertRaises(argparse.ArgumentTypeError) as cm:
            C.check_colour("#zzz", "bottom colour")
        self.assertIn("bottom colour", str(cm.exception))

    def test_a_bad_colour_exits_cleanly_rather_than_raising(self):
        """argparse only formats ArgumentTypeError from a type= callable, so
        the CLI has to route it through ap.error itself."""
        with self.assertRaises(SystemExit) as cm:
            C.main(["a.txt", "b.txt", "--out", "o.pdf",
                    "--colours", "#zzz", "#30638e"])
        self.assertEqual(cm.exception.code, 2)


class FigureTest(unittest.TestCase):

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.a = counts_file(self.tmp / "a.txt",
                             [(x, 10 if x == 40 else 1) for x in range(81)])
        self.b = counts_file(self.tmp / "b.txt",
                             [(x, 20 if x == 50 else 2) for x in range(81)])

    def _run(self, name="f.pdf", **kw):
        out = self.tmp / name
        kw.setdefault("also_png", False)
        self.info = C.compare(self.a, self.b, out, **kw)
        return out

    def _rows(self, path):
        out = []
        for line in path.read_text().splitlines():
            if line.startswith("#") or line.startswith("distance_bp"):
                continue
            x, t, b = line.split("\t")
            out.append((int(x), float(t), float(b)))
        return out

    def test_it_writes_a_figure_and_a_counts_file(self):
        out = self._run()
        self.assertTrue(out.exists())
        self.assertTrue(out.with_suffix(".txt").exists())

    def test_the_canvas_keeps_the_house_aspect(self):
        out = self._run()
        m = re.search(rb"/MediaBox \[ ([\d.]+) ([\d.]+) ([\d.]+) ([\d.]+) \]",
                      out.read_bytes())
        x0, y0, x1, y1 = (float(v) for v in m.groups())
        self.assertAlmostEqual((x1 - x0) / (y1 - y0),
                               W.ASPECT[0] / W.ASPECT[1], places=3)

    def test_the_first_file_goes_on_top(self):
        rows = self._rows(self._run().with_suffix(".txt"))
        self.assertEqual(max(rows, key=lambda r: r[1])[0], 40)

    def test_the_second_file_goes_underneath(self):
        rows = self._rows(self._run().with_suffix(".txt"))
        self.assertEqual(max(rows, key=lambda r: r[2])[0], 50)

    def test_swapping_the_inputs_swaps_the_halves(self):
        self._run("one.pdf")
        top, bottom = self.info["totals"]
        back = C.compare(self.b, self.a, self.tmp / "two.pdf", also_png=False)
        self.assertEqual(back["totals"], (bottom, top))

    def test_both_halves_are_recorded_as_positive(self):
        """The sign is a drawing choice; the stored counts are magnitudes."""
        rows = self._rows(self._run().with_suffix(".txt"))
        self.assertTrue(all(t >= 0 and b >= 0 for _x, t, b in rows))

    def test_normalise_puts_both_on_a_percent_scale(self):
        rows = self._rows(self._run("n.pdf", normalise=True)
                          .with_suffix(".txt"))
        self.assertAlmostEqual(sum(t for _x, t, _b in rows), 100.0, places=4)
        self.assertAlmostEqual(sum(b for _x, _t, b in rows), 100.0, places=4)

    def test_without_normalise_the_totals_are_the_input_totals(self):
        self._run("r.pdf")
        self.assertEqual(self.info["totals"], (10 + 80, 20 + 160))

    def test_profiles_of_different_length_are_unioned_not_truncated(self):
        short = counts_file(self.tmp / "s.txt", [(x, 1) for x in range(0, 41)],
                            window=80)
        info = C.compare(self.a, short, self.tmp / "u.pdf", also_png=False)
        self.assertEqual(info["grid"].tolist(), list(range(0, 81)))
        self.assertEqual(info["bottom"][60], 0.0)

    def test_the_chosen_colours_reach_the_figure(self):
        out = self._run("col.pdf", top_colour="#d1495b",
                        bottom_colour="#30638e")
        self.assertTrue(out.exists())

    def test_the_header_records_where_each_half_came_from(self):
        out = self._run("h.pdf", labels=("upper", "lower"))
        head = dict(l[2:].split("\t") for l in
                    out.with_suffix(".txt").read_text().splitlines()
                    if l.startswith("# ") and "\t" in l)
        self.assertEqual(head["top_label"], "upper")
        self.assertEqual(head["bottom_label"], "lower")
        self.assertTrue(head["top"].endswith("a.txt"))
        self.assertTrue(head["bottom"].endswith("b.txt"))
        self.assertEqual(head["top_unit"], "molecules")


if __name__ == "__main__":
    unittest.main(verbosity=2)
