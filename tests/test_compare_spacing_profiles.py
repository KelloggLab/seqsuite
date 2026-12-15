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

import numpy as np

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


class StrongestTest(unittest.TestCase):
    """Peak picking for annotation."""

    def setUp(self):
        self.grid = np.arange(0, 81)

    def test_it_returns_the_tallest_first(self):
        h = np.zeros(81); h[40], h[60], h[20] = 5, 9, 7
        got = [int(self.grid[i]) for i in C.strongest(self.grid, h, 3)]
        self.assertEqual(got, [60, 20, 40])

    def test_adjacent_bins_can_be_collapsed_with_a_gap(self):
        """A broad peak takes one label once --annotate-gap asks it to.

        Not the default: counts are per base, so neighbouring bases are
        distinct integration sites more often than they are one peak's
        shoulders, and no height rule tells the two apart.
        """
        h = np.zeros(81); h[50], h[51], h[52] = 10, 9, 8
        h[70] = 7
        got = sorted(int(self.grid[i])
                     for i in C.strongest(self.grid, h, 2, min_gap=3))
        self.assertEqual(got, [50, 70])

    def test_by_default_the_two_tallest_bins_are_labelled(self):
        h = np.zeros(81); h[50], h[51], h[52] = 10, 9, 8
        h[70] = 7
        got = sorted(int(self.grid[i]) for i in C.strongest(self.grid, h, 2))
        self.assertEqual(got, [50, 51])

    def test_the_gap_is_configurable(self):
        h = np.zeros(81); h[50], h[52] = 10, 9
        self.assertEqual(len(C.strongest(self.grid, h, 2, min_gap=1)), 2)
        self.assertEqual(len(C.strongest(self.grid, h, 2, min_gap=5)), 1)

    def test_empty_bins_are_never_chosen(self):
        h = np.zeros(81); h[40] = 3
        self.assertEqual(len(C.strongest(self.grid, h, 5)), 1)

    def test_asking_for_more_than_exist_is_not_an_error(self):
        self.assertEqual(C.strongest(self.grid, np.zeros(81), 4), [])


class AnnotationTest(unittest.TestCase):

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.a = counts_file(self.tmp / "a.txt",
                             [(x, {44: 30, 49: 20, 52: 5}.get(x, 0))
                              for x in range(81)])
        self.b = counts_file(self.tmp / "b.txt",
                             [(x, {42: 25, 47: 22, 51: 20}.get(x, 0))
                              for x in range(81)])

    def _run(self, name="n.pdf", **kw):
        kw.setdefault("also_png", False)
        return C.compare(self.a, self.b, self.tmp / name, **kw)

    def test_no_annotation_by_default(self):
        self.assertEqual(self._run()["marked"], {"top": [], "bottom": []})

    def test_it_marks_the_strongest_in_each_half(self):
        m = self._run(name="m.pdf", annotate=2)["marked"]
        self.assertEqual([x for x, _v in m["top"]], [44, 49])
        self.assertEqual([x for x, _v in m["bottom"]], [42, 47])

    def test_the_marked_peaks_are_written_to_the_counts_file(self):
        info = self._run(name="w.pdf", annotate=2)
        text = info["counts_path"].read_text()
        self.assertIn("# top_peak\t+44", text)
        self.assertIn("# bottom_peak\t+42", text)

    def test_annotating_adds_headroom_so_labels_are_not_clipped(self):
        """The label sits above the tallest bar; without extra room it
        would be drawn off the canvas. Same data both times, so a taller
        limit can only have come from the annotation."""
        plain = self._run(name="p.pdf")["ylim"]
        marked = self._run(name="q.pdf", annotate=2)["ylim"]
        self.assertGreater(marked[1], plain[1])
        self.assertLess(marked[0], plain[0])

    def test_bigger_labels_get_proportionally_more_headroom(self):
        """Type and clearance scale together, or a larger label lands on
        the bar it points at."""
        small = self._run(name="s.pdf", annotate=2, annotate_scale=0.62)
        big = self._run(name="b.pdf", annotate=2, annotate_scale=1.24)
        self.assertGreater(big["ylim"][1], small["ylim"][1])

    def test_the_label_size_is_configurable(self):
        """Bigger type needs more rows for the same peaks. The y limit
        is capped, so rows -- not the limit -- is what must respond."""
        small = self._run(name="z.pdf", annotate=2, annotate_scale=0.4)
        big = self._run(name="z2.pdf", annotate=2, annotate_scale=3.0)
        self.assertGreaterEqual(big["annotation_rows"],
                                small["annotation_rows"])
        self.assertEqual(small["annotation_rows"], 1)

    def test_labels_never_overlap(self):
        """The property the whole placement exists for.

        Peaks 4 bp apart with labels ~6 bp wide cannot share a line, so
        they have to be stacked. This measures the boxes actually drawn
        and asserts none intersect, rather than trusting the arithmetic
        that positioned them.
        """
        a = counts_file(self.tmp / "ta.txt",
                        [(x, {40: 30, 44: 28, 48: 26, 52: 24}.get(x, 0))
                         for x in range(81)])
        b = counts_file(self.tmp / "tb.txt",
                        [(x, {41: 30, 45: 28, 49: 26, 53: 24}.get(x, 0))
                         for x in range(81)])
        info = C.compare(a, b, self.tmp / "t.pdf", annotate=4,
                         annotate_scale=1.24, also_png=False)
        boxes = info["label_boxes"]
        self.assertEqual(len(boxes), 8)
        for i in range(len(boxes)):
            for j in range(i + 1, len(boxes)):
                p, q = boxes[i], boxes[j]
                self.assertFalse(
                    p[0] < q[2] and p[2] > q[0]
                    and p[1] < q[3] and p[3] > q[1],
                    f"label box {p} overlaps {q}")

    def test_labels_do_not_overlap_at_any_size(self):
        a = counts_file(self.tmp / "sa.txt",
                        [(x, {40: 30, 45: 28, 50: 26}.get(x, 0))
                         for x in range(81)])
        b = counts_file(self.tmp / "sb.txt",
                        [(x, {42: 30, 47: 28, 52: 26}.get(x, 0))
                         for x in range(81)])
        for scale in (0.62, 1.0, 1.24, 2.0):
            info = C.compare(a, b, self.tmp / f"s{scale}.pdf", annotate=3,
                             annotate_scale=scale, also_png=False)
            boxes = info["label_boxes"]
            for i in range(len(boxes)):
                for j in range(i + 1, len(boxes)):
                    p, q = boxes[i], boxes[j]
                    self.assertFalse(
                        p[0] < q[2] and p[2] > q[0]
                        and p[1] < q[3] and p[3] > q[1],
                        f"scale {scale}: {p} overlaps {q}")

    def test_it_reports_when_the_labels_do_not_fit(self):
        """Four large labels over a full 80 bp axis need more rows than
        the canvas has; the caller must be told rather than handed a
        figure with the data crushed to a sliver."""
        info = self._run(name="nf.pdf", annotate=4, annotate_scale=1.24)
        self.assertFalse(info["annotation_fits"])
        self.assertLessEqual(info["ylim"][1],
                             C.MAX_HEADROOM * max(info["top"].max(),
                                                  info["bottom"].max())
                             * 1.001)

    def test_a_cropped_axis_fits_the_same_labels(self):
        info = self._run(name="fit.pdf", annotate=4, annotate_scale=1.24,
                         xlim=(38, 62))
        self.assertTrue(info["annotation_fits"])

    def test_the_axis_is_never_blown_out_to_fit_labels(self):
        """An earlier version fed the limit back into the label size and
        ran the axis to five times the data range."""
        info = self._run(name="cap.pdf", annotate=4, annotate_scale=3.0)
        data_top = max(info["top"].max(), info["bottom"].max())
        self.assertLessEqual(info["ylim"][1], C.MAX_HEADROOM * data_top
                             * 1.001)

    def test_xlim_crops_the_mirror_too(self):
        """--xlim was silently ignored in this layout."""
        info = self._run(name="x.pdf", xlim=(38, 62))
        self.assertEqual(info["xlim"], (38.0, 62.0))

    def test_without_xlim_the_axis_covers_the_data(self):
        info = self._run(name="f.pdf")
        self.assertEqual(info["xlim"], (-0.5, 80.5))
    """A shared limit is rarely round; the label should be."""

    def test_it_rounds_down_to_a_readable_value(self):
        for top, want in ((41.0, 40), (45.88, 40), (100.0, 100), (7.3, 5),
                          (1250.0, 1000), (3.0, 2.5), (0.84, 0.8)):
            self.assertAlmostEqual(C.nice_tick(top), want, places=9,
                                   msg=f"nice_tick({top})")

    def test_it_never_exceeds_the_limit(self):
        for top in (0.07, 1.0, 9.9, 41.0, 999.0):
            self.assertLessEqual(C.nice_tick(top), top)

    def test_zero_is_handled(self):
        self.assertEqual(C.nice_tick(0.0), 0.0)


class StackTest(unittest.TestCase):
    """N profiles as panels, sharing one x axis and one y limit."""

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        # Deliberately unequal: the tall one must set every panel's limit.
        self.files = [
            counts_file(self.tmp / "a.txt",
                        [(x, 100 if x == 40 else 1) for x in range(81)]),
            counts_file(self.tmp / "b.txt",
                        [(x, 10 if x == 50 else 1) for x in range(81)]),
            counts_file(self.tmp / "c.txt",
                        [(x, 5 if x == 60 else 1) for x in range(81)]),
            counts_file(self.tmp / "d.txt",
                        [(x, 20 if x == 55 else 1) for x in range(81)]),
        ]

    def _run(self, files=None, name="s.pdf", **kw):
        kw.setdefault("also_png", False)
        return C.stack(files or self.files, self.tmp / name, **kw)

    def test_four_profiles_make_a_figure(self):
        info = self._run()
        self.assertEqual(len(info["hists"]), 4)
        self.assertTrue((self.tmp / "s.pdf").exists())

    def test_every_panel_shares_one_y_limit(self):
        """Independent autoscaling is how a stack like this misleads, so
        this reads the limit off each axis rather than trusting the value
        the function says it chose."""
        info = self._run()
        self.assertEqual(len(set(info["panel_ylims"])), 1)
        self.assertAlmostEqual(info["panel_ylims"][0][1], 100 * 1.12,
                               places=6)

    def test_a_short_panel_is_not_stretched_to_fill_its_box(self):
        """The 5-tall profile must stay visibly shorter than the 100-tall
        one, which is the whole reason for a shared limit."""
        info = self._run(name="sh.pdf")
        self.assertEqual(info["panel_ylims"][2], info["panel_ylims"][0])

    def test_ymax_can_be_set_by_hand(self):
        info = self._run(name="y.pdf", ymax=250)
        for lo, hi in info["panel_ylims"]:
            self.assertAlmostEqual(hi, 250 * 1.12, places=6)

    def test_the_figure_grows_a_panel_at_a_time(self):
        two = C.stack(self.files[:2], self.tmp / "t.pdf", also_png=False)
        four = self._run(name="f.pdf")
        self.assertEqual(len(two["hists"]), 2)
        self.assertEqual(len(four["hists"]), 4)

    def test_panels_keep_the_order_they_were_given(self):
        info = self._run()
        peaks = [int(info["grid"][h.argmax()]) for h in info["hists"]]
        self.assertEqual(peaks, [40, 50, 60, 55])

    def test_colours_default_to_distinct_palette_entries(self):
        info = self._run()
        self.assertEqual(len(set(info["colours"])), 4)

    def test_given_colours_are_used_in_order(self):
        info = self._run(name="c.pdf",
                         colours=["#111111", "#222222", "#333333", "#444444"])
        self.assertEqual(info["colours"][2], "#333333")

    def test_normalise_puts_each_panel_on_its_own_percent(self):
        info = self._run(name="n.pdf", normalise=True)
        for h in info["hists"]:
            self.assertAlmostEqual(h.sum(), 100.0, places=6)

    def test_the_counts_file_has_one_column_per_panel(self):
        info = self._run(name="h.pdf",
                         labels=["one", "two", "three", "four"])
        lines = info["counts_path"].read_text().splitlines()
        header = [l for l in lines if l.startswith("distance_bp")][0]
        self.assertEqual(header.split("\t"),
                         ["distance_bp", "one", "two", "three", "four"])

    def test_a_mismatched_profile_is_named_not_the_whole_set(self):
        odd = counts_file(self.tmp / "odd.txt", [(x, 1) for x in range(81)],
                          bin_bp=5)
        with self.assertRaises(SystemExit) as cm:
            self._run(files=self.files[:2] + [odd], name="m.pdf")
        self.assertIn("odd.txt", str(cm.exception))

    def test_cropping_the_axis_keeps_every_bin_in_the_counts_file(self):
        """--xlim is a view, not a filter: the numbers stay complete."""
        info = self._run(name="x.pdf", xlim=(38, 80))
        for lo, hi in info["panel_xlims"]:
            self.assertEqual((lo, hi), (38.0, 80.0))
        self.assertEqual(len(info["grid"]), 81)
        rows = [l for l in info["counts_path"].read_text().splitlines()
                if l and not l.startswith(("#", "distance_bp"))]
        self.assertEqual(len(rows), 81)


class StackCliTest(unittest.TestCase):

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.files = [str(counts_file(self.tmp / f"{c}.txt",
                                      [(x, 1) for x in range(81)]))
                      for c in "abcd"]

    def test_more_than_two_files_default_to_a_stack(self):
        C.main(self.files + ["--out", str(self.tmp / "s.pdf"), "--no-png"])
        head = (self.tmp / "s.txt").read_text()
        self.assertIn("# layout\tstack", head)

    def test_two_files_still_default_to_a_mirror(self):
        C.main(self.files[:2] + ["--out", str(self.tmp / "m.pdf"),
                                 "--no-png"])
        self.assertNotIn("# layout\tstack", (self.tmp / "m.txt").read_text())

    def test_mirror_refuses_more_than_two(self):
        with self.assertRaises(SystemExit) as cm:
            C.main(self.files + ["--layout", "mirror",
                                 "--out", str(self.tmp / "x.pdf")])
        self.assertEqual(cm.exception.code, 2)

    def test_a_single_file_is_refused(self):
        with self.assertRaises(SystemExit):
            C.main([self.files[0], "--out", str(self.tmp / "x.pdf")])

    def test_label_count_must_match_file_count(self):
        with self.assertRaises(SystemExit) as cm:
            C.main(self.files + ["--labels", "one,two",
                                 "--out", str(self.tmp / "x.pdf")])
        self.assertEqual(cm.exception.code, 2)

    def test_colour_count_must_match_file_count(self):
        with self.assertRaises(SystemExit) as cm:
            C.main(self.files + ["--colours", "#111111",
                                 "--out", str(self.tmp / "x.pdf")])
        self.assertEqual(cm.exception.code, 2)

    def test_options_before_the_files_do_not_swallow_them(self):
        """A variadic --colours ate the file arguments and then argparse
        blamed the missing positional, which points at the wrong end of
        the command. One value at a time makes order irrelevant."""
        out = self.tmp / "order.pdf"
        C.main(["--out", str(out), "--no-png",
                "--labels", "a,b,c,d",
                "--colours", "#111111,#222222,#333333,#444444"]
               + self.files)
        self.assertTrue(out.exists())

    def test_the_options_can_be_repeated_instead_of_comma_joined(self):
        out = self.tmp / "rep.pdf"
        C.main(["--out", str(out), "--no-png",
                "--labels", "a", "--labels", "b",
                "--labels", "c", "--labels", "d"] + self.files)
        head = (self.tmp / "rep.txt").read_text()
        self.assertIn("# panel2_label\tc", head)

    def test_the_two_forms_agree(self):
        """Comma-joined and repeated options must give the same figure.

        Compares the data rows and the labels, not the whole file: the
        header carries absolute paths, and an earlier version patched
        those with a string replace that corrupted the comparison
        whenever the random temp directory happened to contain the
        filename it was substituting.
        """
        def payload(path):
            lines = path.read_text().splitlines()
            rows = [l for l in lines if not l.startswith("#")]
            labels = [l for l in lines if "_label\t" in l]
            return rows, labels

        C.main(["--out", str(self.tmp / "p1.pdf"), "--no-png",
                "--labels", "a,b,c,d"] + self.files)
        C.main(["--out", str(self.tmp / "p2.pdf"), "--no-png",
                "--labels", "a", "--labels", "b",
                "--labels", "c", "--labels", "d"] + self.files)
        self.assertEqual(payload(self.tmp / "p1.txt"),
                         payload(self.tmp / "p2.txt"))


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
