"""Tests for the guide-spacing histogram.

Three things have to be right or the figure lies: 0 must be the guide's 3'
end, the axis must run downstream in the guide's own direction on either
strand, and one bar must mean one nucleotide.
"""

import re
import sys
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO))

from apps.ecoli_profiling import plot_spacing_window as S  # noqa: E402


class SpacingTest(unittest.TestCase):
    """Offsets from the 3' end: `frame_start` with no shift."""

    def entries(self, *positions):
        return [("c", p, "+", 1) for p in positions]

    def spacings(self, entries, anchor, window):
        return S.spacings(entries, anchor, window, from_5p=False)

    def test_zero_is_the_end_of_the_guide(self):
        anchor = S.FixedAnchor("c", 1_000)
        offs, _, _ = self.spacings(self.entries(1_000), anchor, 100)
        self.assertEqual(offs.tolist(), [0])

    def test_the_window_runs_downstream_only(self):
        """Upstream insertions are excluded, not folded onto the positive axis."""
        anchor = S.FixedAnchor("c", 1_000)
        offs, _, dropped = self.spacings(self.entries(990, 1_010), anchor, 100)
        self.assertEqual(offs.tolist(), [10])
        self.assertEqual(dropped, 1)

    def test_past_the_window_is_dropped_and_counted(self):
        anchor = S.FixedAnchor("c", 1_000)
        offs, _, dropped = self.spacings(self.entries(1_050, 1_500), anchor, 100)
        self.assertEqual(offs.tolist(), [50])
        self.assertEqual(dropped, 1)

    def test_the_window_edges_are_inclusive(self):
        anchor = S.FixedAnchor("c", 1_000)
        offs, _, _ = self.spacings(self.entries(1_000, 1_100), anchor, 100)
        self.assertEqual(sorted(offs.tolist()), [0, 100])

    def test_a_minus_strand_guide_reads_the_other_way(self):
        """Downstream of a minus-strand guide is a *lower* coordinate."""
        anchor = S.FixedAnchor("c", 1_000, strand="-")
        offs, _, dropped = self.spacings(self.entries(970, 1_030), anchor, 100)
        self.assertEqual(offs.tolist(), [30])
        self.assertEqual(dropped, 1)

    def test_weights_carry_read_counts(self):
        anchor = S.FixedAnchor("c", 1_000)
        _, wts, _ = self.spacings([("c", 1_020, "+", 9)], anchor, 100)
        self.assertEqual(wts.tolist(), [9.0])


class FivePrimeOriginTest(unittest.TestCase):
    """Offsets from the 5' end are the 3' offset plus the spacer length - 1.

    `Anchor.frame_start` is the 3' end ("the protospacer end the PAM abuts"),
    so the 5' origin sits `guide_len - 1` bases back along the guide. If that
    shift were dropped, every number in the figure would be short by the
    length of the spacer.
    """

    GUIDE_LEN = 24

    def test_the_five_prime_base_is_zero(self):
        anchor = S.FixedAnchor("c", 1_000)          # 3' end at 1,000
        offs, _, _ = S.spacings([("c", 1_000 - (self.GUIDE_LEN - 1), "+", 1)],
                                anchor, 100, guide_len=self.GUIDE_LEN)
        self.assertEqual(offs.tolist(), [0])

    def test_the_three_prime_base_is_the_spacer_length_less_one(self):
        anchor = S.FixedAnchor("c", 1_000)
        offs, _, _ = S.spacings([("c", 1_000, "+", 1)], anchor, 100,
                                guide_len=self.GUIDE_LEN)
        self.assertEqual(offs.tolist(), [self.GUIDE_LEN - 1])

    def test_it_is_the_three_prime_offset_shifted(self):
        entries = [("c", 1_000 + d, "+", 1) for d in (0, 10, 25)]
        anchor = S.FixedAnchor("c", 1_000)
        three, _, _ = S.spacings(entries, anchor, 200, from_5p=False)
        five, _, _ = S.spacings(entries, anchor, 200,
                                guide_len=self.GUIDE_LEN)
        self.assertEqual((five - three).tolist(),
                         [self.GUIDE_LEN - 1] * len(entries))

    def test_it_holds_on_the_minus_strand(self):
        """Downstream is a lower coordinate; the shift must not flip."""
        anchor = S.FixedAnchor("c", 1_000, strand="-")
        offs, _, _ = S.spacings([("c", 1_000 + (self.GUIDE_LEN - 1), "+", 1)],
                                anchor, 100, guide_len=self.GUIDE_LEN)
        self.assertEqual(offs.tolist(), [0])


class FigureShapeTest(unittest.TestCase):
    """The figure is 8:3 and its text is bold Arial at 42 pt or more."""

    HEADER = "ref\tins0\tins1\tstrand\tdistal0\tfrag_len\treads\n"

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        rows = [self.HEADER]
        for i in range(300):
            pos = 1_000 + 20 + (i % 15)
            rows.append(f"c\t{pos}\t{pos+1}\t+\t0\t200\t1\n")
        self.tsv = self.tmp / "insertions.tsv"
        self.tsv.write_text("".join(rows))

    def _plot(self, name="f.pdf", **kw):
        out = self.tmp / name
        kw.setdefault("window", 100)
        kw.setdefault("guide_len", 24)
        kw.setdefault("unit", "molecules")
        self.info = S.plot_spacing(self.tsv, out, guide_pos=1_000,
                                   also_png=False, **kw)
        return out

    def _media_box(self, pdf: Path):
        m = re.search(rb"/MediaBox \[ ([\d.]+) ([\d.]+) ([\d.]+) ([\d.]+) \]",
                      pdf.read_bytes())
        x0, y0, x1, y1 = (float(v) for v in m.groups())
        return x1 - x0, y1 - y0

    def test_the_saved_canvas_is_eight_by_three(self):
        """bbox_inches='tight' would crop to the ink and break this."""
        w, h = self._media_box(self._plot())
        self.assertAlmostEqual(w / h, 8 / 3, places=3)

    def test_the_ratio_holds_at_any_scale(self):
        for scale in (1.0, 2.0, 3.5):
            w, h = self._media_box(self._plot(f"s{scale}.pdf", scale=scale))
            self.assertAlmostEqual(w / h, 8 / 3, places=3)
            self.assertAlmostEqual(w / 72.0, 8 * scale, places=2)

    def test_figure_size_helper_is_eight_by_three(self):
        w, h = S.figure_size(2.0)
        self.assertEqual((w, h), (16.0, 6.0))

    def test_bars_are_outlined_in_black(self):
        """With 1 bp bars that touch, the outline is what keeps adjacent
        nucleotides from reading as one filled block."""
        self.assertEqual(S.BAR_EDGE_COLOUR, "black")
        self.assertGreater(S.BAR_EDGE_WIDTH, 0)

    def test_the_outline_is_thinner_than_the_axis_spines(self):
        self.assertLess(S.BAR_EDGE_WIDTH, S.PUBLICATION_RC["axes.linewidth"])

    def test_bars_are_exactly_one_bin_wide(self):
        """Wider bars would overlap and merge adjacent nucleotides; the
        physical width comes from the 16:3 canvas instead."""
        self.assertEqual(S.BAR_WIDTH, 1.0)

    #: Keys that are type sizes. `xtick.major.size` also ends in "size" but
    #: is a tick mark's length in points, so matching on the suffix alone
    #: would test the wrong thing.
    FONT_KEYS = ("font.size", "axes.labelsize", "axes.titlesize",
                 "xtick.labelsize", "ytick.labelsize", "legend.fontsize")

    def test_every_font_size_is_at_least_fortytwo(self):
        sizes = {k: S.PUBLICATION_RC[k] for k in self.FONT_KEYS}
        self.assertEqual(len(sizes), len(self.FONT_KEYS))
        self.assertTrue(all(v >= 42 for v in sizes.values()), sizes)

    def test_the_plot_area_keeps_most_of_the_canvas(self):
        """Absolute point sizes eat a fixed canvas: at 84 pt the axes held
        only 13% of the height. The fonts must leave the data the majority."""
        import matplotlib.pyplot as plt
        with plt.rc_context(S.PUBLICATION_RC):
            fig, ax = plt.subplots(figsize=S.figure_size(2.0))
            ax.bar([1, 2], [1, 2])
            ax.set_xlabel("Distance (bp)")
            ax.set_ylabel("Reads")
            fig.tight_layout()
            self.assertGreater(ax.get_position().height, 0.5)
            plt.close(fig)

    def test_the_axis_labels_are_larger_still(self):
        self.assertGreater(S.PUBLICATION_RC["axes.labelsize"],
                           S.PUBLICATION_RC["xtick.labelsize"])

    def test_no_text_slips_through_at_the_matplotlib_default(self):
        """Any text property left unset would render at 10 pt."""
        for key in self.FONT_KEYS:
            self.assertIn(key, S.PUBLICATION_RC)

    def test_the_fonts_are_bold_arial(self):
        self.assertEqual(S.PUBLICATION_RC["font.weight"], "bold")
        self.assertEqual(S.PUBLICATION_RC["axes.labelweight"], "bold")
        self.assertEqual(S.PUBLICATION_RC["font.sans-serif"][0], "Arial")

    def test_the_pdf_text_stays_editable(self):
        blob = self._plot("e.pdf").read_bytes()
        self.assertNotIn(b"/Type3", blob)
        self.assertIn(b"/FontFile2", blob)

    def test_it_reports_what_fell_outside_the_window(self):
        self._plot("r.pdf", window=10)
        self.assertEqual(self.info["in_window"] + self.info["dropped"], 300)

    def test_the_busiest_nucleotide_is_reported(self):
        """Fixture insertions sit 20-34 bp from the 3' end, so +23 from the 5'."""
        self._plot("p.pdf")
        self.assertTrue(43 <= self.info["peak"] <= 57, self.info["peak"])

    def test_the_default_counts_de_duplicated_molecules(self):
        import inspect
        sig = inspect.signature(S.plot_spacing)
        self.assertEqual(sig.parameters["unit"].default, "molecules")

    def test_the_y_axis_always_says_reads(self):
        """Both units are reads in this lab's terms, so the label does not
        change with the unit; the caption carries that distinction."""
        self.assertEqual(S.Y_LABEL, "Reads")
        for unit in ("molecules", "reads"):
            info = S.plot_spacing(self.tsv, self.tmp / f"lab_{unit}.pdf",
                                  guide_pos=1_000, guide_len=24, unit=unit,
                                  also_png=False)
            self.assertEqual(info["ylabel"], "Reads")
            self.assertEqual(info["unit"], unit)

    def test_an_explicit_ylabel_still_wins(self):
        out = self.tmp / "custom.pdf"
        info = S.plot_spacing(self.tsv, out, guide_pos=1_000, guide_len=24,
                              ylabel="Insertions", also_png=False)
        self.assertEqual(info["ylabel"], "Insertions")

    def test_reads_and_molecules_differ_when_rows_are_duplicated(self):
        """A row with reads=5 is five reads but one molecule."""
        tsv = self.tmp / "dup.tsv"
        tsv.write_text(self.HEADER + "c\t1020\t1021\t+\t0\t200\t5\n")
        r = S.plot_spacing(tsv, self.tmp / "r.pdf", guide_pos=1_000,
                           guide_len=24, unit="reads", also_png=False)
        m = S.plot_spacing(tsv, self.tmp / "m.pdf", guide_pos=1_000,
                           guide_len=24, unit="molecules", also_png=False)
        self.assertEqual(r["in_window"], 5.0)
        self.assertEqual(m["in_window"], 1.0)

    def test_measuring_from_the_five_prime_end_needs_a_length(self):
        with self.assertRaises(SystemExit):
            S.plot_spacing(self.tsv, self.tmp / "x.pdf", guide_pos=1_000,
                           guide_len=0, also_png=False)


if __name__ == "__main__":
    unittest.main(verbosity=2)
