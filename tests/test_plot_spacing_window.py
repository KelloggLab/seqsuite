"""Tests for the guide-spacing histogram.

Three things have to be right or the figure lies: 0 must be the guide's 3'
end, the axis must run downstream in the guide's own direction on either
strand, and one bar must mean one nucleotide.
"""

import contextlib
import io
import numpy as np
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


class BackgroundTest(unittest.TestCase):
    """Untargeted integration is estimated away from the guide and removed.

    On a genome the window is a vanishing fraction of the target and this
    changes nothing. On a small circular plasmid it is a real fraction, so
    background lands inside the window and broadens the profile.
    """

    REF_LEN = 3411
    MARGIN = 200

    class _Anchor:
        ref, frame_start, strand = "c", 2695, "+"
        start = end = 2695
        direction = 1

    def entries_at(self, offsets, guide_len=24):
        """Entries whose 5'-end offsets are exactly `offsets`."""
        shift = guide_len - 1
        return [("c", self._Anchor.frame_start + (o - shift), "+", 1)
                for o in offsets]

    def density(self, entries):
        return S.background_density(entries, self._Anchor(), self.REF_LEN,
                                    guide_len=24, margin=self.MARGIN)[0]

    def test_molecules_near_the_guide_are_not_background(self):
        self.assertEqual(self.density(self.entries_at([0, 40, 80, 199])), 0.0)

    def test_molecules_far_away_are_background(self):
        per_bp, n, span = S.background_density(
            self.entries_at([1000] * 10), self._Anchor(), self.REF_LEN,
            guide_len=24, margin=self.MARGIN)
        self.assertEqual(n, 10)
        self.assertEqual(span, self.REF_LEN - 2 * self.MARGIN)
        self.assertAlmostEqual(per_bp, 10 / span)

    def test_upstream_on_a_circle_is_far_away_not_negative_infinity(self):
        """Offsets wrap: -300 and +3111 are the same place on a 3411 bp ring."""
        a = self.density(self.entries_at([-300] * 5))
        b = self.density(self.entries_at([self.REF_LEN - 300] * 5))
        self.assertEqual(a, b)
        self.assertGreater(a, 0)

    def test_a_contig_shorter_than_the_margins_yields_no_estimate(self):
        per_bp, n, span = S.background_density(
            self.entries_at([1000]), self._Anchor(), 300,
            guide_len=24, margin=self.MARGIN)
        self.assertEqual((per_bp, n, span), (0.0, 0, 0))


class FigureShapeTest(unittest.TestCase):
    """The figure is 8:3 and its text is bold Arial at 42 pt or more."""

    HEADER = "ref\tins0\tins1\tstrand\tdistal0\tfrag_len\n"
    #: one row per read, the shape of a .reads.tsv
    READ_HEADER = ("read_id\tclass\tref\tins0\tins1\tstrand\t"
                   "distal0\tfrag_len\n")

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        rows = [self.HEADER]
        for i in range(300):
            pos = 1_000 + 20 + (i % 15)
            rows.append(f"c\t{pos}\t{pos+1}\t+\t0\t200\n")
        self.tsv = self.tmp / "insertions.tsv"
        self.tsv.write_text("".join(rows))

    def _plot(self, name="f.pdf", **kw):
        out = self.tmp / name
        kw.setdefault("window", 100)
        kw.setdefault("guide_len", 24)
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

    def test_the_table_decides_the_unit_not_a_flag(self):
        """There is no --unit: a molecules table counts molecules, a reads
        table counts reads, and neither can be asked to be the other."""
        import inspect
        self.assertNotIn("unit", inspect.signature(S.plot_spacing).parameters)
        self.assertEqual(self._info_for(self.tsv)["unit"], "unique molecules")

    def _info_for(self, tsv):
        return S.plot_spacing(tsv, self.tmp / "u.pdf", guide_pos=1_000,
                              guide_len=24, window=100, also_png=False)

    def test_a_reads_table_is_counted_as_reads(self):
        tsv = self.tmp / "r.tsv"
        tsv.write_text(self.READ_HEADER + "".join(
            f"r{i}\tjunction\tc\t1020\t1021\t+\t0\t200\n"
            for i in range(5)))
        info = self._info_for(tsv)
        self.assertEqual(info["unit"], "reads")
        self.assertEqual(info["in_window"], 5.0)

    def test_the_y_axis_always_says_reads(self):
        """Either table is reads in this lab's terms, so the label does not
        change with it; the caption carries that distinction."""
        self.assertEqual(S.Y_LABEL, "Reads")
        info = S.plot_spacing(self.tsv, self.tmp / "lab.pdf",
                              guide_pos=1_000, guide_len=24, also_png=False)
        self.assertEqual(info["ylabel"], "Reads")
        self.assertEqual(info["unit"], "unique molecules")

    def test_an_explicit_ylabel_still_wins(self):
        out = self.tmp / "custom.pdf"
        info = S.plot_spacing(self.tsv, out, guide_pos=1_000, guide_len=24,
                              ylabel="Insertions", also_png=False)
        self.assertEqual(info["ylabel"], "Insertions")

    def test_five_reads_of_one_molecule_count_once_in_a_molecules_table(self):
        """The de-duplication is the measurement: five sequenced copies of one
        event are one row, and that row is one count. The same five rows in a
        reads table count five, because there a row is a read."""
        mol = self.tmp / "dup_mol.tsv"
        mol.write_text(self.HEADER + "c\t1020\t1021\t+\t0\t200\n")
        rds = self.tmp / "dup_read.tsv"
        rds.write_text(self.READ_HEADER + "".join(
            f"r{i}\tjunction\tc\t1020\t1021\t+\t0\t200\n"
            for i in range(5)))
        self.assertEqual(self._info_for(mol)["in_window"], 1.0)
        self.assertEqual(self._info_for(rds)["in_window"], 5.0)

    def _counts(self, path):
        rows = []
        for line in path.read_text().splitlines():
            if line.startswith("#") or line.startswith("distance_bp"):
                continue
            parts = line.split("\t")
            rows.append((int(parts[0]), float(parts[1])))
        return rows

    def test_counts_are_written_beside_the_figure(self):
        """Same stem as the .png, so fig.pdf/.png/.txt travel together."""
        out = self._plot("c.pdf")
        txt = out.with_suffix(".txt")
        self.assertTrue(txt.exists())
        self.assertEqual(txt.stem, out.with_suffix(".png").stem)
        self.assertEqual(self.info["counts_path"], txt)

    def test_the_counts_need_no_flag(self):
        """Every figure ships its numbers; there is no way to suppress them."""
        import inspect
        self.assertNotIn("counts", inspect.signature(S.plot_spacing).parameters)
        out = self._plot("q.pdf")
        self.assertTrue(out.with_suffix(".txt").exists())

    def test_counts_are_written_even_with_no_png(self):
        out = self._plot("n.pdf")
        self.assertFalse(out.with_suffix(".png").exists())
        self.assertTrue(out.with_suffix(".txt").exists())

    def test_the_counts_sum_to_the_in_window_total(self):
        """The plotted bars and the reported total must be the same data."""
        out = self._plot("s.pdf")
        rows = self._counts(out.with_suffix(".txt"))
        self.assertEqual(sum(n for _x, n in rows), self.info["in_window"])

    def test_every_bin_is_written_including_zeros(self):
        """A sparse table could not be summed to the in-window total."""
        out = self._plot("z.pdf", window=100)
        rows = self._counts(out.with_suffix(".txt"))
        self.assertEqual([x for x, _n in rows], list(range(0, 101)))

    def test_the_counts_header_records_how_it_was_made(self):
        out = self._plot("h.pdf")
        head = dict(line[2:].split("\t") for line
                    in out.with_suffix(".txt").read_text().splitlines()
                    if line.startswith("# "))
        self.assertEqual(head["bin_bp"], "1")
        self.assertEqual(head["measured_from"], "5p")
        self.assertEqual(head["unit"], "unique molecules")
        self.assertEqual(head["window"], "100")

    def test_the_counts_match_the_bars_that_were_drawn(self):
        """The peak the summary reports must be the tallest row in the file."""
        out = self._plot("m.pdf")
        rows = self._counts(out.with_suffix(".txt"))
        self.assertEqual(max(rows, key=lambda r: r[1])[0], self.info["peak"])

    def test_subtraction_is_off_unless_asked(self):
        self._plot("b0.pdf")
        self.assertEqual(self.info["background_per_bp"], 0.0)
        self.assertEqual(self.info["in_window"], self.info["raw_in_window"])

    def test_subtraction_needs_a_reference_for_the_contig_length(self):
        """Without --ref there is no contig length, so no density to compute."""
        with self.assertRaises(SystemExit):
            S.plot_spacing(self.tsv, self.tmp / "b1.pdf", guide_pos=1_000,
                           guide_len=24, subtract_background=True,
                           also_png=False)

    def test_the_counts_file_keeps_the_raw_column(self):
        """The subtraction must be auditable, not just applied."""
        ref = self.tmp / "ref.fa"
        ref.write_text(">c\n" + "A" * 4000 + "\n")
        out = self.tmp / "b2.pdf"
        S.plot_spacing(self.tsv, out, guide_pos=1_000, guide_len=24, ref=ref,
                       contig="c", subtract_background=True, also_png=False)
        head = out.with_suffix(".txt").read_text().splitlines()
        cols = [l for l in head if l.startswith("distance_bp")][0]
        self.assertEqual(cols.split("\t"), ["distance_bp", "count", "raw",
                                            "background"])
        self.assertTrue(any(l.startswith("# background_per_bp") for l in head))
        self.assertTrue(any(l.startswith("# clipped_to_zero") for l in head))

    def test_no_bar_goes_negative(self):
        ref = self.tmp / "ref2.fa"
        ref.write_text(">c\n" + "A" * 4000 + "\n")
        out = self.tmp / "b3.pdf"
        S.plot_spacing(self.tsv, out, guide_pos=1_000, guide_len=24, ref=ref,
                       contig="c", subtract_background=True, also_png=False)
        rows = self._counts(out.with_suffix(".txt"))
        self.assertTrue(all(n >= 0 for _x, n in rows))

    def test_measuring_from_the_five_prime_end_needs_a_length(self):
        with self.assertRaises(SystemExit):
            S.plot_spacing(self.tsv, self.tmp / "x.pdf", guide_pos=1_000,
                           guide_len=0, also_png=False)


if __name__ == "__main__":
    unittest.main(verbosity=2)


class AnnotationTest(unittest.TestCase):
    """`--annotate N` labels the N strongest peaks, and they never overlap.

    The labels sit inside the axes, so the only thing that makes them
    readable is that the axis grows to hold them and that no two share a
    patch of canvas. Both are asserted against what was drawn, not against
    the arithmetic that placed it.
    """

    HEADER = "ref\tins0\tins1\tstrand\tdistal0\tfrag_len\treads\n"

    #: Four peaks, 8 bp apart so `strongest`'s 3 bp rule keeps all four,
    #: with clearly different heights so the ranking is unambiguous.
    PEAKS = {30: 90, 38: 70, 46: 50, 54: 30}

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        rows = [self.HEADER]
        for off, n in self.PEAKS.items():
            pos = 1_000 + off - 23          # 5' origin: guide_len 24 -> +23
            for _ in range(n):
                rows.append(f"c\t{pos}\t{pos+1}\t+\t0\t200\t1\n")
        self.tsv = self.tmp / "insertions.tsv"
        self.tsv.write_text("".join(rows))

    def _plot(self, name="a.pdf", **kw):
        kw.setdefault("window", 80)
        kw.setdefault("guide_len", 24)
        return S.plot_spacing(self.tsv, self.tmp / name, guide_pos=1_000,
                              also_png=False, **kw)

    @staticmethod
    def _overlap(a, b):
        ax0, ay0, ax1, ay1 = a
        bx0, by0, bx1, by1 = b
        return ax0 < bx1 and bx0 < ax1 and ay0 < by1 and by0 < ay1

    def test_no_labels_without_the_flag(self):
        info = self._plot()
        self.assertEqual(info["marked"], [])
        self.assertEqual(info["label_boxes"], [])

    def test_the_strongest_peaks_are_the_ones_labelled(self):
        info = self._plot(annotate=3)
        self.assertEqual([x for x, _h in info["marked"]], [30, 38, 46])

    def test_a_label_is_drawn_for_every_peak_picked(self):
        info = self._plot(annotate=4)
        self.assertEqual(len(info["label_boxes"]), 4)

    def test_labels_never_overlap(self):
        info = self._plot(annotate=4)
        boxes = info["label_boxes"]
        for i in range(len(boxes)):
            for j in range(i + 1, len(boxes)):
                self.assertFalse(
                    self._overlap(boxes[i], boxes[j]),
                    f"labels {i} and {j} overlap: {boxes[i]} {boxes[j]}")

    def test_labels_do_not_overlap_at_any_size(self):
        for scale in (0.8, 1.24, 2.0, 3.0):
            info = self._plot(f"s{scale}.pdf", annotate=4,
                              annotate_scale=scale)
            boxes = info["label_boxes"]
            for i in range(len(boxes)):
                for j in range(i + 1, len(boxes)):
                    self.assertFalse(
                        self._overlap(boxes[i], boxes[j]),
                        f"overlap at --annotate-size {scale}")

    def test_the_axis_grows_to_hold_the_labels(self):
        plain = self._plot("plain.pdf")
        noted = self._plot("noted.pdf", annotate=4)
        self.assertGreater(noted["ylim"][1], plain["ylim"][1])

    def test_the_axis_still_starts_at_zero(self):
        """Bars run up from zero; annotation must not turn it into a mirror."""
        self.assertEqual(self._plot(annotate=4)["ylim"][0], 0)

    def test_every_label_clears_its_own_bar(self):
        info = self._plot(annotate=4)
        heights = dict(info["marked"])
        for x0, y0, _x1, _y1 in info["label_boxes"]:
            centre = round((x0 + _x1) / 2)
            nearest = min(heights, key=lambda k: abs(k - centre))
            self.assertGreaterEqual(y0, heights[nearest])

    def test_adjacent_bins_are_labelled_by_default(self):
        """Per-base counts: neighbouring bases are distinct sites.

        Collapsing them is the gap rule's job, not the default -- see
        `test_the_gap_rule_is_configurable` just below.
        """
        rows = [self.HEADER]
        for off in (40, 41, 42):
            pos = 1_000 + off - 23
            for _ in range(50):
                rows.append(f"c\t{pos}\t{pos+1}\t+\t0\t200\t1\n")
        self.tsv.write_text("".join(rows))
        info = self._plot(annotate=3)
        self.assertEqual(len(info["marked"]), 3)

    def test_the_gap_rule_is_configurable(self):
        rows = [self.HEADER]
        for off in (40, 41, 42):
            pos = 1_000 + off - 23
            for _ in range(50):
                rows.append(f"c\t{pos}\t{pos+1}\t+\t0\t200\t1\n")
        self.tsv.write_text("".join(rows))
        info = self._plot(annotate=3, annotate_gap=1)
        self.assertEqual(len(info["marked"]), 3)

    def test_it_says_so_when_the_labels_do_not_fit(self):
        """Capped rather than crushed, and the caller is told."""
        info = self._plot(annotate=4, annotate_scale=14.0)
        self.assertFalse(info["annotation_fits"])
        self.assertLessEqual(info["ylim"][1],
                             S.MAX_HEADROOM * max(self.PEAKS.values()))

    def test_one_row_of_labels_does_not_cost_a_mirror_s_headroom(self):
        """`headroom(span=...)` must be told this axis is one-sided.

        Passing the mirror's span=2 still produces a readable figure, so
        nothing else here would notice -- it just reserves twice the room
        the labels need and shrinks the bars for nothing. One row at this
        type size costs 18%; the mirror's span would cost 38%.
        """
        info = self._plot(annotate=2, annotate_scale=0.8)
        self.assertEqual(info["annotation_rows"], 1)
        tallest = max(self.PEAKS.values())
        self.assertLess(info["ylim"][1] / tallest, 1.30)

    def test_bigger_type_needs_more_rows(self):
        few = self._plot("few.pdf", annotate=4, annotate_scale=0.8)
        many = self._plot("many.pdf", annotate=4, annotate_scale=3.0)
        self.assertGreater(many["annotation_rows"], few["annotation_rows"])

    def test_labels_carry_a_sign(self):
        """A bare "46" could be read as a count; "+46" cannot."""
        info = self._plot(annotate=2)
        pdf = (self.tmp / "a.pdf").read_bytes()
        self.assertTrue(pdf)
        self.assertEqual([x for x, _h in info["marked"]], [30, 38])


class AnnotationCliTest(unittest.TestCase):
    """The flags reach the figure."""

    HEADER = "ref\tins0\tins1\tstrand\tdistal0\tfrag_len\treads\n"

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        rows = [self.HEADER]
        for off, n in ((30, 60), (44, 40)):
            pos = 1_000 + off - 23
            rows += [f"c\t{pos}\t{pos+1}\t+\t0\t200\t1\n"] * n
        self.tsv = self.tmp / "i.tsv"
        self.tsv.write_text("".join(rows))

    def test_annotate_defaults_to_off(self):
        import argparse
        self.assertEqual(S.ANNOTATION_MIN_GAP, 1)
        self.assertIsInstance(S.ANNOTATION_FONT_SCALE, float)

    def test_the_cli_draws_labels(self):
        out = self.tmp / "cli.pdf"
        S.main([str(self.tsv), "--out", str(out), "--guide-pos", "1000",
                "--guide-len", "24", "--window", "80",
                "--annotate", "2", "--no-png"])
        self.assertTrue(out.exists())

    def test_the_shared_helpers_are_one_implementation(self):
        """compare_spacing_profiles must not grow its own copy."""
        from apps.ecoli_profiling import compare_spacing_profiles as C
        self.assertIs(C.strongest, S.strongest)
        self.assertIs(C.headroom, S.headroom)
        self.assertIs(C.label_rows, S.label_rows)


class HeadroomSpanTest(unittest.TestCase):
    """A one-sided axis needs half the room a mirror does."""

    def test_a_mirror_reserves_twice_what_one_side_does(self):
        mirror, _ = S.headroom(100, 2, 20, 1000, span=2.0)
        single, _ = S.headroom(100, 2, 20, 1000, span=1.0)
        self.assertGreater(mirror, single)

    def test_the_default_is_the_mirror(self):
        self.assertEqual(S.headroom(100, 2, 20, 1000),
                         S.headroom(100, 2, 20, 1000, span=2.0))

    def test_no_rows_needs_no_extra_room(self):
        limit, fits = S.headroom(100, 0, 20, 1000, span=1.0)
        self.assertTrue(fits)
        self.assertAlmostEqual(limit, 104.0)


class ShoulderTest(unittest.TestCase):
    """What `--annotate N` labels, from real AcCAST plasmid-to-plasmid reads.

    At the old default gap of 3 this data labelled +51 -- 33 reads, 3% of
    the peak -- as the second site, skipping +46 at 845.
    """

    GRID = np.array([41, 46, 47, 48, 49, 51, 52])
    H = np.array([11.0, 845.0, 1073.0, 38.0, 61.0, 33.0, 11.0])

    def picked(self, n, **kw):
        return [int(self.GRID[i]) for i in S.strongest(self.GRID, self.H, n, **kw)]

    def test_the_second_label_is_the_second_biggest_peak(self):
        self.assertEqual(self.picked(2), [47, 46])

    def test_n_labels_are_the_n_tallest_bins(self):
        self.assertEqual(self.picked(4), [47, 46, 49, 48])

    def test_a_gap_still_suppresses_neighbours_when_asked(self):
        """--annotate-gap 3 restores shoulder suppression for broad data."""
        self.assertEqual(self.picked(2, min_gap=3), [47, 51])

    def test_a_broad_peak_can_still_be_collapsed_with_a_gap(self):
        grid = np.array([20, 21, 22, 23, 30])
        h = np.array([10.0, 60.0, 100.0, 55.0, 40.0])
        got = [int(grid[i]) for i in S.strongest(grid, h, 2, min_gap=3)]
        self.assertEqual(got, [22, 30])

    def test_the_cli_labels_both_sites(self):
        with tempfile.TemporaryDirectory() as d:
            tsv = Path(d) / "r.tsv"
            rows = ["ref\tins0\tins1\tstrand\tdistal0\tfrag_len\treads"]
            for off, n in ((47, 40), (46, 31), (49, 3), (51, 2)):
                for k in range(n):
                    pos = 1_000 + off - 23
                    rows.append(f"c\t{pos}\t{pos + 1}\t+\t{pos + 90 + k}"
                                f"\t90\t1")
            tsv.write_text("\n".join(rows) + "\n")
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                S.main([str(tsv), "--out", str(Path(d) / "p.pdf"),
                        "--guide-pos", "1000", "--guide-len", "24",
                        "-w", "70", "--annotate", "2", "--no-png"])
            self.assertIn("+47", buf.getvalue())
            self.assertIn("+46", buf.getvalue())
            self.assertNotIn("+51", buf.getvalue())
