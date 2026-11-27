#!/usr/bin/env python3
"""The genome-wide CN figure in the HTML report.

The CNATrace website mirrors this figure and ports changes unchanged, so the rules it
draws by are pinned here rather than left to whoever edits it next: the level a segment
is drawn at, which rows count as evidence, and that the guide lines sit exactly where
`call` puts its thresholds.

Run:  python3 -m unittest discover -s pytests
"""
import math
import re
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'viewer'))
import generate_report as gr  # noqa: E402

SIZES = {'chr1': 10_000_000, 'chr2': 10_000_000}
ORDER = ['chr1', 'chr2']


def seg(chrom, start, end, log2, cn, status='called'):
    return {'chrom': chrom, 'start': start, 'end': end,
            'log2_ratio': log2, 'cn_state': cn, 'status': status}


def bin_(chrom, start, log2, status='ok'):
    return {'chrom': chrom, 'start': start, 'end': start + 50_000,
            'log2_ratio': log2, 'status': status}


def traces_named(fig, prefix):
    return [t for t in fig.data if (t.name or '').startswith(prefix)]


class TheLegendRangesAreTheCallThresholds(unittest.TestCase):
    """Each legend entry states the log2 range of its level. Those ranges must not
    drift from the thresholds `call` actually uses, or the legend misdescribes the call."""

    def test_thresholds_match_call_rs(self):
        src = (ROOT / 'src' / 'call.rs').read_text()
        body = src[src.index('fn log2_to_cn'):]
        body = body[:body.index('\n}\n')]
        rust = [float(x) for x in re.findall(r'log2\s*<=?\s*(-?\d+\.\d+)', body)]
        self.assertEqual(rust, list(gr.GENOME_THRESHOLDS[:len(rust)]),
                         'guide lines and call.rs thresholds have drifted apart')
        self.assertEqual(gr.GENOME_THRESHOLDS[-1], gr.AMP_HIGH_LOG2)

    def test_legend_ranges_state_exactly_the_thresholds(self):
        nums = set()
        for _, _, rng, _ in gr.GENOME_LEVELS:
            nums.update(float(x.replace('−', '-'))
                        for x in re.findall(r'[−-]?\d+\.\d+', rng))
        self.assertEqual(sorted(nums), sorted(gr.GENOME_THRESHOLDS))

    def test_no_threshold_guide_lines_are_drawn(self):
        # Removed on review: with every segment in its level colour they only repeat it.
        fig = gr.genome_figure([seg('chr1', 0, 10_000_000, 0.0, 2)], [], ORDER, SIZES)
        dashed = [s for s in fig.layout.shapes if s.type == 'line' and s.line.dash == 'dash']
        self.assertEqual(dashed, [])


class Levels(unittest.TestCase):
    def test_eight_copies_is_decided_from_log2(self):
        # `call` stops at state 5, so >= 8 copies cannot come from the state alone.
        self.assertEqual(gr.genome_level(5, 2.30), 8)
        self.assertEqual(gr.genome_level(5, 2.00), 8)
        self.assertEqual(gr.genome_level(5, 1.99), 5)

    def test_ordinary_states_map_to_themselves(self):
        for cn in range(5):
            self.assertEqual(gr.genome_level(cn, 0.0), cn)

    def test_each_level_has_its_own_colour(self):
        cols = [c for _, _, _, c in gr.GENOME_LEVELS]
        self.assertEqual(len(cols), len(set(cols)), 'two levels share a colour')


class Evidence(unittest.TestCase):
    """Masked and uncovered spans are not evidence: a band, no points, no segment."""

    def setUp(self):
        self.segments = [
            seg('chr1', 0, 4_000_000, 0.58, 3),
            seg('chr1', 4_000_000, 6_000_000, -5.0, -1, 'masked'),
            seg('chr1', 6_000_000, 10_000_000, 0.0, 2),
            seg('chr2', 0, 10_000_000, 2.40, 5),
        ]
        self.bins = [
            bin_('chr1', 1_000_000, 0.60),
            # retained by a pre-mask run: real value, but inside the masked span
            bin_('chr1', 5_000_000, 3.90),
            bin_('chr1', 7_000_000, 0.02),
            bin_('chr1', 8_000_000, -5.0, 'nocov'),
            bin_('chr2', 1_000_000, 2.38),
        ]
        self.fig = gr.genome_figure(self.segments, self.bins, ORDER, SIZES)

    def test_a_masked_row_is_not_drawn_as_a_segment(self):
        # It carries the -5 sentinel by design; before this it was drawn as a CN 0 line.
        drawn = [y for t in self.fig.data if t.mode == 'lines' for y in t.y if y is not None]
        self.assertNotIn(-5.0, drawn)

    def test_a_masked_span_is_left_empty_not_banded(self):
        # As on the website heatmaps: empty, marked once in the track above the data.
        bands = [s for s in self.fig.layout.shapes
                 if s.type == 'rect' and s.yref == 'paper']
        self.assertEqual(bands, [])

    def test_a_masked_span_is_marked_in_the_track_above_the_data(self):
        track = [t for t in self.fig.data if t.fillcolor == gr.MASK_TRACK_COLOUR]
        self.assertEqual(len(track), 1)
        xs = [x for x in track[0].x if x is not None]
        ys = [y for y in track[0].y if y is not None]
        self.assertEqual((min(xs), max(xs)), (4_000_000, 6_000_000))
        lo, hi = self.fig.layout.yaxis.range
        top_of_data = max(t for t in [2.40, 2.38])   # highest drawn segment / bin
        self.assertGreater(min(ys), top_of_data, 'the track must sit above the data')
        self.assertAlmostEqual(max(ys), hi)

    def test_no_bin_is_drawn_inside_a_masked_span_or_at_the_sentinel(self):
        ys = [y for t in self.fig.data if t.mode == 'markers' and t.y is not None
              for y in t.y if y is not None]
        self.assertNotIn(3.90, ys, 'a bin inside the masked span was drawn')
        self.assertNotIn(-5.0, ys, 'a sentinel bin was drawn as evidence')
        self.assertEqual(sorted(ys), sorted([0.60, 0.02, 2.38]))

    def test_the_track_is_labelled_beside_it_not_in_the_legend(self):
        # A statement about the panel, not a copy-number level.
        self.assertFalse([t for t in self.fig.data if t.showlegend and t.name == 'masked'])
        labels = [a for a in self.fig.layout.annotations if a.text == 'masked']
        self.assertEqual(len(labels), 1)
        track = [t for t in self.fig.data if t.fillcolor == gr.MASK_TRACK_COLOUR][0]
        ys = [y for y in track.y if y is not None]
        self.assertTrue(min(ys) <= labels[0].y <= max(ys), 'label is not beside the track')

    def test_hovering_an_empty_masked_span_says_masked(self):
        areas = [t for t in self.fig.data
                 if t.name == 'masked' and t.hoveron == 'fills'
                 and t.fillcolor != gr.MASK_TRACK_COLOUR]
        self.assertEqual(len(areas), 1)

    def test_bins_are_one_neutral_trace_whatever_their_segment(self):
        # Colouring bins by their segment's level was tried and dropped: on an
        # over-segmented profile every noise segment paints its bins, and the
        # evidence layer reads as signal. Bins sit under a CN 3 and a >= 8 segment
        # here and must still be one grey trace.
        bin_traces = [t for t in self.fig.data
                      if t.mode == 'markers' and t.name == 'Bins']
        self.assertEqual(len(bin_traces), 1)
        self.assertEqual(bin_traces[0].marker.color, gr.BIN_COLOUR)
        self.assertEqual(sorted(bin_traces[0].y), [0.02, 0.60, 2.38])

    def test_a_masked_value_does_not_set_the_y_range(self):
        # 3.90 sits inside the masked span; letting it set the top would squash the rest.
        self.assertLess(self.fig.layout.yaxis.range[1], 3.90)


class NoCoverageIsNotTheMask(unittest.TestCase):
    """No reads is not the same claim as masked: a homozygous deletion has no reads too
    (K562 CDKN2A). It is left empty like any uncalled stretch and kept out of the track."""

    def setUp(self):
        segs = [seg('chr1', 0, 4_000_000, 0.0, 2),
                seg('chr1', 4_000_000, 6_000_000, -5.0, -1, 'nocov'),
                seg('chr1', 6_000_000, 10_000_000, 0.0, 2)]
        self.fig = gr.genome_figure(segs, [], ORDER, SIZES)

    def test_no_track_when_nothing_is_masked(self):
        self.assertFalse([t for t in self.fig.data if t.name == 'masked'])

    def test_hovering_it_says_no_coverage(self):
        areas = [t for t in self.fig.data if t.name == 'no coverage']
        self.assertEqual(len(areas), 1)
        self.assertEqual(areas[0].hoveron, 'fills')


class WebsiteDesign(unittest.TestCase):
    """The design of record is the website's figure (hand-off of 2026-10-09): the v0.7.x
    layout with level-coloured segment lines and the v0.8.1 mask handling."""

    def setUp(self):
        self.segs = [seg('chr1', 0, 10_000_000, 0.0, 2), seg('chr2', 0, 2_000_000, 4.7, 5)]
        self.bins = [bin_('chr1', 0, 0.1), bin_('chr2', 500_000, 4.95)]
        self.fig = gr.genome_figure(self.segs, self.bins, ORDER, SIZES)

    def test_no_copies_axis(self):
        self.assertNotIn('yaxis2', self.fig.layout.to_plotly_json())

    def test_segments_are_v07_width_lines(self):
        widths = {t.line.width for t in self.fig.data if t.mode == 'lines' and t.y
                  and any(y is not None for y in t.y)}
        self.assertEqual(widths, {gr.SEG_LINE_WIDTH})
        self.assertEqual(gr.SEG_LINE_WIDTH, 4)

    def test_y_range_reaches_the_highest_bin_with_no_edge_markers(self):
        # v0.7.x rule: [max(-5, min - 0.3), max(2, max + 0.5)] over what is drawn.
        lo, hi = self.fig.layout.yaxis.range
        self.assertAlmostEqual(hi, 4.95 + 0.5)
        symbols = [t.marker.symbol for t in self.fig.data if t.mode == 'markers']
        self.assertFalse([sym for sym in symbols if sym and 'triangle' in str(sym)])

    def test_one_legend_under_the_chart(self):
        self.assertLess(self.fig.layout.legend.y, 0)

    def test_legend_is_bins_then_the_seven_levels_in_order(self):
        names = [t.name for t in self.fig.data if t.showlegend]
        self.assertEqual(names, ['Bins'] + [f'{lab}  ({rng})' for _, lab, rng, _ in gr.GENOME_LEVELS])

    def test_an_undrawn_chromosome_draws_no_segment(self):
        # chrM is recorded but never plotted; its +5 segment must not appear.
        segs = [seg('chr1', 0, 10_000_000, 0.0, 2), seg('chrM', 0, 16_569, 5.0, 5)]
        fig = gr.genome_figure(segs, [], ORDER, SIZES)
        ys = [y for t in fig.data if t.mode == 'lines' for y in (t.y or ()) if y is not None]
        self.assertNotIn(5.0, ys)
        self.assertLess(fig.layout.yaxis.range[1], 5.0)


class OneLegendOnThePage(unittest.TestCase):
    def test_the_v07_five_class_legend_row_is_gone(self):
        # It sat under the chart as a second legend, in the old colours.
        src = (ROOT / 'viewer' / 'generate_report.py').read_text()
        self.assertNotIn('CN=2 Normal', src)
        self.assertNotIn('CN≥5 Amplification</div>', src)


class TheWholePage(unittest.TestCase):
    """Rendered end to end: the coverage bar and the Run command box."""

    LENGTHS = {'chr1': 4_000_000, 'chr2': 4_000_000}
    SEGS = [('chr1', 0, 1_000_000, 0.58, 3), ('chr1', 1_000_000, 2_000_000, 1.0, 4),
            ('chr1', 2_000_000, 3_000_000, 1.6, 5), ('chr1', 3_000_000, 4_000_000, 2.3, 5),
            ('chr2', 0, 4_000_000, 0.0, 2)]
    CMD = ("/opt/cnatrace run --bam /data/S.bam --fasta /ref/mm10.fa --bin-size 50000 "
           "--min-bin-depth-fraction 0.2 --gc-method loess --reference mm10 --sample-id S")

    def render(self, command_line):
        import json, subprocess, tempfile
        d = Path(tempfile.mkdtemp())
        self.addCleanup(__import__('shutil').rmtree, d, ignore_errors=True)
        rows = ['chrom\tstart\tend\tlog2_ratio\tcn_state']
        rows += [f'{c}\t{a}\t{b}\t{l}\t{cn}' for c, a, b, l, cn in self.SEGS]
        (d / 'S.cn_profile.tsv').write_text('\n'.join(rows) + '\n')
        summ = {'sample_id': 'S', 'reference': 'mm10', 'assay': 'WGS', 'bin_size': 50000,
                'method': 'loess', 'method_used': 'none', 'n_segments': len(self.SEGS),
                'chrom_lengths': self.LENGTHS}
        if command_line:
            summ['command_line'] = command_line
        (d / 'S.run_summary.json').write_text(json.dumps(summ))
        subprocess.run([sys.executable, str(ROOT / 'viewer' / 'generate_report.py'),
                        str(d / 'S.cn_profile.tsv'), str(d / 'out.html')],
                       check=True, capture_output=True)
        return (d / 'out.html').read_text()

    def test_the_bar_has_one_bucket_per_figure_colour(self):
        html = self.render(self.CMD)
        colour = {lab: col for _, lab, _, col in gr.GENOME_LEVELS}
        for title, level in (('Gain (CN 3)', 'CN 3'), ('Gain (CN 4)', 'CN 4'),
                             ('Amplification (CN 5–7)', 'CN 5–7'),
                             ('Amplification (≥ 8 copies)', '≥ 8 copies')):
            m = re.search(r'background:(#[0-9a-f]{6});[^"]*" title="' + re.escape(title) + r': ([\d.]+)%', html)
            self.assertIsNotNone(m, f'no bar segment for {title}')
            self.assertEqual(m.group(1), colour[level], f'{title} is not in the figure colour')
            self.assertAlmostEqual(float(m.group(2)), 12.5, places=1)

    def test_the_run_command_box_shows_the_recorded_command(self):
        html = self.render(self.CMD)
        box = html[html.index('Run command</div>'):]
        box = box[:box.index('</pre>')]
        for part in ('--min-bin-depth-fraction 0.2', '--gc-method loess', '--reference mm10'):
            self.assertIn(part, box)
        self.assertNotIn('Reconstructed', html)

    def test_an_old_summary_falls_back_and_says_so(self):
        html = self.render(None)
        self.assertIn('Reconstructed from the run summary', html)


class OnlyDrawnDataSetsTheRange(unittest.TestCase):
    def test_an_undrawn_chromosome_does_not_stretch_the_axis(self):
        # chrM is recorded but not plotted; at hundreds of copies it sits on the +5
        # clamp, and counting it squashed the +/-1 band to half its height.
        segs = [seg('chr1', 0, 10_000_000, 0.0, 2), seg('chrM', 0, 16_569, 5.0, 5)]
        bins = [bin_('chr1', 0, 0.1), bin_('chrM', 0, 5.0)]
        fig = gr.genome_figure(segs, bins, ORDER, SIZES)
        self.assertLess(fig.layout.yaxis.range[1], 3.0)


if __name__ == '__main__':
    unittest.main(verbosity=2)
