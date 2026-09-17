#!/usr/bin/env python3
"""Tests for the report generator's genome resolution.

Run:  python3 -m unittest discover -s pytests   (or python3 pytests/test_generate_report.py)

Deliberately stdlib-only (unittest, no pytest) so this runs on any box that can
run the report itself — the analyst workstations have python3 and nothing else.

Why this file exists: picking the wrong assembly is not visibly wrong. On a real
mm10 sample, resolving it as human moved CN=2 from 54.7% to 48.3% and "uncalled"
from 6.2% to 17.2%, and the report looked entirely plausible either way. The
rules below are the ones that prevent that, so they are pinned here.
"""
import io
import sys
import unittest
import contextlib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'viewer'))
import generate_report as gr  # noqa: E402


def seg(chrom, start, end):
    return {'chrom': chrom, 'start': start, 'end': end, 'log2_ratio': 0.0, 'cn_state': 2}


@contextlib.contextmanager
def captured_stderr():
    buf = io.StringIO()
    with contextlib.redirect_stderr(buf):
        yield buf


class ResolveGenome(unittest.TestCase):
    """The assembly comes from the run, or the user — never from a guess."""

    def test_reference_field_selects_the_right_build(self):
        # The build matters, not just the species: hg19 and hg38 differ by up to
        # 2.8 Mb on chr9, mm9 and mm10 by 1.7 Mb on chr1.
        for ref, want in [('mm10', 'mm10'), ('GRCm38', 'mm10'), ('mm9', 'mm9'),
                          ('hg38', 'hg38'), ('GRCh38', 'hg38'),
                          ('hg19', 'hg19'), ('GRCh37', 'hg19'), ('b37', 'hg19')]:
            with self.subTest(ref=ref):
                _, sizes, label, src = gr.resolve_genome({'reference': ref}, None)
                self.assertEqual(label, want)
                self.assertEqual(sizes, gr.ASSEMBLIES[want][1])
                self.assertEqual(src, 'run_summary reference')

    def test_hg19_is_not_served_hg38_lengths(self):
        # The bug this file exists to pin: hg19 collapsed to a boolean and was
        # drawn on hg38 lengths, putting a fully-diploid profile at 100.24% of the
        # genome and warning it was "probably from another species".
        _, sizes, label, _ = gr.resolve_genome({'reference': 'hg19'}, None)
        self.assertEqual(label, 'hg19')
        self.assertEqual(sizes['chr1'], 249250621)
        self.assertNotEqual(sizes['chr1'], gr.CHROM_SIZES['chr1'])
        self.assertEqual(sizes['chr9'] - gr.CHROM_SIZES['chr9'], 2818714)

    def test_mm9_is_not_served_mm10_lengths(self):
        _, sizes, label, _ = gr.resolve_genome({'reference': 'mm9'}, None)
        self.assertEqual(label, 'mm9')
        self.assertEqual(sizes['chr1'], 197195432)
        self.assertNotEqual(sizes['chr1'], gr.MOUSE_CHROM_SIZES['chr1'])

    def test_recorded_lengths_win_and_support_any_genome(self):
        # Rat has no table here, and never will need one: the lengths the run's
        # coordinate space was built from are exact for any assembly.
        rn6 = {'chr1': 282763074, 'chr20': 56205956, 'chrX': 159970021,
               'JH123456.1': 4000}
        order, sizes, label, src = gr.resolve_genome(
            {'reference': 'rn6', 'chrom_lengths': rn6}, None)
        self.assertEqual(sizes['chr1'], 282763074)
        self.assertEqual(label, 'rn6')
        self.assertIn('recorded', src)
        self.assertEqual(order, ['chr1', 'chr20', 'chrX'],
                         'scaffolds are not plotted and must not enter the order')

    def test_recorded_lengths_beat_a_disagreeing_name(self):
        order, sizes, label, src = gr.resolve_genome(
            {'reference': 'hg38', 'chrom_lengths': {'chr1': 249250621}}, None)
        self.assertEqual(sizes['chr1'], 249250621, 'recorded lengths are authoritative')
        self.assertIn('recorded', src)

    def test_cli_genome_overrides_and_is_reported(self):
        _, sizes, label, src = gr.resolve_genome({'reference': 'hg38'}, 'mm10')
        self.assertEqual(label, 'mm10')
        self.assertEqual(src, '--genome mm10')

    def test_missing_information_stops_instead_of_guessing(self):
        with captured_stderr(), self.assertRaises(SystemExit) as cm:
            gr.resolve_genome({}, None)
        self.assertIn('--genome', str(cm.exception))

    def test_unknown_build_is_refused_not_mapped_to_a_similar_one(self):
        # rn6 by name alone has no lengths — refuse rather than draw it on hg38.
        with self.assertRaises(SystemExit) as cm:
            gr.resolve_genome({}, 'rn6')
        self.assertIn('rn6', str(cm.exception))

    def test_species_names_are_ambiguous_and_refused(self):
        # "mouse" is a species, not a build; mm9 and mm10 are both mouse.
        for name in ('mouse', 'human'):
            with self.subTest(name=name), self.assertRaises(SystemExit):
                gr.resolve_genome({}, name)


class GenomeFits(unittest.TestCase):
    """A declared assembly is still checked against the coordinates."""

    def test_rat_declared_as_human_is_caught(self):
        # rn6 chr1 is 282.8 Mb; hg38 chr1 is 248.9 Mb. Overrun is the tell.
        segments = [seg('chr1', 0, 282_763_074)]
        with captured_stderr() as err:
            ok = gr.check_genome_fits(segments, gr.CHROM_SIZES, 'hg38')
        self.assertFalse(ok)
        self.assertIn('do not fit', err.getvalue())

    def test_unplaced_scaffolds_do_not_warn(self):
        # Present on every normal mm10 run; warning about them would cry wolf.
        segments = [seg('chr1', 0, 1_000_000), seg('chrGL456210.1', 0, 100)]
        with captured_stderr() as err:
            ok = gr.check_genome_fits(segments, gr.MOUSE_CHROM_SIZES, 'mm10')
        self.assertTrue(ok)
        self.assertEqual(err.getvalue(), '')

    def test_canonical_chromosome_absent_from_assembly_warns(self):
        # rat chr20 against mm10 (which stops at chr19) — a real species mismatch.
        segments = [seg('chr1', 0, 1_000_000), seg('chr20', 0, 1_000_000)]
        with captured_stderr() as err:
            ok = gr.check_genome_fits(segments, gr.MOUSE_CHROM_SIZES, 'mm10')
        self.assertFalse(ok)
        self.assertIn('chr20', err.getvalue())

    def test_matching_assembly_is_silent(self):
        segments = [seg('chr1', 0, 190_000_000), seg('chrX', 0, 170_000_000)]
        with captured_stderr() as err:
            ok = gr.check_genome_fits(segments, gr.MOUSE_CHROM_SIZES, 'mm10')
        self.assertTrue(ok)
        self.assertEqual(err.getvalue(), '')

    def test_accepts_names_without_the_chr_prefix(self):
        segments = [seg('1', 0, 190_000_000)]
        with captured_stderr() as err:
            self.assertTrue(gr.check_genome_fits(segments, gr.MOUSE_CHROM_SIZES, 'mm10'))
        self.assertEqual(err.getvalue(), '')


if __name__ == '__main__':
    unittest.main(verbosity=2)
