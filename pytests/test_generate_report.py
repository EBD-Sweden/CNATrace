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
    """The assembly comes from the pipeline or the user — never from a guess."""

    def test_reference_field_from_run_summary_wins(self):
        for ref, want_mouse in [('mm10', True), ('mm9', True), ('GRCm39', True),
                                ('hg38', False), ('hg19', False), ('GRCh38', False)]:
            with self.subTest(ref=ref):
                is_mouse, src = gr.resolve_genome({'reference': ref}, None)
                self.assertEqual(is_mouse, want_mouse)
                self.assertEqual(src, 'run_summary reference')

    def test_fasta_path_is_used_when_reference_absent(self):
        is_mouse, _ = gr.resolve_genome({'fasta': '/ref/mm10/mm10.fa'}, None)
        self.assertTrue(is_mouse)

    def test_cli_genome_overrides_and_is_reported(self):
        is_mouse, src = gr.resolve_genome({'reference': 'hg38'}, 'mm10')
        self.assertTrue(is_mouse, 'an explicit --genome must win over the summary')
        self.assertEqual(src, '--genome mm10')

    def test_missing_information_stops_instead_of_guessing(self):
        # The whole point: no summary and no flag must not silently pick a species.
        with captured_stderr(), self.assertRaises(SystemExit) as cm:
            gr.resolve_genome({}, None)
        self.assertNotEqual(cm.exception.code, 0)
        msg = str(cm.exception)
        self.assertIn('--genome', msg, 'the error must say how to fix it')

    def test_unsupported_species_is_refused_not_coerced(self):
        with self.assertRaises(SystemExit) as cm:
            gr.resolve_genome({}, 'rn6')
        self.assertIn('rn6', str(cm.exception))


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
