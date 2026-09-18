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




class ChromosomeSelection(unittest.TestCase):
    """Which sequences get plotted, and in what order.

    Fixtures are real chromosome sets from the survey in
    notes/ISSUE-chromosome-naming.md (UCSC goldenPath + Ensembl REST). The old rule
    — `chr` + digits, or X/Y/M — dropped every chromosome of wheat, barley and
    yeast, five of six in C. elegans, four in Drosophila, and Z/W in birds.
    """

    # name -> (sizes, expected plotted order)
    CASES = {
        'human': (
            {f'chr{i}': 250_000_000 - i for i in range(1, 23)}
            | {'chrX': 156_040_895, 'chrY': 57_227_415, 'chrM': 16_569,
               'chrUn_GL000195v1': 182_896, 'chr1_KI270706v1_random': 175_055},
            [f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY'],
        ),
        'drosophila': (
            {'chr2L': 23_513_712, 'chr2R': 25_286_936, 'chr3L': 28_110_227,
             'chr3R': 32_079_331, 'chr4': 1_348_131, 'chrX': 23_542_271,
             'chrY': 3_667_352, 'chrM': 19_524, '211000022278279': 12_714},
            ['chr2L', 'chr2R', 'chr3L', 'chr3R', 'chr4', 'chrX', 'chrY'],
        ),
        'yeast': (
            {f'chr{r}': n for r, n in [
                ('I', 230_218), ('II', 813_184), ('III', 316_620), ('IV', 1_531_933),
                ('V', 576_874), ('VI', 270_161), ('VII', 1_090_940), ('VIII', 562_643),
                ('IX', 439_888), ('X', 745_751), ('XI', 666_816), ('XII', 1_078_177),
                ('XIII', 924_431), ('XIV', 784_333), ('XV', 1_091_291), ('XVI', 948_066)]}
            | {'chrM': 85_779},
            ['chrI', 'chrII', 'chrIII', 'chrIV', 'chrV', 'chrVI', 'chrVII', 'chrVIII',
             'chrIX', 'chrX', 'chrXI', 'chrXII', 'chrXIII', 'chrXIV', 'chrXV', 'chrXVI'],
        ),
        'c_elegans': (
            {'chrI': 15_072_434, 'chrII': 15_279_421, 'chrIII': 13_783_801,
             'chrIV': 17_493_829, 'chrV': 20_924_180, 'chrX': 17_718_942,
             'chrM': 13_794},
            ['chrI', 'chrII', 'chrIII', 'chrIV', 'chrV', 'chrX'],
        ),
        'wheat': (
            {f'{n}{g}': 700_000_000 for n in range(1, 8) for g in 'ABD'}
            | {'Un': 481_000_000},
            [f'{n}{g}' for n in range(1, 8) for g in 'ABD'],
        ),
        'barley': (
            {f'{n}H': 550_000_000 for n in range(1, 8)},
            [f'{n}H' for n in range(1, 8)],
        ),
        'chicken': (
            {'chr1': 197_608_386, 'chr2': 149_682_049, 'chrZ': 82_529_921,
             'chrW': 6_813_114, 'chrM': 16_775},
            ['chr1', 'chr2', 'chrZ', 'chrW'],
        ),
    }

    def test_plotted_chromosomes_and_order(self):
        for name, (sizes, expected) in self.CASES.items():
            with self.subTest(genome=name):
                self.assertEqual(gr.plot_chromosomes(sizes), expected)

    def test_organelles_are_recorded_but_never_plotted(self):
        for name, (sizes, expected) in self.CASES.items():
            with self.subTest(genome=name):
                plotted = gr.plot_chromosomes(sizes)
                self.assertFalse([c for c in plotted if gr._body(c).upper() in gr.ORGANELLES],
                                 f'{name}: an organelle reached the plot')

    def test_scaffolds_are_excluded_by_name_or_by_length(self):
        # Ensembl names fly scaffolds with bare digits, so only the length test
        # catches them; wheat's Un is 481 Mb, so only the name test catches it.
        self.assertNotIn('211000022278279', gr.plot_chromosomes(self.CASES['drosophila'][0]))
        self.assertNotIn('Un', gr.plot_chromosomes(self.CASES['wheat'][0]))

    def test_x_is_roman_ten_in_yeast_but_the_sex_chromosome_in_worm(self):
        # The sharp edge: chrX is chromosome 10 in yeast and the sex chromosome in
        # C. elegans, and both are real references. Treating yeast's chrX as a sex
        # chromosome would move a sixteenth of that genome out of the deletion counts.
        yeast = gr.plot_chromosomes(self.CASES['yeast'][0])
        worm = gr.plot_chromosomes(self.CASES['c_elegans'][0])
        self.assertIsNone(gr.primary_sex_chromosome(yeast))
        self.assertEqual(gr.primary_sex_chromosome(worm), 'chrX')
        self.assertEqual(yeast.index('chrX'), 9, 'yeast chrX sorts as chromosome 10')
        self.assertEqual(worm[-1], 'chrX', 'worm chrX sorts last, as a sex chromosome')

    def test_all_sex_chromosomes_are_bucketed_not_just_the_primary(self):
        # chrY is hemizygous in a male sample exactly as chrX is, so CN<2 there is
        # dosage, not a deletion. Bucketing only the primary left chrY scored as an
        # autosomal deletion — invisible on mouse, whose chrY sits on the -5 floor,
        # but 8.1% of a male human profile.
        human = self.CASES['human'][0]
        order = gr.plot_chromosomes(human)
        self.assertEqual(gr.sex_chromosomes(order), ['chrX', 'chrY'])

        bird = gr.plot_chromosomes(self.CASES['chicken'][0])
        self.assertEqual(gr.sex_chromosomes(bird), ['chrZ', 'chrW'])

        # Yeast has neither: its chrX is chromosome 10.
        yeast = gr.plot_chromosomes(self.CASES['yeast'][0])
        self.assertEqual(gr.sex_chromosomes(yeast), [])

        # Worm has an X but no Y at all.
        worm = gr.plot_chromosomes(self.CASES['c_elegans'][0])
        self.assertEqual(gr.sex_chromosomes(worm), ['chrX'])

    def test_sex_chromosome_is_z_in_birds(self):
        chicken = gr.plot_chromosomes(self.CASES['chicken'][0])
        self.assertEqual(gr.primary_sex_chromosome(chicken), 'chrZ')

    def test_human_and_mouse_are_unchanged(self):
        human = gr.plot_chromosomes(self.CASES['human'][0])
        self.assertEqual(human, gr.CHROM_ORDER[:-2] + ['chrX', 'chrY'])
        self.assertEqual(gr.primary_sex_chromosome(human), 'chrX')


if __name__ == '__main__':
    unittest.main(verbosity=2)
