#!/usr/bin/env python3
"""
Generate a self-contained MultiQC-style HTML report for a CNATrace run.

Usage:
    python generate_report.py <cn_profile.tsv> [output.html] [--genome mm10|hg38]

The assembly is normally read from run_summary.json (`reference`), which
`cnunify run` writes. Pass --genome only for a profile without its summary.

If cn_bins.tsv exists alongside the profile, bin-level scatter is included.
If run_summary.json exists alongside the profile, metadata is shown.
"""

import sys, os, re, csv, json, math
from html import escape
from pathlib import Path
import plotly.graph_objects as go
import plotly.io as pio

CHROM_ORDER = [
    'chr1','chr2','chr3','chr4','chr5','chr6','chr7','chr8','chr9','chr10',
    'chr11','chr12','chr13','chr14','chr15','chr16','chr17','chr18','chr19',
    'chr20','chr21','chr22','chrX','chrY',
]

CHROM_SIZES = {
    'chr1':248956422,'chr2':242193529,'chr3':198295559,'chr4':190214555,
    'chr5':181538259,'chr6':170805979,'chr7':159345973,'chr8':145138636,
    'chr9':138394717,'chr10':133797422,'chr11':135086622,'chr12':133275309,
    'chr13':114364328,'chr14':107043718,'chr15':101991189,'chr16':90338345,
    'chr17':83257441,'chr18':80373285,'chr19':58617616,'chr20':64444167,
    'chr21':46709983,'chr22':50818468,'chrX':156040895,'chrY':57227415,
}

MOUSE_CHROM_ORDER = [
    'chr1','chr2','chr3','chr4','chr5','chr6','chr7','chr8','chr9','chr10',
    'chr11','chr12','chr13','chr14','chr15','chr16','chr17','chr18','chr19',
    'chrX','chrY',
]

MOUSE_CHROM_SIZES = {
    'chr1':195471971,'chr2':182113224,'chr3':160039680,'chr4':156508116,
    'chr5':151834684,'chr6':149736546,'chr7':145441459,'chr8':129401213,
    'chr9':124595110,'chr10':130694993,'chr11':122082543,'chr12':120129022,
    'chr13':120421639,'chr14':124902244,'chr15':104043685,'chr16':98207768,
    'chr17':94987271,'chr18':90702639,'chr19':61431566,
    'chrX':171031299,'chrY':91744698,
}


HG19_CHROM_SIZES = {
    'chr1':249250621,'chr2':243199373,'chr3':198022430,'chr4':191154276,
    'chr5':180915260,'chr6':171115067,'chr7':159138663,'chr8':146364022,
    'chr9':141213431,'chr10':135534747,'chr11':135006516,'chr12':133851895,
    'chr13':115169878,'chr14':107349540,'chr15':102531392,'chr16':90354753,
    'chr17':81195210,'chr18':78077248,'chr19':59128983,'chr20':63025520,
    'chr21':48129895,'chr22':51304566,'chrX':155270560,'chrY':59373566,
}

MM9_CHROM_SIZES = {
    'chr1':197195432,'chr2':181748087,'chr3':159599783,'chr4':155630120,
    'chr5':152537259,'chr6':149517037,'chr7':152524553,'chr8':131738871,
    'chr9':124076172,'chr10':129993255,'chr11':121843856,'chr12':121257530,
    'chr13':120284312,'chr14':125194864,'chr15':103494974,'chr16':98319150,
    'chr17':95272651,'chr18':90772031,'chr19':61342430,
    'chrX':166650296,'chrY':15902555,
}

# Assemblies we hold lengths for. The *build* is the key, not the species: hg19
# and hg38 differ by up to 2.8 Mb on chr9, and mm9/mm10 chr1 by 1.7 Mb, so
# collapsing either pair loses real coordinates. A name with no table here is
# refused rather than mapped onto the nearest one.
ASSEMBLIES = {
    'hg38': (CHROM_ORDER, CHROM_SIZES),
    'hg19': (CHROM_ORDER, HG19_CHROM_SIZES),
    'mm10': (MOUSE_CHROM_ORDER, MOUSE_CHROM_SIZES),
    'mm9':  (MOUSE_CHROM_ORDER, MM9_CHROM_SIZES),
}

# Names that unambiguously denote one of the builds above. GRCh37 and hg19 share
# chromosome lengths; so do GRCm38 and mm10. Bare "human"/"mouse" are deliberately
# absent — they name a species, not a build, and picking one is the guess this
# whole path exists to avoid.
ASSEMBLY_ALIASES = {
    'hg38': 'hg38', 'grch38': 'hg38',
    'hg19': 'hg19', 'grch37': 'hg19', 'hs37': 'hg19', 'hs37d5': 'hg19', 'b37': 'hg19',
    'mm10': 'mm10', 'grcm38': 'mm10',
    'mm9': 'mm9', 'ncbim37': 'mm9',
}


def warn(msg):
    """Report a problem loudly. A wrong-but-plausible figure is worse than a noisy one."""
    print(f"WARNING: {msg}", file=sys.stderr)


def resolve_genome(summary, cli_genome):
    """Return (chrom_order, chrom_sizes, label, source) — or exit.

    Three sources, in order of authority:

    1. `chrom_lengths` recorded in run_summary.json — the lengths the run's own
       coordinate space was built from (BAM header / cooler chroms). Exact for any
       genome, including ones no table here covers.
    2. A named build (`--genome`, or `reference`/`fasta` in the summary) with a
       table below.
    3. Nothing — stop and say what to pass.

    Deliberately does not guess. Picking the wrong build is not visibly wrong: it
    shifts the genome layout and every CN percentage. hg19 rendered on hg38 lengths
    put CN=2 at 100.24% of the genome on a fully-diploid profile — and reported the
    data as "probably from another species" while the summary said hg19.
    """
    # 1. lengths recorded by the run itself.
    rec = summary.get('chrom_lengths')
    if isinstance(rec, dict) and rec:
        sizes = {c: int(n) for c, n in rec.items() if int(n) > 0}
        order = plot_chromosomes(sizes)
        label = summary.get('reference') or 'recorded lengths'
        return order, sizes, label, 'chromosome lengths recorded by the run'

    # 2. a named build.
    def lookup(name, how):
        key = ASSEMBLY_ALIASES.get(name.strip().lower())
        if key is None:
            sys.exit(
                f"ERROR: no chromosome lengths for assembly '{name}' (from {how}).\n"
                f"  Known builds: {', '.join(sorted(set(ASSEMBLY_ALIASES.values())))}.\n"
                f"  A build is not mapped onto a similar one — hg19 drawn on hg38 lengths\n"
                f"  silently misplaces every coordinate and skews the CN percentages.\n"
                f"  Re-run with a newer cnunify so run_summary.json records the actual\n"
                f"  chromosome lengths, and any assembly will work."
            )
        order, sizes = ASSEMBLIES[key]
        return order, sizes, key, how

    if cli_genome:
        return lookup(cli_genome, f'--genome {cli_genome}')

    ref = f"{summary.get('reference') or ''} {summary.get('fasta') or ''}"
    for token, key in (('mm10', 'mm10'), ('GRCm38', 'mm10'), ('mm9', 'mm9'),
                       ('hg38', 'hg38'), ('GRCh38', 'hg38'),
                       ('hg19', 'hg19'), ('GRCh37', 'hg19'), ('hs37', 'hg19'), ('b37', 'hg19')):
        if token in ref:
            order, sizes = ASSEMBLIES[key]
            return order, sizes, key, 'run_summary reference'

    # 3. nothing to go on.
    how = ('cnunify report --profile <profile.tsv> --genome mm10'
           if os.environ.get('CNUNIFY_VERSION')
           else 'generate_report.py <profile.tsv> [out.html] --genome mm10')
    sys.exit(
        "ERROR: cannot determine the genome for this profile.\n"
        "  The report needs chromosome lengths to lay out the genome and to compute CN\n"
        "  percentages. They are not inferred from chromosome names: rat has chr1-20 and\n"
        "  would read as human, and a wrong assembly yields a plausible-looking but\n"
        "  incorrect figure rather than an obvious error.\n"
        "  Either:\n"
        "    - re-run so run_summary.json records it:  cnunify run --reference mm10 ...\n"
        f"    - or state it here:  {how}\n"
        f"  Known builds: {', '.join(sorted(set(ASSEMBLY_ALIASES.values())))}."
    )


def check_genome_fits(segments, chrom_sizes, label):
    """Warn if the profile does not fit the assembly it was resolved to.

    Coordinates that overrun the table are the reliable signal that the assembly is
    wrong — it is how rat-drawn-as-human and hg19-drawn-as-hg38 announce themselves.
    """
    over, unknown = {}, set()
    for s in segments:
        c = s['chrom'] if s['chrom'].startswith('chr') else 'chr' + s['chrom']
        size = chrom_sizes.get(c) or chrom_sizes.get(_body(c))
        if size is None:
            unknown.add(c)
        elif s['end'] > size:
            over[c] = max(over.get(c, 0), s['end'])
    if over:
        worst = sorted(over.items(), key=lambda kv: -kv[1])[:3]
        detail = ', '.join(
            f"{c} reaches {e/1e6:.1f} Mb > {(chrom_sizes.get(c) or chrom_sizes.get(_body(c)))/1e6:.1f} Mb"
            for c, e in worst)
        warn(f"coordinates do not fit the {label} assembly: {detail}.\n"
             f"         This profile was probably run against a different assembly — "
             f"the genome plot and the CN percentages will be wrong.")
        return False
    # Contigs the assembly has no length for. Scaffolds are expected and excluded on
    # every normal run, so warning about them would cry wolf; a sequence that is
    # plainly a chromosome is the real signal.
    plainly_chrom = sorted(
        c for c in unknown
        if not SCAFFOLD_RE.search(c) and len(_body(c)) <= 4
        and _body(c).upper() not in ORGANELLES
    )
    if plainly_chrom:
        warn(f"{len(plainly_chrom)} sequence(s) are not part of the {label} assembly: "
             f"{', '.join(plainly_chrom[:8])}.\n"
             f"         They are excluded from the plot and the CN summary. If this "
             f"profile is not {label}, pass the right --genome.")
        return False
    return True


# Sequence names that are demonstrably not chromosomes. Deliberately a *small*
# list: it exists to catch the obvious, not to enumerate every convention. The
# length test below does the rest, because scaffold naming has no consistent shape
# across sources — Ensembl names Drosophila scaffolds with bare digits
# (211000022278279, 12 kb), which no name rule would ever catch.
SCAFFOLD_RE = re.compile(
    r'(_random$|^chrUn|^Un$|_alt$|_fix$|_hap\d+$|^HLA-|scaffold|contig|^chrEBV$|Unmapped)',
    re.I,
)

# Recorded, never plotted. Organelles are not meaningful for copy number and their
# tiny lengths distort the genome axis.
ORGANELLES = {'M', 'MT', 'MITO', 'PT', 'PLTD', 'CHLOROPLAST'}

ROMAN = {'I': 1, 'II': 2, 'III': 3, 'IV': 4, 'V': 5, 'VI': 6, 'VII': 7, 'VIII': 8,
         'IX': 9, 'X': 10, 'XI': 11, 'XII': 12, 'XIII': 13, 'XIV': 14, 'XV': 15,
         'XVI': 16}

# Sequences below this share of the largest one are scaffolds, whatever they are
# called. Chosen from a survey of 26 assemblies (UCSC + Ensembl, incl. plants): at
# 0.5% the selection matched the known chromosome count for 21 of them, against 14
# at 0.1% and 20 at 1%. See notes/ISSUE-chromosome-naming.md.
MIN_CHROM_FRACTION = 0.005


def _body(name):
    """Chromosome name without any `chr` prefix — UCSC writes chr1, Ensembl 1."""
    return name[3:] if name.lower().startswith('chr') else name


def plot_chromosomes(sizes, frac=MIN_CHROM_FRACTION):
    """The sequences the genome panel draws, in order.

    Two independent tests, because neither alone is enough:

    - **name**: drops the obvious scaffolds, and wheat's unplaced bin `Un` — which
      is 481 Mb, *larger* than wheat's smallest real chromosome, so no length rule
      would exclude it.
    - **length**: drops arbitrarily-named small contigs. Ensembl's fly scaffolds are
      named with bare digits, so the old numeric-whitelist rule kept 1817 of 1870
      sequences on that reference while still missing 2L/2R/3L/3R.

    The previous rule was `chr` + digits, or X/Y/M. That dropped every chromosome of
    wheat (1A..7D), barley (1H..7H) and yeast (I..XVI), five of six in C. elegans,
    four in Drosophila, and Z/W in birds.
    """
    if not sizes:
        return []
    biggest = max(sizes.values())
    keep = [n for n, length in sizes.items()
            if not SCAFFOLD_RE.search(n)
            and length >= biggest * frac
            and _body(n).upper() not in ORGANELLES]
    return sorted(keep, key=_chrom_sort_key(keep))


def _chrom_sort_key(names):
    """Sort chr1..chrN, then lettered/roman, then sex chromosomes last.

    `X` is the ambiguity: roman numeral 10 in yeast, the sex chromosome in human and
    C. elegans. Both appear in real references. Decided by the company it keeps —
    only an assembly that also has XI..XVI is really counting in roman numerals.
    C. elegans has I..V and X with no XI, so its X is correctly read as the sex
    chromosome; yeast has XI..XVI, so its X is 10.
    """
    upper = {_body(n).upper() for n in names}
    roman_mode = bool(upper & {'XI', 'XII', 'XIII', 'XIV', 'XV', 'XVI'})

    def key(name):
        b = _body(name).upper()
        if roman_mode and b in ROMAN:
            return (0, ROMAN[b], '')
        if not roman_mode and b in ('I', 'II', 'III', 'IV', 'V'):
            return (0, ROMAN[b], '')
        m = re.fullmatch(r'(\d+)([A-Z]*)', b)
        if m:
            # 1A, 1B, 1D, 2A ... keeps wheat's homoeologous groups together.
            return (0, int(m.group(1)), m.group(2))
        if b in ('X', 'Y', 'Z', 'W'):
            return (1, 'XYZW'.index(b), '')
        return (2, 0, b)

    return key


def sex_chromosomes(order):
    """Every sex chromosome present: X and Y, or Z and W.

    All of them are hemizygous in the heterogametic sex, so CN<2 on any of them is
    dosage rather than a somatic deletion. Bucketing only the primary one left chrY
    (and chrW) counted as autosomal deletions. On mouse that is invisible — chrY is
    >95% ampliconic repeat and sits on the -5 floor — but human chrY has mappable
    sequence, and a male sample would have had it scored as a deletion.
    """
    upper = {_body(n).upper() for n in order}
    roman_mode = bool(upper & {'XI', 'XII', 'XIII', 'XIV', 'XV', 'XVI'})
    wanted = {'Z', 'W'} if 'Z' in upper else (set() if roman_mode else {'X', 'Y'})
    return [n for n in order if _body(n).upper() in wanted]


def primary_sex_chromosome(order):
    """The hemizygous sex chromosome, if this assembly has one we recognise.

    X in XY systems, Z in ZW systems (birds). Returns None when there is none to
    speak of — yeast's chrX is chromosome 10, and bucketing it as a sex chromosome
    would silently move a sixteenth of that genome out of the deletion counts.
    """
    upper = {_body(n).upper() for n in order}
    roman_mode = bool(upper & {'XI', 'XII', 'XIII', 'XIV', 'XV', 'XVI'})
    for name in order:
        b = _body(name).upper()
        if b == 'X' and not roman_mode:
            return name
    for name in order:
        if _body(name).upper() == 'Z':
            return name
    return None


def load_tsv(path, fields, optional=()):
    """Read a TSV into dicts, skipping rows that lack a *required* field.

    `optional` names columns added in later versions: they default to '' when the
    file predates them, rather than discarding the row. Without this, asking for the
    v0.7.3 `status` column would silently drop every row of every older profile —
    the report would render empty with no error.
    """
    rows = []
    with open(path, newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            try:
                rec = {k: conv(row[k]) for k, conv in fields.items()}
            except (KeyError, ValueError):
                continue
            for k in optional:
                rec[k] = row.get(k) or ''
            rows.append(rec)
    return rows


def fmt_bp(bp):
    if bp >= 1e6:
        return f"{bp/1e6:.1f} Mb"
    if bp >= 1e3:
        return f"{bp/1e3:.0f} kb"
    return f"{bp} bp"


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(1)

    # `--genome X` may appear anywhere; everything else is positional. The
    # pipeline normally supplies the assembly via run_summary.json, so this flag
    # is only needed for a profile that arrived without its summary.
    argv, cli_genome, model_path = [], os.environ.get('CNUNIFY_GENOME') or None, None
    plotlyjs_mode = os.environ.get('CNUNIFY_PLOTLYJS') or 'embed'
    it = iter(sys.argv[1:])
    for a in it:
        if a == '--model':
            model_path = next(it, None)
        elif a.startswith('--model='):
            model_path = a.split('=', 1)[1]
        elif a == '--plotlyjs':
            plotlyjs_mode = next(it, None) or ''
        elif a.startswith('--plotlyjs='):
            plotlyjs_mode = a.split('=', 1)[1]
        elif a == '--genome':
            cli_genome = next(it, None)
            if cli_genome is None:
                sys.exit("ERROR: --genome needs a value (mm10, mm9, hg38 or hg19).")
        elif a.startswith('--genome='):
            cli_genome = a.split('=', 1)[1]
        else:
            argv.append(a)
    if not argv:
        print(__doc__)
        sys.exit(1)

    # embed (default): one self-contained ~15 MB file, works offline forever and
    # survives being emailed on its own — the documented promise, so it stays the
    # default. directory: plotly.min.js written once beside the reports, which
    # take ~200 KB each; the win only appears from the second report in a folder,
    # and moving a report away from that file breaks it. cdn: smallest, but blank
    # plots on an offline cluster.
    if plotlyjs_mode not in ('embed', 'directory', 'cdn'):
        sys.exit(f"ERROR: --plotlyjs must be embed, directory or cdn (got '{plotlyjs_mode}').")
    plotlyjs = {'embed': True, 'directory': 'directory', 'cdn': 'cdn'}[plotlyjs_mode]

    profile_path = Path(argv[0]).resolve()
    if len(argv) > 1:
        output_path = Path(argv[1]).resolve()
    else:
        stem = profile_path.name.replace('.cn_profile.tsv', '').replace('.tsv', '')
        output_path = profile_path.parent / f"{stem}.report.html"

    segments = load_tsv(profile_path, {
        'chrom': str, 'start': int, 'end': int,
        'log2_ratio': float, 'cn_state': int,
    }, optional=('status',))

    # Named from the profile stem, so the bins that belong to *this* profile are the
    # ones drawn. A run whose bins were named after something else leaves this
    # missing, which is what the v0.7.1 rename fixed.
    bins_path = profile_path.parent / profile_path.name.replace('.cn_profile.tsv', '.cn_bins.tsv')
    bins = []
    if bins_path.exists():
        bins = load_tsv(bins_path, {
            'chrom': str, 'start': int, 'end': int, 'log2_ratio': float,
        }, optional=('status',))

    summary = {}
    # `<stem>.run_summary.json` belongs to *this* profile. The bare name is what
    # runs before v0.7.1 wrote, and is shared by every sample in the directory — so
    # it is the fallback, not the first choice: preferring it would hand this
    # profile another sample's metadata and chromosome lengths.
    _stem = profile_path.name
    for _suf in ('.cn_profile.tsv', '.tsv'):
        if _stem.endswith(_suf):
            _stem = _stem[:-len(_suf)]
            break
    summary_path = profile_path.parent / f'{_stem}.run_summary.json'
    if not summary_path.exists():
        summary_path = profile_path.parent / 'run_summary.json' 
    if summary_path.exists():
        try:
            summary = json.loads(summary_path.read_text())
        except Exception as exc:
            # Do not swallow this. Without the summary the report loses its
            # metadata, its run command, and — before detect_species below — used
            # to silently fall back to human chromosome sizes.
            warn(f"could not parse {summary_path}: {exc}\n"
                 f"         Metadata and the run command will be missing.")

    sample_name = summary.get('sample_id') or profile_path.stem.replace('.cn_profile', '')

    # The resolved view, computed once by `cnunify report` and handed over. Deriving
    # it here too is what let three v0.7.1 fixes land on one engine and not the other,
    # so the model wins whenever it is supplied; the local path below is the fallback
    # for running this script standalone.
    model = None
    if model_path:
        try:
            model = json.loads(Path(model_path).read_text())
        except Exception as exc:
            warn(f'could not read the render model {model_path}: {exc}\n'
                 f'         Falling back to resolving the genome here.')
    if model:
        chrom_order = [c['name'] for c in model['chromosomes']]
        chrom_sizes = {c['name']: c['length'] for c in model['chromosomes']}
        assembly = model['assembly']
        species_src = model['assembly_source']
        if model.get('assembly_mismatch'):
            species_src += ' [ASSEMBLY MISMATCH]'
        for w in model.get('warnings', ()):
            warn(w)
    else:
        chrom_order, chrom_sizes, assembly, species_src = resolve_genome(summary, cli_genome)
    # Only used for the chrY footnote wording, which differs between species.
    is_mouse = assembly.startswith('mm') or assembly.lower().startswith('grcm')
    if not model and not check_genome_fits(segments, chrom_sizes, assembly):
        species_src += ' [ASSEMBLY MISMATCH]'
    # X in XY systems, Z in ZW (birds), None where there is no hemizygous sex
    # chromosome to speak of. This used to be the literal 'chrX', which on a yeast
    # genome reclassified chromosome 10 — a sixteenth of the genome — as a sex
    # chromosome, and on a bird genome missed chrZ entirely.
    if model:
        sex_chrom = model.get('primary_sex_chromosome')
        sex_ordered = list(model.get('sex_chromosomes', ()))
    else:
        sex_chrom = primary_sex_chromosome(chrom_order)
        sex_ordered = sex_chromosomes(chrom_order)
    sex_chroms = set(sex_ordered)
    _all_len = sum(summary.get('chrom_lengths', {}).values()) or 0
    _drawn_len = sum(chrom_sizes.get(c, 0) for c in chrom_order)
    excluded_pct = (1 - _drawn_len / _all_len) * 100 if _all_len else 0.0

    dels  = sum(1 for s in segments if s['cn_state'] < 2)
    gains = sum(1 for s in segments if s['cn_state'] > 2)
    amps  = sum(1 for s in segments if s['cn_state'] >= 5)

    # length-weighted CN distribution
    # — standard chromosomes only (no GL/JH contigs), same set as the genome plot
    # — exclude log2 < -3.5 (mappability floor / assembly gaps)
    # — split chrX CN<2 into its own bucket (sex-chr hemizygosity, not somatic deletion)
    _std_chroms = set(chrom_order)
    # buckets: 0=auto hom-del, 1=auto del, 2=chrX del, 3=normal, 4=gain, 5=amp
    _bp = {0: 0, 1: 0, 2: 0, 3: 0, 4: 0, 5: 0, 7: 0}
    _primary_bp = 0   # the X (or Z) alone — the note's 'spans N% of chrX' needs it
    for s in segments:
        c = s['chrom'] if s['chrom'].startswith('chr') else 'chr' + s['chrom']
        if c not in _std_chroms:
            continue
        length = s['end'] - s['start']
        # Declared masking is its own bucket. Checked before the sentinel test,
        # because a masked row carries log2 -5 by design.
        if s.get('status') == 'masked':
            _bp[7] += length
            continue
        if s['log2_ratio'] < -3.5:
            continue          # nocov rows and the -5 floor: uncalled, by subtraction
        cn = s['cn_state']
        if c in sex_chroms and cn < 2:
            _bp[2] += length
            if c == sex_chrom:
                _primary_bp += length
        elif cn == 0:   _bp[0] += length
        elif cn == 1:   _bp[1] += length
        elif cn == 2:   _bp[3] += length
        elif cn <= 4:   _bp[4] += length
        else:           _bp[5] += length

    _ref_total_bp = sum(chrom_sizes.get(c, 0) for c in chrom_order)
    _callable_bp  = sum(_bp.values())
    _uncalled_bp  = max(0, _ref_total_bp - _callable_bp)
    _ref_base     = _ref_total_bp or 1
    if model and model.get('cn_pct'):
        # One implementation: the buckets were computed in render_model, from the
        # same segments, and are handed over rather than recomputed here.
        cn_dist = {i: v for i, v in enumerate(model['cn_pct'])}
    else:
        cn_dist = {k: v / _ref_base * 100 for k, v in _bp.items()}
        cn_dist[6] = _uncalled_bp / _ref_base * 100

    chrx_loss_pct = cn_dist.get(2, 0)
    # What fraction of chrX *itself* is below CN 2. This is what separates the two
    # explanations: a single X copy is a property of the whole chromosome, whereas
    # a focal CN<2 stretch on chrX is a deletion like any other and must not be
    # explained away as hemizygosity.
    _chrx_len = chrom_sizes.get(sex_chrom, 0) if sex_chrom else 0
    chrx_frac = (_primary_bp / _chrx_len * 100) if _chrx_len else 0.0

    html = build_html(
        sample_name=sample_name,
        segments=segments,
        bins=bins,
        dels=dels, gains=gains, amps=amps,
        cn_dist=cn_dist,
        chrx_loss_pct=chrx_loss_pct,
        chrx_frac=chrx_frac,
        sex_chrom=sex_chrom,
        sex_chroms_ordered=sex_ordered,
        excluded_pct=excluded_pct,
        is_mouse=is_mouse,
        species_src=species_src,
        assembly=assembly,
        summary=summary,
        chrom_order=chrom_order,
        chrom_sizes=chrom_sizes,
        plotlyjs=plotlyjs,
        bins_path=bins_path,
    )
    if plotlyjs == 'directory':
        # plotly emits <script src="plotly.min.js"> but does not write it, so a
        # report rendered this way is blank until the file is beside it.
        try:
            from plotly.offline import get_plotlyjs
            side = output_path.parent / 'plotly.min.js'
            js = get_plotlyjs()
            if not side.exists() or side.read_text(encoding='utf-8') != js:
                side.write_text(js, encoding='utf-8')
        except Exception as exc:
            warn(f"could not write {output_path.parent / 'plotly.min.js'}: {exc}\n"
                 f"         The report will not render until that file is present. "
                 f"Re-run without --plotlyjs directory for a self-contained file.")

    output_path.write_text(html, encoding='utf-8')
    print(f"Report → {output_path}")


# Copy-number levels as drawn in the genome figure. Shared with the CNATrace website
# (site/src/lib/genome.ts: CN_COLORS, CN_LEVELS, cnColor), which mirrors this figure —
# change both together. ColorBrewer RdBu, one colour per level, so depth reads as
# darkness on both sides of diploid.
#
# The log2 ranges are cnunify's call thresholds (src/call.rs, log2_to_cn). `call` stops
# at state 5 ("5+"), so the >= 8 copies level is decided from the segment's log2.
GENOME_LEVELS = [
    # key, legend label,  log2 range,          segment colour
    (0, 'CN 0',        '< −1.10',         '#2166ac'),
    (1, 'CN 1',        '−1.10 to −0.40',  '#92c5de'),
    # #f7f7f7 is the heatmap's diploid colour and vanishes as a line on white.
    (2, 'CN 2',        '−0.40 to 0.30',   '#9ca3af'),
    (3, 'CN 3',        '0.30 to 0.85',    '#fddbc7'),
    (4, 'CN 4',        '0.85 to 1.30',    '#f4a582'),
    (5, 'CN 5–7',      '1.30 to 2.00',    '#d6604d'),
    (8, '≥ 8 copies',  '≥ 2.00',          '#b2182b'),
]
# Bins stay one neutral grey. Colouring them by their segment's level was tried and
# dropped: on an over-segmented profile every noise segment paints its own bins, so
# the evidence layer turns into confetti and the profile reads as noisier than it is.
# The bins are there to show the spread the call was made from, not to repeat it.
BIN_COLOUR = 'rgba(156,163,175,0.45)'
# A bin beyond the range the segments set is drawn as a marker on the edge, not
# allowed to stretch the axis: on every profile checked, a single stray bin set the
# top (bicro-CD16: one bin at +5.0 on chr2 put the top at 5.5 where the segments need
# 3.3, halving the +/-1 band). Its hover still gives the true value.
OFFSCALE_COLOUR = 'rgba(107,114,128,0.85)'
# Segments shorter than this are drawn thin and translucent, so the confident calls
# carry the eye. Display only: nothing is merged or removed, and the hover still
# reports the segment. On bicro-CD16 403 of 992 segments are under 1 Mb.
SHORT_SEG_BP = 1_000_000
# The call thresholds the legend ranges are written from. No guide lines are drawn
# at them: with every segment already in its level colour they only repeat it.
GENOME_THRESHOLDS = (-1.10, -0.40, 0.30, 0.85, 1.30, 2.00)
AMP_HIGH_LOG2 = 2.00
# Masked / uncovered spans are not evidence: a band, no points, no segment.
# Masked spans are left empty and marked once, in a thin grey track above the data --
# as on the CNATrace website heatmaps, where the mask is one panel for every run and a
# single line of grey blocks says "no evidence here". No-coverage spans are also left
# empty, white like any uncalled stretch, but are not in the track: they can be a
# genuine homozygous deletion (K562 CDKN2A), not a region declared out of bounds.
MASK_TRACK_COLOUR = '#9ca3af'
# Right-hand axis: copies on a diploid baseline, at log2(c / 2).
COPY_TICKS = ((1, -1.0), (2, 0.0), (3, math.log2(1.5)), (4, 1.0), (8, 2.0))


def genome_level(cn_state, log2):
    """The drawn level of a called segment — website's cnColor(state, log2)."""
    if cn_state >= 5 and log2 >= AMP_HIGH_LOG2:
        return 8
    return max(0, min(5, cn_state))


def build_genome_plot(segments, bins, chrom_order, chrom_sizes, plotlyjs=True):
    """Return a self-contained Plotly HTML div for the genome-wide CN profile."""
    return pio.to_html(
        genome_figure(segments, bins, chrom_order, chrom_sizes),
        include_plotlyjs=plotlyjs,
        full_html=False,
        config={
            'responsive': True,
            'displaylogo': False,
            'toImageButtonOptions': {'format': 'png', 'scale': 3, 'filename': 'cn_profile'},
            'modeBarButtonsToRemove': ['select2d', 'lasso2d'],
        },
        div_id='genome-plotly',
    )


def genome_figure(segments, bins, chrom_order, chrom_sizes):
    """The genome-wide CN figure, as a Plotly figure.

    Segments are the call, drawn as bars in their level colour; bins are the evidence
    behind it, small and in one neutral grey, so the spread of the data is visible
    without competing with the call. The y-range follows the data and is never
    clipped: a high-level amplicon has to stay at its real height.
    """
    import bisect
    from collections import defaultdict

    def norm(c):
        return c if c.startswith('chr') else 'chr' + c

    seg_chroms = {norm(s['chrom']) for s in segments}
    used_chroms = [c for c in chrom_order if c in seg_chroms]

    offsets = {}
    cumlen = 0
    for c in used_chroms:
        offsets[c] = cumlen
        cumlen += chrom_sizes.get(c, 0)

    # A row is evidence only when it was called. Masked and no-coverage rows carry the
    # -5 sentinel by design; drawing them as segments put a CN 0 line at the floor.
    called = [s for s in segments if s.get('status', 'called') in ('', 'called')]
    excluded = [s for s in segments if s.get('status', 'called') not in ('', 'called')]

    def is_evidence(b):
        st = b.get('status', '')
        return b['log2_ratio'] > -5.0 and st in ('', 'ok')


    # Spans that were not evidence. A bin inside one is not drawn even if it carries a
    # value: masking a stored result with `segment --blacklist` leaves the retained
    # cn_bins.tsv untouched, so its bins still hold real log2 ratios there.
    excl_index = defaultdict(list)
    for s in excluded:
        excl_index[norm(s['chrom'])].append((s['start'], s['end']))
    for c in excl_index:
        excl_index[c].sort()
    excl_starts = {c: [t[0] for t in v] for c, v in excl_index.items()}

    def in_excluded(c, mid):
        starts = excl_starts.get(c)
        if not starts:
            return False
        i = bisect.bisect_right(starts, mid) - 1
        return i >= 0 and excl_index[c][i][0] <= mid < excl_index[c][i][1]

    # The calls set the range: every called segment, amplicons included, is drawn at
    # its real height. Only drawn chromosomes count -- chrM is recorded but never
    # plotted, and at hundreds of copies it sits on the +5 clamp. Bins beyond the range
    # become edge markers rather than stretching it. The range only widens to keep the
    # call thresholds and the 1- and 8-copy ticks on screen.
    seg_log2 = [s['log2_ratio'] for s in called
                if norm(s['chrom']) in offsets and s['log2_ratio'] > -5.0]
    seg_max = max(seg_log2) if seg_log2 else 0.0
    y_max = max(2.3, seg_max + 0.5)
    # The bottom follows the data. Applying the edge-marker rule there too was tried:
    # it turned ordinary depth dropouts into a row of triangles along the floor, and
    # gained almost no height, since dropouts sit only a little below CN 0 calls.
    low = [b['log2_ratio'] for b in (bins or [])
           if norm(b['chrom']) in offsets and is_evidence(b)
           and not in_excluded(norm(b['chrom']), (b['start'] + b['end']) // 2)]
    low_min = min(low + seg_log2) if (low or seg_log2) else -2.0
    y_min = max(-5.0, min(-1.3, low_min - 0.3))
    edge = 0.03 * (y_max - y_min)

    traces = []

    # Bins first, so the segment bars are drawn over their evidence.
    bx, by, bt = [], [], []
    ox, oy, osym, ot = [], [], [], []
    for b in (bins or []):
        c = norm(b['chrom'])
        if c not in offsets or not is_evidence(b):
            continue
        mid_bp = (b['start'] + b['end']) // 2
        if in_excluded(c, mid_bp):
            continue
        v = b['log2_ratio']
        txt = f"{c}:{b['start']:,}–{b['end']:,}<br>log2={v:.3f}"
        if v > y_max - edge:
            ox.append(offsets[c] + mid_bp); oy.append(y_max - edge)
            osym.append('triangle-up'); ot.append(txt + '<br>(off scale)')
        else:
            bx.append(offsets[c] + mid_bp); by.append(v); bt.append(txt)
    if bx:
        traces.append(go.Scattergl(
            x=bx, y=by, mode='markers',
            marker=dict(size=2, color=BIN_COLOUR, line=dict(width=0)),
            hovertemplate='%{text}<extra>Bin</extra>', text=bt,
            name='Bins', legendgroup='bins', showlegend=True,
        ))
    if ox:
        traces.append(go.Scatter(
            x=ox, y=oy, mode='markers',
            marker=dict(size=6, symbol=osym, color=OFFSCALE_COLOUR, line=dict(width=0)),
            hovertemplate='%{text}<extra>Bin</extra>', text=ot,
            name='Bins off scale', legendgroup='bins', showlegend=False,
        ))

    # Only drawn chromosomes: chrM is recorded but never plotted, and its +5 segment
    # would otherwise put a ">= 8 copies" entry in the legend with nothing behind it.
    segs_by_level = defaultdict(list)
    for s in called:
        if norm(s['chrom']) in offsets:
            segs_by_level[genome_level(s['cn_state'], s['log2_ratio'])].append(s)

    for key, label, rng, seg_col in GENOME_LEVELS:
        rng_txt = f'  ({rng})'
        group = segs_by_level.get(key)
        if not group:
            continue
        # The legend entry is its own trace, so it is drawn full weight even for a
        # level whose segments are all short.
        traces.append(go.Scattergl(
            x=[None], y=[None], mode='lines', line=dict(color=seg_col, width=8),
            name=label + rng_txt, legendgroup=f'cn{key}', showlegend=True,
            hoverinfo='skip',
        ))
        for is_short in (False, True):
            sx, sy, stext = [], [], []
            for s in group:
                c = norm(s['chrom'])
                if c not in offsets:
                    continue
                if (s['end'] - s['start'] < SHORT_SEG_BP) != is_short:
                    continue
                x0 = offsets[c] + s['start']
                x1 = offsets[c] + s['end']
                lbl = f"{c}:{s['start']:,}–{s['end']:,}<br>CN={s['cn_state']}<br>log2={s['log2_ratio']:.3f}"
                sx += [x0, x1, None]
                sy += [s['log2_ratio'], s['log2_ratio'], None]
                stext += [lbl, lbl, None]
            if not sx:
                continue
            traces.append(go.Scattergl(
                x=sx, y=sy, mode='lines',
                line=dict(color=seg_col, width=3 if is_short else 8),
                opacity=0.5 if is_short else 1.0,
                hovertemplate='%{text}<extra>' + label + '</extra>', text=stext,
                name=label + rng_txt, legendgroup=f'cn{key}',
                connectgaps=False, showlegend=False,
            ))

    shapes = []
    tickvals, ticktext_list = [], []
    for i, c in enumerate(used_chroms):
        x0 = offsets[c]
        x1 = x0 + chrom_sizes.get(c, 0)
        if i % 2 == 1:
            shapes.append(dict(
                type='rect', x0=x0, x1=x1, y0=y_min, y1=y_max,
                fillcolor='rgba(0,0,0,0.04)', line=dict(width=0), layer='below',
            ))
        tickvals.append((x0 + x1) // 2)
        ticktext_list.append(c.replace('chr', ''))

    # Masked and no-coverage spans are left empty. Each gets an invisible area so that
    # hovering the empty stretch names it; masked spans are also marked in the track.
    def rects(rows, y0, y1):
        xs, ys = [], []
        for r in rows:
            c = norm(r['chrom'])
            if c not in offsets:
                continue
            a, b = offsets[c] + r['start'], offsets[c] + r['end']
            xs += [a, b, b, a, a, None]
            ys += [y0, y0, y1, y1, y0, None]
        return xs, ys

    masked = [r for r in excluded if r.get('status') == 'masked']
    nocov = [r for r in excluded if r.get('status') != 'masked']
    y_top = y_max
    annotations = []
    if masked:
        span = y_max - y_min
        track0 = y_max + 0.02 * span
        y_top = track0 + 0.045 * span
        tx, ty = rects(masked, track0, y_top)
        traces.append(go.Scatter(
            x=tx, y=ty, mode='lines', fill='toself', fillcolor=MASK_TRACK_COLOUR,
            line=dict(width=0), hoveron='fills', hoverinfo='name',
            name='masked', legendgroup='masked', showlegend=False,
        ))
        # Labelled beside the track, like a row header, not in the legend among the
        # copy-number colours: it is a statement about the panel, not a level.
        annotations.append(dict(
            text='masked', xref='paper', x=0, xanchor='right', xshift=-6,
            yref='y', y=(track0 + y_top) / 2, yanchor='middle',
            showarrow=False, font=dict(size=10, color='#6b7280'),
        ))
        hx, hy = rects(masked, y_min, y_max)
        traces.append(go.Scatter(
            x=hx, y=hy, mode='lines', fill='toself', fillcolor='rgba(0,0,0,0)',
            line=dict(width=0), hoveron='fills', hoverinfo='name',
            name='masked', legendgroup='masked', showlegend=False,
        ))
    if nocov:
        hx, hy = rects(nocov, y_min, y_max)
        traces.append(go.Scatter(
            x=hx, y=hy, mode='lines', fill='toself', fillcolor='rgba(0,0,0,0)',
            line=dict(width=0), hoveron='fills', hoverinfo='name',
            name='no coverage', legendgroup='nocov', showlegend=False,
        ))

    shapes.append(dict(
        type='line', x0=0, x1=cumlen, y0=0, y1=0,
        line=dict(color='#9ca3af', width=1, dash='dot'), layer='below',
    ))

    # An overlaying axis is only drawn when a trace is attached to it.
    traces.append(go.Scatter(
        x=[0], y=[0], yaxis='y2', mode='markers',
        marker=dict(opacity=0), hoverinfo='skip', showlegend=False,
    ))

    fig = go.Figure(data=traces)
    fig.update_layout(
        height=380,
        xaxis=dict(
            tickmode='array', tickvals=tickvals, ticktext=ticktext_list,
            showgrid=False, zeroline=False, title=None,
            range=[0, cumlen], tickfont=dict(size=10),
        ),
        yaxis=dict(
            title='log₂ ratio', zeroline=False,
            gridcolor='#f0f0f0', range=[y_min, y_top],
            tickfont=dict(size=11),
        ),
        yaxis2=dict(
            title='copies (diploid baseline)', overlaying='y', side='right',
            matches='y', range=[y_min, y_top], showgrid=False, zeroline=False,
            tickmode='array',
            tickvals=[v for _, v in COPY_TICKS],
            ticktext=[str(c) for c, _ in COPY_TICKS],
            tickfont=dict(size=11),
        ),
        shapes=shapes,
        annotations=annotations,
        hovermode='closest',
        legend=dict(
            orientation='h',
            yanchor='bottom', y=1.01,
            xanchor='right', x=1,
            font=dict(size=11),
        ),
        margin=dict(l=60, r=70, t=20, b=60),
        plot_bgcolor='white',
        paper_bgcolor='white',
    )
    return fig


def build_html(sample_name, segments, bins, dels, gains, amps, cn_dist,
               chrx_loss_pct, chrx_frac, is_mouse, summary, chrom_order, chrom_sizes,
               species_src='', plotlyjs=True, assembly='', sex_chrom=None,
               sex_chroms_ordered=(), bins_path=None,
               excluded_pct=0.0):

    genome_plot_html = build_genome_plot(segments, bins, chrom_order, chrom_sizes, plotlyjs)
    n_seg      = len(segments)
    n_bins     = len(bins)
    bin_size   = summary.get('bin_size', '')
    assay      = summary.get('assay', '')
    method     = summary.get('method_used') or summary.get('method', '')
    reference  = summary.get('reference') or ''
    gc_r2      = summary.get('gc_bias_r2', '')
    gc_skip    = summary.get('gc_skipped_due_to_weak_bias', None)
    runtime    = summary.get('runtime_total_s', '')

    # CN distribution bar
    # buckets: 0=hom-del, 1=del, 2=sex-chr, 3=normal, 4=gain, 5=amp, 6=uncalled,
    #          7=masked (blacklisted). Masked is deliberately neither a deletion nor
    #          uncalled: "we declined to look" is a different statement from "nothing
    #          was there", and conflating them is what produced the recurrent
    #          pericentromeric CN 0/1 calls that the v0.7.3 mask removes.
    _bar_defs = [
        (0, '#1d4ed8', 'Hom. deletion, autosomal (CN=0)'),
        (1, '#93c5fd', 'Deletion, autosomal (CN=1)'),
        (2, '#a78bfa', (', '.join(sex_chroms_ordered) + ' at CN<2') if sex_chroms_ordered else 'sex chromosome at CN<2'),
        (3, '#9ca3af', 'Normal (CN=2)'),
        (4, '#f87171', 'Gain (CN=3–4)'),
        (5, '#b91c1c', 'Amplification (CN≥5)'),
        (6, '#e5e7eb', 'Uncalled / unmappable'),
        (7, '#6b7280', 'Masked (blacklisted, not evidence)'),
    ]
    _segs_html = ''
    _leg_html  = ''
    for _bucket, _col, _lbl in _bar_defs:
        _pct = cn_dist.get(_bucket, 0)
        if _pct < 0.05:
            continue
        _label_str = f'{_pct:.1f}%' if _pct > 3 else ''
        _txt_color = '#6b7280' if _bucket == 6 else '#fff'
        _segs_html += (f'<div class="cn-seg" style="width:{_pct:.3f}%;background:{_col};color:{_txt_color}" '
                       f'title="{_lbl}: {_pct:.2f}%">{_label_str}</div>')
        _leg_html  += (f'<div class="cn-li"><div class="cn-swatch" style="background:{_col}"></div>'
                       f'{_lbl} — {_pct:.1f}%</div>')

    # sex chromosome / chrY footnotes
    _notes = []
    if sex_chrom and chrx_loss_pct > 5:
        # Do not assert a cause. A single X (male-derived, or X loss in a female
        # line) and a real deletion look identical in copy number alone; the
        # distinguishing evidence is extent, so report that and let the reader
        # decide. Whole-chromosome is consistent with hemizygosity; anything
        # focal is not explained by it.
        if chrx_frac >= 80:
            _shape = (f'It spans {chrx_frac:.0f}% of {sex_chrom}, i.e. essentially the whole '
                      f'chromosome — the pattern expected from a single X copy '
                      f'(male-derived cells, or loss of one X in a female-derived line) '
                      f'rather than a somatic deletion.')
        elif chrx_frac >= 20:
            _shape = (f'It covers {chrx_frac:.0f}% of {sex_chrom}, so it is <b>not</b> explained by '
                      f'a single X copy alone — part of chrX is at a different copy number. '
                      f'Worth inspecting directly.')
        else:
            _shape = (f'It covers only {chrx_frac:.0f}% of {sex_chrom}, which is focal: this looks like '
                      f'a deletion, not sex-chromosome dosage.')
        _notes.append(
            f'<b>{sex_chrom} (purple)</b>: {chrx_loss_pct:.1f}% of the reference is {sex_chrom} called below '
            f'CN 2. {_shape} Sex is not inferred from the data, and these bins are '
            f'counted separately from autosomal deletions.'
        )
    _chry_label = f'{assembly} chrY' if assembly else 'chrY'
    _chry_reason = (
        'Mouse chrY is >95% ampliconic repeats and heterochromatin '
        '(Ssty/Sly/Rbmy gene families) — no unique alignments possible, '
        'so all bins hit the log₂ = −5 floor and are excluded from this plot.'
        if is_mouse else
        'Human chrY has a large non-recombining region with many repetitive '
        'sequences; most bins are unmappable and excluded from this plot.'
    )
    if assembly in ('mm10', 'mm9', 'hg38', 'hg19'):
        _notes.append(f'<b>{_chry_label}</b>: {_chry_reason}')
    # How much of the assembly is outside the CN denominator. Scaffolds are always
    # excluded and that is fine, but on some genomes real sequence is excluded too
    # (bird microchromosomes fall under the size cut), and that should be visible
    # rather than silently shrinking the percentages.
    # A report without the bin layer looks complete — the segment line is still
    # there — so say it plainly. Bin-level scatter is how you judge whether a segment
    # sits on tight data or noise, and whether a boundary is real.
    if not bins:
        _missing = bins_path.name if bins_path is not None else '<sample>.cn_bins.tsv'
        _notes.append(
            f'<b>Bin-level detail not shown</b>: <code>{escape(_missing)}</code> was not found '
            f'beside this profile, so the plot shows segment calls only and the scatter they '
            f'were derived from is absent. Re-run without <code>--no-output-bins</code> to '
            f'include it (per-bin output is on by default from v0.7.1).'
        )
    if excluded_pct >= 2.0:
        _notes.append(
            f'<b>Coverage</b>: {excluded_pct:.1f}% of the assembly is not drawn here and '
            f'is excluded from the percentages above — scaffolds, organelles, and any '
            f'sequence under {MIN_CHROM_FRACTION:.1%} of the largest chromosome.'
        )
    _footnote_html = ''.join(
        f'<div class="cn-note">ⓘ {n}</div>' for n in _notes
    )

    dist_html = f'''<div class="card">
    <div class="card-title" style="margin-bottom:8px">Genome coverage by CN state — % of total reference (chr1–chrY, no assembly contigs)</div>
    <div class="cn-bar-wrap">
      <div class="cn-bar">{_segs_html}</div>
    </div>
    <div class="cn-legend">{_leg_html}</div>
    {_footnote_html}
  </div>'''

    meta_rows = ''
    cmd_html  = ''
    if summary:
        def row(label, val):
            return f'<tr><td class="ml">{label}</td><td class="mv">{val}</td></tr>'
        if assay:      meta_rows += row('Assay', assay)
        if reference:  meta_rows += row('Reference', reference)
        if bin_size:   meta_rows += row('Bin size', fmt_bp(bin_size))
        if method:
            gc_note = ''
            if gc_skip is True:
                gc_note = f' <span class="badge">GC skipped (r²={float(gc_r2):.4f} &lt; 0.3)</span>'
            elif gc_r2 != '':
                gc_note = f' <span class="badge">r²={float(gc_r2):.4f}</span>'
            meta_rows += row('GC correction', method + gc_note)
        if runtime:    meta_rows += row('Runtime', f'{float(runtime):.1f} s')
        # Which mask, if any. "Masked" only means something next to the panel that
        # defined it: two profiles masked with differently-derived panels look
        # identical but make different claims. The md5 identifies the panel, so a
        # reader can check which one they have instead of trusting a filename.
        mask_file = summary.get('mask_file') or ''
        if mask_file:
            bits = escape(mask_file)
            mask_md5 = summary.get('mask_md5') or ''
            if mask_md5:
                bits += f' <span class="badge">{escape(mask_md5[:8])}</span>'
            mask_frac = summary.get('masked_frac')
            if mask_frac:
                bits += f' — {float(mask_frac) * 100:.2f}% of bins'
            meta_rows += row('Mask', bits)
        meta_rows += row('Segments', f'{n_seg:,}')
        if n_bins:     meta_rows += row('Bins', f'{n_bins:,}')
        # Which build produced the *run* — not the one drawing this page. The two
        # can differ (re-rendering an old profile), and the run version is what
        # explains the numbers: behaviour has changed under identical arguments
        # (assay-specific CBS in v0.6.5, `hmm` dropped from --gc-method in v0.6.8).
        run_ver = summary.get('cnunify_version') or ''
        rpt_ver = os.environ.get('CNUNIFY_VERSION') or ''
        if run_ver and rpt_ver and run_ver != rpt_ver:
            meta_rows += row('cnunify version',
                             f'{escape(run_ver)} <span class="badge">run</span>'
                             f' · {escape(rpt_ver)} <span class="badge">rendered this report</span>')
        elif run_ver or rpt_ver:
            label = 'run' if run_ver else 'rendered this report'
            meta_rows += row('cnunify version',
                             f'{escape(run_ver or rpt_ver)} <span class="badge">{label}</span>')
        else:
            # Pre-v0.6.9 summaries carry no version. Say so rather than showing
            # the renderer's version as if it were the run's.
            meta_rows += row('cnunify version',
                             'unknown <span class="badge">summary predates version recording</span>')
        # The exact invocation, so the run can be repeated without re-deriving
        # every default from the parsed fields above.
        cmdline = summary.get('command_line') or ''
        if cmdline:
            meta_rows += row('Run command',
                             f'<code style="word-break:break-all">{escape(cmdline)}</code>')
    # Outside the `if summary:` block: the genome layout is chosen even when there
    # is no summary, and that choice is exactly what used to go wrong silently.
    if species_src:
        # Name the assembly actually used. This used to print a hardcoded
        # 'hg38'/'mm10' from a boolean, so an hg19 run was reported as hg38 —
        # attributing a substitution the tool made to the user's own summary.
        # The species prefix appears only for builds we actually recognise: with
        # recorded lengths the assembly can be anything, and guessing the species
        # from a name is the same mistake one level down.
        _species = {'mm10': 'mouse', 'mm9': 'mouse',
                    'hg38': 'human', 'hg19': 'human'}.get(assembly)
        _sp = f'{_species} ({escape(assembly)})' if _species else escape(assembly)
        _badge = f' <span class="badge">{escape(species_src)}</span>'
        meta_rows += (f'<tr><td class="ml">Genome</td><td class="mv">{_sp}{_badge}</td></tr>')

        # reconstruct command from summary fields
        cmd_parts = ['cnunify run']
        input_path = summary.get('input_path', '')
        fasta_path = summary.get('fasta', '')
        input_type = summary.get('input_type', 'bam')
        flag = '--bam' if input_type == 'bam' else '--counts'
        if input_path:  cmd_parts.append(f'  {flag} {input_path}')
        if fasta_path and input_type == 'bam':
            cmd_parts.append(f'  --fasta {fasta_path}')
        if assay:       cmd_parts.append(f'  --assay {assay}')
        if bin_size:    cmd_parts.append(f'  --bin-size {bin_size}')
        mq = summary.get('min_mapq')
        if mq is not None: cmd_parts.append(f'  --min-mapq {mq}')
        if method and method not in ('auto', ''):
            cmd_parts.append(f'  --gc-method {method}')
        if n_bins:      cmd_parts.append(f'  --output-bins')
        out = summary.get('output_profile', '')
        if out:         cmd_parts.append(f'  --output {out}')
        cmd_str = ' \\\n'.join(cmd_parts)
        cmd_html = f'''<div class="card">
    <div class="card-title">Run command</div>
    <pre class="cmd-block">{cmd_str}</pre>
  </div>'''

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>CNATrace — {sample_name}</title>
<style>
*,*::before,*::after{{box-sizing:border-box;margin:0;padding:0}}
body{{font-family:-apple-system,BlinkMacSystemFont,'Segoe UI',Roboto,sans-serif;background:#f5f6fa;color:#212529;font-size:14px}}
a{{color:#0d6efd}}
.hdr{{background:#343a40;color:#fff;padding:14px 32px;display:flex;align-items:center;gap:16px}}
.hdr-logo{{font-size:18px;font-weight:700;letter-spacing:.5px;color:#adb5bd}}
.hdr-logo span{{color:#fff}}
.hdr-title{{font-size:15px;font-weight:600}}
.hdr-sub{{font-size:12px;color:#adb5bd;margin-top:2px}}
.wrap{{max-width:1400px;margin:0 auto;padding:24px 32px}}
.stats{{display:flex;gap:12px;flex-wrap:wrap;margin-bottom:20px}}
.sc{{background:#fff;border:1px solid #dee2e6;border-radius:6px;padding:12px 18px;min-width:120px}}
.sc-label{{font-size:11px;color:#6c757d;text-transform:uppercase;letter-spacing:.5px}}
.sc-value{{font-size:22px;font-weight:700;margin-top:2px;color:#212529}}
.sc-value.red{{color:#dc3545}}.sc-value.blue{{color:#0d6efd}}.sc-value.gold{{color:#fd7e14}}
.sc-sub{{font-size:10px;color:#adb5bd;margin-top:1px}}
.card{{background:#fff;border:1px solid #dee2e6;border-radius:6px;padding:16px;margin-bottom:20px}}
.card-title{{font-size:13px;font-weight:600;color:#495057;margin-bottom:10px}}
.meta-table{{border-collapse:collapse;width:100%;font-size:13px}}
.meta-table td{{padding:6px 12px;border-bottom:1px solid #f0f0f0}}
.ml{{color:#6c757d;white-space:nowrap;width:160px}}
.mv{{color:#212529;font-weight:500}}
.badge{{background:#e9ecef;color:#495057;font-size:11px;padding:1px 6px;border-radius:3px;font-weight:normal}}
.cn-bar-wrap{{margin:10px 0 4px}}
.cn-bar{{display:flex;height:28px;border-radius:4px;overflow:hidden;width:100%}}
.cn-seg{{display:flex;align-items:center;justify-content:center;font-size:11px;font-weight:600;color:#fff;min-width:0;overflow:hidden;white-space:nowrap;transition:opacity .15s}}
.cn-seg:hover{{opacity:.82;cursor:default}}
.cn-legend{{display:flex;gap:16px;flex-wrap:wrap;margin-top:10px;font-size:12px;color:#495057}}
.cn-li{{display:flex;align-items:center;gap:5px}}
.cn-swatch{{width:12px;height:12px;border-radius:2px;flex-shrink:0}}
.cn-note{{margin-top:8px;font-size:11.5px;color:#6c757d;line-height:1.5;border-left:3px solid #dee2e6;padding-left:8px}}
.cmd-block{{background:#f8f9fa;color:#212529;font-family:monospace;font-size:12.5px;line-height:1.7;padding:14px 18px;border-radius:6px;border:1px solid #dee2e6;overflow-x:auto;white-space:pre;margin:0}}
.footer{{font-size:11px;color:#adb5bd;text-align:center;padding:20px 0}}
</style>
</head>
<body>
<div class="hdr">
  <div>
    <div class="hdr-logo"><span>CNA</span>Trace</div>
  </div>
  <div>
    <div class="hdr-title">{sample_name}</div>
    <div class="hdr-sub">Copy-number profile report</div>
  </div>
</div>
<div class="wrap">
  <div class="stats">
    <div class="sc"><div class="sc-label">CBS Segments</div><div class="sc-value">{n_seg:,}</div></div>
    {"" if not n_bins else f'<div class="sc"><div class="sc-label">Bins</div><div class="sc-value">{n_bins:,}</div></div>'}
  </div>

  <div class="card">
    <div class="card-title">Genome-wide CN profile</div>
    {genome_plot_html}
    <div class="cn-legend" style="margin-top:10px;padding-top:8px;border-top:1px solid #f0f0f0">
      <div class="cn-li"><div class="cn-swatch" style="background:#9ca3af;border-radius:2px;height:4px;width:18px"></div>CN=2 Normal</div>
      <div class="cn-li"><div class="cn-swatch" style="background:#f87171;border-radius:2px;height:4px;width:18px"></div>CN=3–4 Gain</div>
      <div class="cn-li"><div class="cn-swatch" style="background:#93c5fd;border-radius:2px;height:4px;width:18px"></div>CN=1 Deletion</div>
      <div class="cn-li"><div class="cn-swatch" style="background:#1d4ed8;border-radius:2px;height:4px;width:18px"></div>CN=0 Hom. deletion</div>
      <div class="cn-li"><div class="cn-swatch" style="background:#b91c1c;border-radius:2px;height:4px;width:18px"></div>CN≥5 Amplification</div>
    </div>
  </div>

  {dist_html}

  {cmd_html}

  {"" if not meta_rows else f'''<div class="card">
    <div class="card-title">Run metadata</div>
    <table class="meta-table">{meta_rows}</table>
  </div>'''}
</div>
<div class="footer">Generated by cnunify &mdash; <a href="https://github.com/EBD-Sweden/CNATrace">CNATrace</a></div>
</body>
</html>"""


if __name__ == '__main__':
    main()
