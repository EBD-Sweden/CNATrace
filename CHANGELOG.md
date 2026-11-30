# Changelog

## v0.9.3 — 2026-11-30

The first release archived on Zenodo. `.zenodo.json` carries the authors and the licence
of the record, and the README citation lists the authors of the manuscript.

No change to the program: every output is identical to v0.9.2.

## v0.9.2 — 2026-11-28

**GC correction accepts an input and a FASTA that name chromosomes differently**: `1` or
`chr1`, `MT` or `chrM`. A Juicer `.hic` with bare names used to stop at the GC step
against a UCSC FASTA and ran only with `--gc-method none`. The output keeps the names of
the input.

`compare` matches the chromosomes of two profiles across the two naming schemes; it
used to report no shared bins (NaN) when a profile had bare names.

No change for inputs whose names already matched the FASTA: `cn_bins.tsv` and
`cn_profile.tsv` are identical to v0.9.1.

## v0.9.1 — 2026-11-28

Documentation only. No change to copy-number calling or to any output file.

- The option help (`cnatrace <command> --help`) is reworded for readers outside the
  project.
- The repository holds the tool only: development logs, sample inventories, one-off
  rerun scripts and the multi-sample development viewer are removed. The public
  database at <https://cnatrace.ebdsweden.com> replaces that viewer.
- `viewer/` keeps the report renderer (`generate_report.py`) that is built into the
  binary.

## v0.9.0 — 2026-11-27

**The command is now `cnatrace`.** The tool, the binary and the paper share one name.
No change to copy-number calling: `cn_bins.tsv` and `cn_profile.tsv` are identical to
v0.8.2 for the same input and options.

- The binary, the Cargo package, the container entry point and the release archives are
  named `cnatrace` (`cnatrace run`, `cnatrace report`, ...). Subcommands and options are
  unchanged; replace the first word of an existing command line.
- `run_summary.json` records the version as `cnatrace_version`. Summaries written by
  earlier releases (`cnunify_version`) are still read by `report` and `summarize-runs`.
- Environment variables: `CNATRACE_CACHE_DIR` and `CNATRACE_PYTHON` replace
  `CNUNIFY_CACHE_DIR` and `CNUNIFY_PYTHON`. The report engine cache moves to
  `<cache>/cnatrace/`; an old `<cache>/cnunify/` directory can be deleted.
- Earlier entries in this file and the `MIGRATION-*.md` notes keep the name the command
  had at the time.

## v0.8.2 — 2026-10-09

Report only. No change to copy-number calling: `cn_bins.tsv` and `cn_profile.tsv` are
identical to v0.8.1 for the same input and options (checked against the released v0.8.1
binary on a masked K562 profile, 1,894 rows).

**The genome figure returns to the website's design.** From the CNATrace website
hand-off of 2026-10-09, after reviewing v0.8.1 reports side by side: the website's
figure (the v0.7.x report figure) is the design of record, and the report keeps only
the new colours and the mask handling.

- Grey bins as points, segments as lines at the v0.7.x width (4), one panel, y-range
  from the data with no clipping, one legend under the chart.
- Segment lines keep the v0.8.1 level colours. The legend lists "Bins" and all seven
  levels with their log2 ranges, in a fixed order, so it reads the same on every report.
- The mask handling is unchanged from v0.8.1: masked spans empty and marked in the
  "masked" track, no-coverage spans empty and out of the track, the hover texts, masked
  bins neither drawn nor setting the range.
- Removed from v0.8.1: the copies axis, the y-range-from-calls rule with edge
  triangles, thick bars, and faded short segments.

**The genome-coverage bar uses the figure's colours, one bucket per colour.** The
bar had a single "Gain (CN 3–4)" and a single "Amplification (CN ≥ 5)" bucket in the
old colours, so on the same page a colour meant different things in the bar and the
figure. It now has CN 0, CN 1, CN 2, CN 3, CN 4, CN 5–7 and ≥ 8 copies in the figure's
palette (≥ 8 from the segment's log2, as in the figure), plus the existing sex-chromosome,
uncalled and masked buckets. The render model gains buckets 8 (CN 4) and 9 (≥ 8 copies);
the existing bucket numbers keep their meaning, except that 4 and 5 now hold CN 3 and
CN 5–7 alone.

**The Run command box shows the command that was run.** It used to rebuild a
`cnunify run` from a few summary fields, which printed the GC method used rather than
the one requested, dropped every option it did not know (`--min-bin-depth-fraction`,
`--reference`, `--t-threshold`, ...), and for a profile masked afterwards with
`segment --blacklist` invented a `run` that never happened. It now shows the recorded
command line, one option per line, and falls back to the reconstruction only for
summaries from before v0.6.9, saying so. The duplicate raw command row in the metadata
table is gone.

**Fixed: two legends.** A hard-coded v0.7.x legend row ("CN=2 Normal · CN=3–4 Gain ·
CN=1 Deletion · CN=0 Hom. deletion · CN≥5 Amplification", in the old colours) was still
printed under the chart, beneath the new level legend. Present in v0.8.1.

**Report size: not a regression.** The report has embedded Plotly by default since
v0.7.0 (`--plotlyjs embed`, about 10 MB on a 50 kb human run), so a single file opens
offline. Batches that store reports beside a shared `plotly.min.js` should pass
`--plotlyjs directory` (about 5 MB), which is how the website's v0.7.2-dev reports were
made. Unchanged.

## v0.8.1 — 2026-10-08

Report figure only. No change to copy-number calling: `cn_bins.tsv` and
`cn_profile.tsv` are identical to v0.8.0 for the same input and options (checked
against the released v0.8.0 binary on a masked K562 profile, 1,894 rows), and
`run_summary.json` differs only in the fields that record the version and the run.

**The genome-wide figure draws the call, not just the shape.** From the CNATrace
website hand-off of 2026-10-08, revised on review; the website mirrors this figure, so
the points where it departs from the hand-off are marked.

- **Segments are bars in one colour per level** (ColorBrewer RdBu): CN 0, CN 1, CN 2,
  CN 3, CN 4, CN 5–7, and ≥ 8 copies. CN 3 and CN 4 are now distinguishable, and an
  eight-copy amplicon differs from a five-copy one. `call` stops at state 5, so ≥ 8 is
  decided from the segment's log2 (≥ 2.00). Bars are twice the previous width.
- **Bins stay one neutral grey.** Colouring them by their segment's level was tried and
  dropped: on an over-segmented profile every noise segment paints its own bins, and
  the evidence layer reads as signal. The bars carry the call; the grey points show
  the spread it was made from. Bins keep their own legend entry, so they can be hidden.
- **A right-hand axis in copies** on a diploid baseline: 1, 2, 3, 4, 8 at log2(c/2).
  It zooms with the log2 axis.
- **The calls set the y-range, not a stray bin.** Every called segment, amplicons
  included, is drawn at its real height. A bin above the top segment is drawn as a small
  triangle on the upper edge, its hover still giving the true value, instead of
  stretching the axis. On every profile checked a single bin set the top: on bicro-CD16
  one bin at +5.0 on chr2 put it at 5.5 where the segments need 3.3, halving the ±1
  band. The bottom still follows the data — the same rule there turned ordinary depth
  dropouts into a row of triangles and gained almost nothing. *Departs from the
  hand-off, which asked for the range to reach the highest bin.*
- **Segments under 1 Mb are drawn thin and translucent**, so the confident calls carry
  the eye on a fragmented profile. Display only: nothing is merged or hidden, and the
  hover is unchanged. It helps less than hoped on a badly over-segmented profile (4DN
  HCT116, 1,678 segments); that needs the segmentation fix, not the figure.
- **No guide lines at the call thresholds.** Tried and dropped on review: with every
  segment already in its level colour they only repeat it. The thresholds appear in the
  legend instead, each level with its log2 range, and a test pins those ranges to
  `src/call.rs`. *Departs from the hand-off.*
- **Masked spans are left empty and marked once, in a thin grey track above the data**,
  as on the website heatmaps: the mask is one panel for every run, so a single line of
  grey blocks says "no evidence here" and the data area stays clean. Hovering the empty
  span says "masked". **No-coverage spans are left empty too, but kept out of the
  track** — no reads can be a genuine homozygous deletion (K562 CDKN2A), which is not
  the same claim as a region declared out of bounds; hovering says "no coverage". The
  track is labelled "masked" at its left end, like a row header; the legend holds only
  the bins and the copy-number levels, each with its log2 range.

Before, on K562 the BCR-ABL and chr13q31 amplicons at log2 ≈ 2.3 were grey points among
grey points; on Oli-neu the chr5 and chr15 amplifications likewise. Both now stand out.

**Fixed: masked rows were drawn as CN 0 segments at the floor.** A masked or no-coverage
row carries `log2 = −5`, `cn_state = −1`, and the figure bucketed it as CN 0. It sat just
below the visible range, so it showed only on zoom or hover. Present in v0.8.0.

**Fixed: bins inside a retroactively masked span were drawn as evidence.**
`segment --blacklist` leaves the retained `cn_bins.tsv` untouched, so its bins keep real
values inside the masked region. They are no longer drawn, and no longer set the y-range.

**Fixed: chrM stretched the y-axis.** It is recorded but never plotted, and at hundreds of
copies it sits on the +5 clamp; counting it pushed the top of the axis to +5.5 on K562 and
bicro-CD16. Only drawn chromosomes now set the range or contribute legend entries.
Present in v0.8.0.

## v0.8.0 — 2026-09-30

**`--blacklist` is redefined.** It used to zero counts and nothing more: a masked
region was excluded from the evidence but its span was still absorbed by the
neighbouring segment, which reported it at its own copy number. Masking could
therefore make a profile worse than not masking, and the old help text said so
("benchmarking shows blacklist masking reduces accuracy across all assays"). That
claim rested on a comparison against a baseline where the masked sequence silently
came back as a CN call; it is withdrawn. Masked regions are now reported as their own
rows and their own coverage bucket, so a mask says "not evidence" rather than
redistributing sequence into calls.

Mask intervals are sorted and merged on load, so an unsorted BED is fine. A mask whose
intervals start past the last bin of a chromosome is refused rather than silently
doing nothing — that is what an hg38 mask applied to an mm10 run looks like.

**Segments no longer bridge excluded regions.** A run of `--min-gap-bins` or more
consecutive masked or no-coverage bins (default 10 = 500 kb at 50 kb bins) now cuts the
segmentation and is reported as its own row with `log2_ratio = -5` and `cn_state = -1`.
CBS itself is unchanged: breakpoints and segment means are computed over exactly the
same usable bins as before, then the reporting is split. Per-base CN agreement with
v0.7.2-dev on the retained calls is 100.000%.

Measured on an ENCODE K562 ChIP profile with no mask, 306.5 Mb was previously absorbed:
171.5 Mb reported at a neighbouring segment's copy number, and 171.0 Mb dropped as a
coordinate hole, with which of the two depending on whether CBS happened to place a
breakpoint there. Homozygous-deletion calls fall from 2.81% to 1.10% of the genome.
About 43 Mb of short excluded runs remains absorbed at the default threshold; lowering
it recovers little sequence and fragments the profile heavily (117 cuts at 5 bins vs 65
at 10).

`--min-gap-bins 0` restores the old behaviour exactly, and is byte-identical to a
v0.7.2-dev build on the five columns that release wrote. Note that it also disables
masked-region reporting, since cutting is the only thing that emits a masked row — so
`--blacklist` has no effect on the profile at `0`.

**Bins now record *why* they were excluded.** `cn_bins.tsv` and `cn_profile.tsv` gain a
trailing `status` column (`ok | masked | nocov | lowdepth` for bins, `called | masked |
nocov` for segments). Before this, a blacklisted region, an assembly gap and a
depth-floored bin were indistinguishable: all three were zeroed and written as `-5`.
The column is appended, so existing readers that index by position are unaffected, and
it is optional on read so a pre-v0.8.0 profile still renders.

Depth-floored bins (`--min-bin-depth-fraction`) are excluded from the evidence but do
**not** cut a segment, keeping v0.7.2-dev behaviour. The floor is relative to each
sample's own median, so cut points would otherwise move with sequencing depth and stop
being comparable across an atlas.

**Fixed: a bin with no reads was labelled `lowdepth`.** `filter_low_coverage` zeroed
the count before testing it, and a zero-read bin is below any threshold, so every
assembly gap was recorded as a depth artefact whenever the filter ran. Since
`lowdepth` is absorbed and `nocov` cuts, this silently disabled gap cutting on exactly
the runs the feature was built for — any run using `--min-bin-depth-fraction`.

**Fixed: an absent chromosome counted as unmappable.** chrY in a female line has no
coverage anywhere, which is a statement about dosage, not about mappability — but it
fell into "Uncalled / unmappable" along with genuine gaps like the chrX centromere.
chrY is 1.84% of hg38 against a median uncalled of 3.40% across 2,241 runs, so roughly
half that figure was correct biology. A chromosome whose called sequence covers less
than 10% of its length is now counted as reduced dosage in the sex-chromosome bucket;
a gap inside a chromosome that is otherwise called is not. The threshold has a wide
margin: measured on real runs chrY is 0.1-0.2% called and the lowest present
chromosome is 64.7%.

**`run_summary.json` records the mask**: `mask_file`, `mask_md5`, `mask_n_intervals`,
`mask_total_bp`, `masked_bp` and `masked_frac`, with `mask_file` and the md5 also shown
in the report header and in `summarize-runs` output. A masked profile is not
interpretable without them — `masked` means whatever the panel said it means, and two
profiles masked with differently-derived panels look identical otherwise. The md5 is
over the file's bytes and reproduces `md5sum`. `masked_bp` is measured over bins, not
taken from the BED, because intervals can fall outside the binned space or share a bin.

### Validation

Swept over every stored profile in the atlas (2,648 runs, ChIP / Hi-C / GEO, 295 cell
lines). Three passes each, the first two byte-exact against baselines already on disk:

| check | result |
|---|---|
| `--min-gap-bins 0` == v0.7.2-dev output | 2648 / 2648 identical |
| `--min-gap-bins 0 --blacklist` == v0.7.2-dev + mask | 2241 / 2241 identical (407 newer runs have no baseline) |
| per-base CN agreement on the masked path | 100.0000% on all 2,648 |

The harness was checked against known-negative cases: comparing a profile with another
sample's baseline is reported as a failure, and perturbing five segments drops agreement
to 99.7399%. Without that control the all-pass result would not be worth much.

`lowdepth` cannot arise when re-segmenting a stored `cn_bins.tsv` — the label is only
assigned at the count stage — so that path was validated separately on nine intact mm10
BAMs (WGS, ATAC, ChIP, CUT&RUN). On all nine: zero-read bins are labelled `nocov` rather
than `lowdepth`; 5 to 40 runs of >=10 consecutive `lowdepth` bins exist per sample and
**none cuts a segment**; and `run` from the BAM equals `segment` from the retained
`cn_bins.tsv` byte for byte. An hg38 mask applied to an mm10 profile is refused with a
non-zero exit and writes no output, while the mm10 blacklist on the same profile is
accepted.

### Known limitations

A homozygous deletion and an unmappable region both produce zero reads, so `nocov`
means "no reads, reason not recorded" — not "not a deletion". cnunify cannot separate
them from a single profile, and reference N-content does not help: hg38 models
centromeres with alpha-satellite sequence, so the chr9 centromere is only 1.1% N while
a real deletion at chr9p21 is 0.0% N. Separating them requires evidence from outside
the profile, such as recurrence across many cell lines.

Because of this, a cut at a `nocov` run reports a genuine homozygous deletion as
uncalled rather than as CN 0. Measured with a mask applied, this affects ~9 Mb on the
K562 example. Absorbing it instead would report the flanking copy number, which is
worse; neither yields CN 0.

### Also in this release

Collected while the tree reported `0.7.2-dev`. v0.7.2 was never released, so these
ship as part of v0.8.0.

**Fixed: the Genome row showed the fasta path.** A report resolved from recorded
lengths read `Genome: chm13v2.0 /ref/chm13v2.0.fa` — the render model matched a build
against `"<reference> <fasta>"` so either could identify it, then used that whole
string as the label. Present in released v0.7.1; cosmetic, the lengths and every
number were correct. Human and mouse never showed it, because their label comes from
a matched build name rather than the hint.

**Fixed: the Plotly path printed each warning twice**, once when writing the render
model and once when the renderer read it back.

**T2T-CHM13 is now covered by tests.** It had never been tried, and it is the case
that proves the design: human, no built-in table covers it, and it differs from hg38
by up to 12.2 Mb on chr9 (+29 Mb genome-wide). Recorded lengths render it at 100.00%;
a bare `chm13v2.0` is refused rather than falling back to hg38; and a fasta path that
merely contains `GRCh38` does infer hg38 — substring matching is all a name gives —
but the coordinates overrun and the mismatch is flagged rather than hidden.

### Known, not yet fixed

- **Name inference is substring matching.** A path like
  `/data/GRCh38_and_T2T/chm13v2.0.fa` matches hg38. Caught by the fit check and shown
  as `[ASSEMBLY MISMATCH]`, but the report still renders. Only affects profiles with
  no recorded `chrom_lengths`, i.e. runs from before v0.7.1.
- **The model/fallback agreement test covers mm10 only.** Both implementations are
  unit-tested separately across the four builds and the exotic genomes; what is thin
  is the end-to-end check that they agree. See `notes/ISSUE-chromosome-naming.md`.
- **Chicken microchromosomes** fall below the 0.5% size cut, so a bird genome loses
  ~1.5% of its length from the CN denominator.


## v0.7.1 — 2026-09-18

**One implementation of the genome logic, shared by both report engines.** Which
assembly, which sequences count as chromosomes, what order they go in, which are sex
chromosomes, and how the CN states divide the reference were all implemented twice —
in `src/report.rs` and in `viewer/generate_report.py`. Every assembly fix in this
release had to be made twice, and three were made once: the refusal to guess a genome,
the `<sample>.run_summary.json` rename, and non-numeric chromosome names. Each shipped
as a bug on whichever engine was forgotten.

Those decisions now live in `src/genome.rs` and `src/render_model.rs`. `cnunify report`
resolves the profile once and hands the renderer a small JSON **render model** —
assembly, chromosomes with lengths and offsets, sex chromosomes, CN buckets — which it
draws. The model is written next to the output and removed once rendering finishes; it
is part of the handoff, not an output you will see.

**No output change.** Verified stage by stage against reports captured beforehand: the
Plotly plot payload is identical trace by trace and the surrounding markup differs by
zero lines on the real 25 kb CD16 profile, the canvas report is byte-identical, and
both engines agree on CD16 (54.68%), hg19 (100.00%), rat from recorded lengths
(100.00%) and a synthetic male human profile (69.72%).

**`viewer/generate_report.py` gained a `--model <path>` argument** and keeps its own
resolution for standalone use, so `python3 viewer/generate_report.py profile.tsv` still
works unchanged. A test now renders the same profile both ways and requires the reports
to match, so the two paths cannot drift apart unnoticed.


**A report without the bin layer now says so.** When `<sample>.cn_bins.tsv` is not
beside the profile, the report shows segment calls only — the step line is still there,
so it looks complete, and nothing said otherwise. It now carries a note naming the file
it looked for. Both engines. The bin scatter is how you judge whether a segment sits on
tight data or on noise, so its silent absence was the same shape as the rest of this
release: an output quietly less than it should be, indistinguishable from the right one.

**Per-bin output is on by default.** `cnunify run` now writes
`<sample>.cn_bins.tsv` without being asked; `--no-output-bins` opts out and
`--output-bins` is still accepted. The report's bin-level scatter is the layer that
shows what the segments were drawn from, and a report rendered without that file is
simply missing it — nothing in the report says so. Cost is bounded: 4.6 MB for a 25 kb
WGS sample (109,268 bins).


**chrY is a sex chromosome too.** The bucket separating sex-chromosome dosage from
somatic deletions matched only the *primary* sex chromosome, so CN<2 on chrY — normal
hemizygosity in a male sample — was counted as an autosomal deletion. Invisible on mouse,
whose chrY is >95% ampliconic repeat and sits on the log2 = -5 floor, but on a male human
profile it mis-scores chrY's 57.2 Mb: measured on a synthetic hg38 male, 8.1% of the
genome moved out of "deletion" and into sex-chromosome dosage. Both X and Y (or Z and W
in birds) are now bucketed together, in both engines, and the legend names them. Genomes
with no sex chromosome — yeast, where chrX is chromosome 10 — bucket none.

The "spans N% of chrX" note still measures the primary chromosome alone, or adding chrY
would push it past 100%.

**`--engine rust` also had the v0.7.1 summary rename missed.** It looked only for the
bare `run_summary.json`, so it could not find `<sample>.run_summary.json` and refused
profiles the Plotly engine renders. It now prefers the per-sample file and falls back,
same order as the viewer.


**`--engine rust` brought to parity.** Every assembly fix in this release landed in the
Plotly engine first; the canvas engine kept its own two size tables and ignored recorded
chromosome lengths, so it still drew hg19 on hg38 lengths (a fully diploid hg19 profile
read **CN=2 = 100.24%**), had no mm9, could not render any other genome at all, and
matched the literal `chrX` for sex-chromosome hemizygosity. It now resolves the assembly
the same way — recorded lengths first, then a named build (hg38/hg19/mm10/mm9), else
stop — applies the same name+length selection and ordering, and uses the same resolved
sex chromosome. Verified: hg19 100.00%, rat renders from recorded lengths, the real 25 kb
CD16 profile unchanged at 54.68%.


**Fixed: chromosomes were dropped on any genome that does not number them.** The rule
for "is this a chromosome" was `chr` + digits, or X/Y/M, applied when recording *and*
when plotting. Surveyed against 26 real assemblies (UCSC goldenPath + Ensembl REST,
including plants), it fails in two opposite directions:

- **drops real chromosomes** — wheat `1A`..`7D` and barley `1H`..`7H` (100% of the
  genome), yeast `I`..`XVI` (94%), C. elegans `I`..`V` (82%), Drosophila
  `2L/2R/3L/3R` (80%), and `chrZ`/`chrW` in birds;
- **admits scaffolds** — Ensembl names Drosophila scaffolds with bare digits
  (`211000022278279`, 12 kb), so it kept 1817 of 1870 sequences on that reference.

Neither a name rule nor a length rule fixes this alone: wheat's unplaced bin `Un` is
481 Mb, larger than its smallest real chromosome, so only a name test excludes it;
Ensembl's numeric scaffolds are only caught by length. Both are now applied, and only
in the viewer.

`cnunify run` now records **every** contig in `chrom_lengths` (1.6 kB of JSON for mm10,
66 kB for the largest reference surveyed), so the summary describes the coordinate space
faithfully and the display rule can change without re-running anything. `n_other_contigs`
now counts only contigs beyond a 5000 cap, which no surveyed reference reaches.

The report plots a sequence when it is not an obvious scaffold by name, is at least 0.5%
of the largest sequence, and is not an organelle. `chrM` is recorded but never plotted,
as before. Ordering handles numeric, letter-suffixed (`1A`, `2L`) and roman-numeral
(`I`..`XVI`) names, with sex chromosomes last.

**`chrX` is no longer a string literal.** The CN bucket that separates sex-chromosome
hemizygosity from autosomal deletions matched `chrX` exactly, which on a yeast genome
reclassified **chromosome 10** — roman numeral X — as a sex chromosome, and on a bird
genome missed `chrZ` entirely. It now uses the resolved sex chromosome: X in XY systems,
Z in ZW, and none where the assembly has neither. The two cases are told apart by whether
the assembly also has `XI`..`XVI`; verified against real yeast and C. elegans references,
which differ exactly here.

The report also states how much of the assembly is excluded from the CN denominator when
that exceeds 2% — bird microchromosomes fall under the size cut, and that should be
visible rather than silently shrinking the percentages.

Human and mouse output is unchanged: the real 25 kb CD16 profile still reads CN=2 54.68%,
uncalled 6.17%, chrX 5.67%.


**`run_summary.json` and `run_manifest.tsv` are now named after the sample.** They were
the only outputs without the sample in their filename, so two runs sharing an
`--output-dir` silently overwrote each other's — leaving the first sample's profile to
be reported against the second sample's metadata. Measured before the fix: a mouse
profile and a human profile in one directory left a single `run_summary.json` describing
the human run, and reporting the mouse profile picked up `chr1 = 248,956,422`. Recording
chromosome lengths (below) made this sharper, since the wrong lengths then arrive with
full confidence; two samples of the *same* genome collided with no warning at all.

Now `<sample_id>.run_summary.json` and `<sample_id>.run_manifest.tsv`, matching
`<sample_id>.cn_profile.tsv` beside them. The report prefers `<stem>.run_summary.json`
and falls back to the bare name, and `summarize-runs` collects both, so existing result
trees keep working untouched.

`summarize-runs --format tsv` also had to change: `chrom_lengths` is a map and csv
cannot serialize maps, which failed the whole command. It now writes an explicit column
list — same columns in the same order as before, with `n_chrom_lengths` and
`n_other_contigs` appended, so nothing parsing that table by position moves. The full
map stays in the JSON output and in `run_summary.json`.


**Fixed: hg19 and mm9 data were rendered against hg38 / mm10 lengths.** The assembly
was reduced to a boolean `is_mouse`, so every human build resolved to the one human
table (hg38) and every mouse build to mm10. Three consequences, all on real supported
builds:

- hg19 coordinates plotted on hg38 lengths, and CN percentages computed against the
  hg38 genome size. A fully-diploid hg19 profile came out at **CN=2 = 100.24%**.
- A false `This profile is probably from another species` warning on *every* hg19
  report, because the fit check compared hg19 coordinates to hg38 lengths.
- The report displayed `Genome: human (hg38)` while `run_summary.json` said `hg19` —
  attributing the tool's substitution to the user's own metadata. `--genome hg19` did
  not help; it took the same branch.

**`cnunify run` now records the chromosome lengths it used** in `run_summary.json`
(`chrom_lengths`, canonical chromosomes only, plus `n_other_contigs`). These come from
the BAM header — or the cooler `chroms` table for `.cool`/`.hic` — which is where the
bin scaffold comes from, so they describe the profile's actual coordinate space. The
report prefers them over any name.

This is the real fix. An assembly *name* does not determine lengths, so looking one up
in a table is still a guess about what the name means; recorded lengths are exact, need
no table, and work for genomes that have none — a rat profile with recorded lengths now
renders correctly, which was impossible before. Verified end to end: with `reference`
and `fasta` removed from the summary entirely, the report still renders identically
from the lengths alone.

Resolution order is now: recorded lengths → a named build with a table (hg38, hg19,
mm10, mm9) → stop. Bare `human`/`mouse` are refused — they name a species, not a build,
and mm9/mm10 are both mouse. An unknown name is refused rather than mapped onto the
nearest table.


**`--engine rust` no longer guesses the genome either.** v0.7.0 fixed this for the
default Plotly engine and missed the canvas one: given a mm10 profile with no
`run_summary.json`, `cnunify report --engine rust` still fell back to human chromosome
sizes and reported CN=2 as 48.26% instead of 54.68%, and it silently ignored `--genome`.
Both engines now share one contract — `--genome` wins, else the summary's `reference`,
else stop.

**Fixed the intermittent `H5Fopen(): unable to lock file` on `.cool`/`.mcool` inputs.**
HDF5 reads `HDF5_USE_FILE_LOCKING` once, when the library initialises, so `cool.rs`
setting it on a retry *after* a failed open could never take effect — the "fallback" was
a no-op and the failure stayed roughly 1 run in 3 under parallel access. cnunify now
disables locking at process start, before HDF5 can initialise (it only ever reads these
files), and an explicit setting from the user still wins. Measured: 8/8 clean suite runs
with the test-side change reverted, so this is what fixes it. The dead retry is gone.

**README report sizes corrected.** The canvas report was documented as ~100–200 kB; that
only holds with no bin-level data. Measured: 17 kB / 4.8 MB for a 105-segment profile,
3.7 MB / 14.4 MB for a 109,268-bin 25 kb WGS profile (rust / Plotly).


## v0.7.0 — 2026-09-17

**The report no longer guesses the genome.** It takes the assembly from
`run_summary.json` (`reference`), which `cnunify run` already writes, or from an
explicit `--genome mm10|mm9|hg38|hg19`. With neither, it stops and says how to
supply it instead of picking a species.

It previously fell back to human whenever `run_summary.json` was missing. That is
not a visible failure: on a real mm10 sample the fallback moved CN=2 from 54.7% to
48.3% and "uncalled" from 6.2% to 17.2%, and the report looked plausible either
way. Inferring from chromosome names was tried and rejected — rat (rn6) has
chr1-20, so the chr20 tell reads as human and rat chr1 (282.8 Mb) gets drawn on
human chr1 (248.9 Mb). Only human and mouse size tables exist; anything else is
now refused rather than coerced.

A declared assembly is still checked against the data: coordinates that overrun
the table, or a canonical chromosome absent from it, produce a loud warning and an
`[ASSEMBLY MISMATCH]` marker in the report's Genome row. Unplaced scaffolds
(`chrGL456210.1` and friends) are expected and stay silent.

**Fixed: the report engine cache ignored changes to the renderer.** The unpacked
engine was keyed on `PLOTLY_VERSION` alone, so any machine that had run an earlier
release kept executing *that* release's `generate_report.py` after the binary was
upgraded — every renderer fix from v0.6.5 through v0.6.8 silently did nothing
there, while the report still displayed the new version (which comes from the
binary, not the script). The cache directory is now keyed on the script's content
as well: `~/.cache/cnunify/report-plotly-<plotly>-<script-fingerprint>/`. Stale
directories from earlier versions are inert and can be deleted.

**Fixed: the Docker image could not build, and could not render.** The build stage
copied only `src/`, but the binary embeds `viewer/generate_report.py` and the Plotly
wheels via `include_str!`/`include_bytes!` — so `docker build` failed to compile. The
runtime image also had no `python3`, so `cnunify report` could not have run even once
built. Both are fixed, and CI now builds the image and renders a report inside it,
because neither failure is visible to `cargo test`.

**`run_summary.json` records the build and the command line.** New fields
`cnunify_version` and `command_line` (the literal argv, shell-quoted). The rest of the
file records what was *requested*; identical arguments have produced different results
across versions, so the arguments alone never identified a run. The report shows both,
and flags the case where the version that produced the run differs from the one
rendering the page.

**The report engine cache tolerates an unwritable `$HOME`.** Read-only homes on HPC
login nodes, and containers running as a uid whose `$HOME` does not exist, previously
failed with a bare permission error from inside the unpack. The cache root is now the
first *writable, absolute* candidate of `CNUNIFY_CACHE_DIR`, `XDG_CACHE_HOME`,
`$HOME/.cache`, then the temp dir. (`HOME=""` resolved to the relative `.cache`, which
would have unpacked the engine into the working directory.)

**`--plotlyjs embed|directory|cdn`** (`cnunify report --plotlyjs`, default `embed`).
`directory` writes `plotly.min.js` once beside the reports and drops each one by
~4.7 MB — a cohort of 50 goes from ~235 MB to ~7 MB. `embed` stays the default: one
file, offline, still correct when mailed on its own.

**chrX is described, not diagnosed.** The report stated that reduced chrX copy number
was "due to sex-chromosome hemizygosity (one X copy in male-derived cells)" — asserting
a sex the data does not establish, and explaining away any real chrX deletion. It now
reports how much of chrX is affected and distinguishes whole-chromosome (consistent
with a single X, from a male-derived line or loss of one X) from focal (which
hemizygosity does not explain). The legend reads "chrX at CN<2".

**Minor bump, not a patch — two changes break existing automation.**

1. `cnunify report` now **exits non-zero** on a profile with no `run_summary.json` and
   no `--genome`, where it used to emit a (silently human-referenced) report.
2. `cn_bins.tsv` is named from the **profile stem** rather than the inferred
   `sample_id`. `--output-dir` output is unchanged (verified on real data); only
   `--output <path>` differs, where the old rule named the bins after the BAM — so two
   `--output` runs from one BAM into one directory wrote the same bins filename and the
   second silently overwrote the first, while `cnunify report` found no
   `<profile stem>.cn_bins.tsv` and dropped the bin layer. No existing results are
   mismatched and no manuscript figure is affected. See `MIGRATION-0.7.0.md`.

Also: `--output` writes two additional files into the output directory, the report
engine cache path changed (one re-unpack per machine), and the chrX legend text
changed.

**Viewer tests.** `pytests/test_generate_report.py` — stdlib `unittest`, no pytest
needed, picked up by the existing `unittest discover -s pytests` in CI, which now also
installs the pinned wheels the binary embeds.

## v0.6.8 — 2026-09-13

**`hmm` removed from `--gc-method`; re-homed as `--segmenter hmm`.** It was never a
GC correction: it normalised each bin by its own fitted *depth state*, and a run of
elevated depth is exactly what an amplification looks like — so it regressed out the
signal it was meant to preserve. Measured on a test ChIP sample, only **8%** of the
chr5/chr15 amplitude survived. Unlike loess and modal it was never even passed the
GC vector.

The model itself is sound, just mis-staged: in the standard pipeline an HMM is the
*segmenter*, after GC correction. It now lives there:

```bash
cnunify run --gc-method loess --segmenter hmm ...
cnunify segment --corrected bins.tsv --segmenter hmm ...
```

Knobs: `--hmm-states` (6), `--hmm-iters` (20), `--hmm-self-trans` (0.999 — saturates
there, and that is also where amplitude is best preserved). In its proper home it
retains **~93%** of the CBS amplification amplitude (1 413 segments vs CBS's 346 on
the same sample — more granular, not signal-destroying).

`--gc-method hmm` now fails with a message pointing at `--segmenter hmm`, rather
than silently producing a flat profile. The enum variant is retained internally so
`benchmark` / `grid-search` can still evaluate it against the other methods.

**CBS defaults return to a universal `t=3.0, min_bins=5`.** v0.6.5 made them
assay-specific (ATAC/ChIP/CUTRUN 4.0/8, CUTTAG 3.5/6) on the B1 ablation. Re-examined
against the noise floor: six ATAC replicates run with *identical* parameters span
r = 0.777–0.821 (SD 0.016), while the ablation's gains were Δr = +0.022 (ATAC), +0.029
(CUTRUN), +0.005 (CUTTAG), each from a single sample. The accuracy gain sits inside
replicate variance, while the cost was a 2.4–2.7× change in segment count that silently
broke reproduction of every published ATAC/ChIP/CUT&* result. ChIP was never even
measured — it inherited 4.0/8 by analogy.

RMSE did improve more consistently (−0.054 to −0.097), so the stricter values remain a
reasonable *opt-in* for suppressing spurious breakpoints on sparse assays: pass
`--t-threshold 4.0 --min-bins 8`. They are just not a measurable accuracy win, and not
worth being the default.

*Effect:* a bare `--assay ChIP` run now reproduces the manuscript ChIP profile
**byte-identically** (843 segments), with no flags to remember.

**Fixed: `.cool` files could not be opened when HDF5's advisory lock was unavailable.**
`H5Fopen` failed with `unable to lock file, errno = 11` whenever another process held the
file, and on most NFS/Lustre mounts. A read-only reader does not need the lock, so it now
retries with locking disabled and, if that still fails, says so and names the env var.
(Found via an intermittent test failure — ~1 run in 4 — that turned out to be the same
defect users would hit on shared storage.)

**Also:** the Plotly report engine now installs atomically (staging directory +
rename), so concurrent `cnunify report` calls on a cold cache cannot interleave
writes — this matters for parallel batch runs.

## v0.6.7 — 2026-09-13

**Fixed: `hmm` GC correction destroyed per-bin signal.** `correct_hmm` returned the
Viterbi state's mean depth as the bin's corrected value. Every other method returns
`count / expected` — the bin's own measurement divided by its modelled background — so
`hmm` was discarding the measurement and quantising all bins onto `n_states` levels. On a
real ChIP sample that left **7 distinct values across 109,033 bins**: `cn_bins.tsv` carried
no per-bin signal, and plots rendered as flat lines with no data points. It also fed CBS an
already-segmented signal, inflating the segment count (1444) rather than smoothing it.
Now divides by the state mean: the same sample yields **868 distinct values**, the scatter
is back, and the segment count drops to 158. Both copies of the routine were affected.

**Changed: ChIP no longer auto-selects `hmm`.** A bare `--assay ChIP` run used to pick
`hmm`, diverging sharply from every validated ChIP result (all of which passed `loess`
explicitly). ChIP now defaults to `loess` like most assays. `hmm` remains available via
`--gc-method hmm`.

*Impact:* WGS and Hi-C results are unchanged (verified byte-identical against a stored
reference). ChIP/ATAC results produced with the old `hmm` path will differ — pin
`--gc-method` when comparing against pre-v0.6.7 output.

## v0.6.6 — 2026-09-12

- `cnunify report` now renders with **Plotly**, bundled inside the binary (only `python3`
  >= 3.9 required — no pip, venv or network). This is the renderer behind the validated
  reports, with the full feature set. The Plotly-free canvas renderer remains as
  `--engine rust`.
- Report no-coverage bins are drawn again. v0.6.5 silently dropped every bin carrying the
  `-5.0` empty-bin sentinel, so assembly gaps, MAPQ-filtered repeats and an absent chrY
  rendered as blank holes rather than a floor line.
- Reports now record the **cnunify version** and include `--min-mapq` in the reconstructed
  run command (it was omitted, so the command shown did not reproduce its own run).

  > **Correction (see Unreleased).** This applied only to the Rust canvas renderer
  > (`--engine rust`). The Plotly renderer became the default in this same release and
  > did neither, so on the default path reports from v0.6.6–v0.6.8 carry no version and
  > no run command. Both are present from the Unreleased entry onward, and the version
  > now comes from `run_summary.json` — the build that produced the run, not the one
  > drawing the page.

## v0.6.5

- Packaging: one-line installer, portable release build, container fix.
- `cnunify baf` — allele-imbalance QC for WGS.
- `cnunify report` — self-contained HTML report in Rust.
- Assay-specific CBS defaults: ATAC/ChIP/CUTRUN `t=4.0, min_bins=8`; CUTTAG `3.5, 6`;
  WGS/HiC/RADICL `3.0, 5` (previously one generic `3.0, 5` for every assay).
