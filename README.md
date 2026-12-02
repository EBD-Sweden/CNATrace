<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/cnatrace-logo-dark.svg">
    <img src="assets/cnatrace-logo.svg" alt="CNATrace" width="480">
  </picture>
</p>

# CNATrace

CNATrace extracts a genome-wide copy-number (CN) profile from any DNA-based sequencing
assay that broadly samples the genome: WGS, ChIP-seq, ATAC-seq, Hi-C, GPSeq, RADICL-seq.
Such assays produce reads in proportion to the number of DNA copies present, so a CN
profile is already in the data. CNATrace reads it out with one command, from a BAM or a
Hi-C contact matrix, without a matched normal sample.

It is meant as a routine quality-control step: check which karyotype a cell line stock
actually carries before interpreting the experiment done on it.

- **Database:** <https://cnatrace.ebdsweden.com> holds the CN profiles of 6,666 public human
  samples (control ChIP-seq from GEO and ENCODE, Hi-C from 4DN) and of the Oli-neu case
  study, searchable by cell line.
- **Preprint:** [CNATrace uncovers hidden karyotypic confounders in cell lines](https://www.biorxiv.org/content/10.64898/2026.12.01.770423v1)
  (bioRxiv, 2026).
- **AI assistants:** the database has a [Model Context Protocol](https://modelcontextprotocol.io)
  server at `https://cnatrace.ebdsweden.com/mcp` (read-only, no account). It lets an assistant
  look up cell lines, samples and regions, and write correct `cnatrace` commands. In Claude Code:
  `claude mcp add --transport http cnatrace https://cnatrace.ebdsweden.com/mcp`.
- **Paper:** *CNATrace uncovers hidden karyotypic confounders in cell lines* (manuscript in
  preparation). See [Citation](#citation).

```
count reads per bin  →  correct GC bias  →  segment (CBS)  →  call CN states  →  HTML report
```

## Install

One self-contained binary. No Python, no root, nothing to compile.

```bash
curl -fsSL https://raw.githubusercontent.com/EBD-Sweden/CNATrace/main/install.sh | sh
cnatrace --version
```

The installer puts `cnatrace` in `~/.local/bin` (change with `CNATRACE_INSTALL_DIR`) and
verifies its SHA-256. Pin a release with `CNATRACE_VERSION=v0.9.3`.

Prebuilt binaries are for x86_64 Linux with glibc ≥ 2.31 (Ubuntu 20.04+, Debian 11+,
RHEL/Rocky 9, most clusters). On other systems, build from source or use the container.

**From source** (needs Rust, cmake and clang; HDF5 and htslib are built in):

```bash
sudo apt-get install -y clang libclang-dev cmake libbz2-dev liblzma-dev zlib1g-dev
git clone https://github.com/EBD-Sweden/CNATrace && cd CNATrace
cargo build --release          # binary: target/release/cnatrace
```

**Container** (Docker, or Apptainer on a cluster):

```bash
docker build -t cnatrace .
docker run --rm -v "$PWD:/data" cnatrace run --bam /data/sample.bam --fasta /data/hg38.fa --output-dir /data/results/sample
```

## Quick start

```bash
cnatrace run \
  --bam sample.bam \
  --fasta hg38.fa \
  --sample-id sample --assay ChIP --reference hg38 \
  --bin-size 50000 --min-mapq 30 \
  --output-dir results/sample

cnatrace report --profile results/sample/sample.cn_profile.tsv
# open results/sample/sample.report.html in a browser
```

The FASTA must be the assembly the reads were aligned to; it is used for GC correction.
For Hi-C, replace `--bam` with `--cool` (`.cool` or `.mcool`) or `--hic` (Juicer `.hic`).

**The defaults are not a recommendation.** `--min-mapq` defaults to 0, which lets
multi-mapping reads inflate coverage in repeats. Set it; the values used in the paper are
[below](#parameters-used-in-the-paper).

## Input

| Flag | Accepts |
|---|---|
| `--bam` | Coordinate-sorted, indexed BAM: WGS, ChIP-seq, ATAC-seq, GPSeq, RADICL-seq DNA tags |
| `--cool` | Hi-C `.cool` or multi-resolution `.mcool` (the resolution closest to `--bin-size` is used) |
| `--hic` | Juicer `.hic` |
| `--fasta` | Reference FASTA with its `.fai` index |

Hi-C profiles come from raw (unbalanced) cis-contact marginals, read natively; no cooler
or Juicer installation is needed.

The input and the FASTA may name chromosomes differently (`1` or `chr1`, `MT` or `chrM`),
as some Juicer `.hic` files do. The output keeps the names of the input.

CUT&RUN and CUT&Tag are accepted (`--assay CUTRUN`, `--assay CUTTAG`) but their coverage
is dominated by enrichment, and they did not recover copy number reliably in our tests.

## Output

`cnatrace run --output-dir results/sample` writes, with one shared stem:

| File | Content |
|---|---|
| `sample.cn_profile.tsv` | One row per segment: `chrom start end log2_ratio cn_state status` |
| `sample.cn_bins.tsv` | One row per bin: `chrom start end log2_ratio` (GC-corrected) |
| `sample.run_summary.json` | Version, the literal command line, chromosome lengths, GC statistics, runtimes, CN-state counts |
| `sample.run_manifest.tsv` | The same run as one TSV row, for batch bookkeeping |
| `sample.report.html` | Written by `cnatrace report`: interactive, self-contained, works offline |

`status` is `called`, `masked` (inside the `--blacklist` BED) or `nocov` (no coverage). Masked and
no-coverage rows carry `log2_ratio = -5` and `cn_state = -1`; they are not deletions.

## Method

**Counting.** Reads are counted in fixed-width bins. Unmapped, secondary, supplementary,
QC-fail and duplicate-flagged reads are skipped, as are reads below `--min-mapq`.
`--min-bin-depth-fraction` zeroes bins below that fraction of the genome-wide median depth.

**GC correction.** `--gc-method` is chosen from `--assay` unless given:

| Method | Model | Default for |
|---|---|---|
| `loess` | local regression of count on GC content | WGS, ATAC, HiC, ChIP, RADICL, GPSeq, CAGE |
| `modal` | kernel mode of the counts in each GC band | CUTTAG |
| `none` | raw counts | CUTRUN, RNAseq |
| `quantile`, `markov` | experimental | |

For WGS, correction is skipped when the GC–coverage r² is below `--gc-bias-threshold`
(0.3): correcting a bias that is absent only adds noise. The summary records this as
`method_used: none`.

**Normalisation.** log₂ ratios are taken against the genome-wide median bin count.

**Segmentation.** Circular binary segmentation, `--t-threshold 3.0`, `--min-bins 5`.
`--segmenter hmm` is an alternative that assigns bins to `--hmm-states` shared levels.

**Calling.** Each segment gets an integer CN state from its log₂ ratio:

| log₂ ratio | CN state |
|---|---|
| < −1.10 | 0 |
| −1.10 to < −0.40 | 1 |
| −0.40 to 0.30 | 2 |
| > 0.30 to 0.85 | 3 |
| > 0.85 to 1.30 | 4 |
| > 1.30 | 5+ |

The report additionally marks segments at log₂ ≥ 2.0 as ≥ 8 copies.

**Masking.** `--blacklist regions.bed` excludes bins that overlap the BED from GC
correction, median normalisation and segmentation, and draws them blank. `run` applies it
while counting; `segment --blacklist` applies it to an existing `cn_bins.tsv`. The mask
used for the public database, built from diploid tissue profiles as described in the
paper, is in this repository: [`masks/hg38.control_depleted.v3.bed`](masks/hg38.control_depleted.v3.bed)
(123 regions, 281 Mb of the hg38 autosomes).

## Parameters used in the paper

| | Oli-neu case study (mm10) | Public database (hg38) |
|---|---|---|
| Bin size | 25 kb | 50 kb |
| `--min-mapq` | 20 (ATAC-seq: 40; Hi-C: not applicable) | 30 (Hi-C: not applicable) |
| GC correction | LOESS; skipped for WGS at r² < 0.3; none for Hi-C (`--gc-method none`) | LOESS, every assay |
| Segmentation | CBS, t = 3.0, min 5 bins | CBS, t = 3.0, min 5 bins |
| `--min-bin-depth-fraction` | — | 0.2 |
| Mask | — | `hg38.control_depleted.v3.bed` |
| Release | v0.6.5 | v0.7.2-dev (counting, GC correction), v0.8.2 (segmentation, calling) |

A public-database profile is reproduced from its BAM in three steps:

```bash
cnatrace run --bam sample.bam --fasta hg38.fa --sample-id sample --assay ChIP --reference hg38 \
  --bin-size 50000 --min-mapq 30 --min-bin-depth-fraction 0.2 --gc-method loess \
  --t-threshold 3 --min-bins 5 --output-dir results/sample
cd results/sample
cnatrace segment --corrected sample.cn_bins.tsv --blacklist hg38.control_depleted.v3.bed \
  --output sample.seg.tsv --t-threshold 3 --min-bins 5
cnatrace call --segments sample.seg.tsv --output sample.cn_profile.tsv
```

The command was named `cnunify` up to v0.8.2, and that name appears in the result files of
the database (`cnunify_version`, the recorded command line). Copy-number calling in v0.9
is unchanged from v0.8.2; only the name differs.

## The HTML report

```bash
cnatrace report --profile results/sample/sample.cn_profile.tsv     # → sample.report.html
```

The report shows the genome-wide profile (grey bins, segments coloured by CN level, masked
spans in their own track), the share of the genome at each CN level, the run metadata and
the command that produced the run. Zoom, hover and PNG export work offline.

- **Genome.** Chromosome lengths come from the run summary, where `run` records them
  from the BAM header or the matrix. For a profile without its summary, pass
  `--genome hg38 | hg19 | mm10 | mm9`. Without either, the report stops; it does not guess
  the assembly from chromosome names.
- **Bins.** `sample.cn_bins.tsv` beside the profile is picked up automatically and drawn
  under the segments. Without it the report shows segments only.
- **Size.** Each report embeds plotly.js (about 4.7 MB). For a cohort,
  `--plotlyjs directory` writes one `plotly.min.js` beside the reports instead; such a
  report must stay next to that file.
- **Requirements.** `python3` ≥ 3.9 on PATH; Plotly ships inside the binary and unpacks
  once into `$CNATRACE_CACHE_DIR` (else `$XDG_CACHE_HOME`, `~/.cache`, the temp
  directory). `CNATRACE_PYTHON` selects an interpreter. Where there is no Python,
  `--engine rust` draws a static report with the same numbers.

## Other commands

| Command | Purpose |
|---|---|
| `count`, `correct`, `segment`, `call` | The four steps of `run`, one at a time |
| `summarize-runs --results-dir DIR` | Collect every run summary under a directory into one table |
| `compare` | Compare two profiles of the same genome, e.g. two assays of one sample |
| `baf` | WGS only: test CN calls against the allele balance of heterozygous SNPs, and flag copy-neutral LOH |
| `benchmark`, `grid-search`, `hmm-search`, `final-benchmark` | Development: score methods and parameters against a truth profile |

`cnatrace <command> --help` lists every option.

A Nextflow wrapper that runs one sample per task from a samplesheet is in
[`nextflow/`](nextflow/README.md).

## Development

```bash
make ci      # formatting, cargo check, Rust tests, Python tests of the report
```

```
src/main.rs            command line
src/count.rs           read counting (rust-htslib)
src/cool.rs, hic.rs    native .cool/.mcool and .hic readers
src/gc_correct.rs      GC correction
src/mask.rs            BED masks
src/segment.rs         CBS and HMM segmentation
src/call.rs            CN states
src/render_model.rs    what the report draws, computed once
src/report*.rs         report engines; viewer/generate_report.py is the Plotly renderer
src/baf.rs, compare.rs, summarize.rs, benchmark.rs, grid_search.rs
```

Changes per release are in [`CHANGELOG.md`](CHANGELOG.md).

## Licence

The source is open under the [PolyForm Noncommercial License 1.0.0](LICENSE): free to use,
modify and share for any non-commercial purpose, which includes academic and public
research. Commercial use needs a separate licence from EBD Sweden AB.

## Citation

Huang H, Yip WH, Stumberger G, Li S, Gradin K, Bouwman BAM, Agirre E, Carlström K, Aw JTM,
Ang JYJ, Diekmann C, Bartosovic M, Leung D, Castelo-Branco G, Carninci P, Crosetto N, Bienko M,
Kang W.
*CNATrace uncovers hidden karyotypic confounders in cell lines.* bioRxiv 2026.12.01.770423
(2026). doi: [10.64898/2026.12.01.770423](https://www.biorxiv.org/content/10.64898/2026.12.01.770423v1)

The software is archived on Zenodo. This DOI always points to the latest release:
[10.5281/zenodo.24679748](https://doi.org/10.5281/zenodo.24679748).
