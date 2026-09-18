# cnunify — Minimal CNA Detection from Multi-Omics Coverage Tracks

**Pipeline:** `count → GC-correct → segment → call`

Same command works on WGS, ATAC-seq, RNA-seq and other BAM-derived coverage inputs.
For matrix-style assays, both `.hic` and `.cool` / `.mcool` are now handled natively in Rust for raw contact marginal extraction.

## Support status

| Input | Status | Notes |
|---|---|---|
| `.bam` | Supported | Primary path today |
| `.cool` | Supported | Native Rust HDF5-backed reader for 1D marginals |
| `.mcool` | Supported | Native Rust reader; selects closest resolution group |
| `.hic` | Supported | Native Rust parser for raw cis-contact marginals |

The codebase is currently being hardened for paper-quality reproducibility:
- unit tests on core segmentation / calling / IO / benchmark logic
- CLI integration tests
- safer CLI validation
- structured per-sample output for Nextflow / ECS style orchestration
- CI checks for Rust + Python helper scripts

## Install

One self-contained binary, no build, no Python, no root.

**This repository is private until the paper is published**, so the installer needs a
GitHub token with `repo` scope (ask Hao for access):

```bash
export GH_TOKEN=ghp_yourtoken
curl -fsSL -H "Authorization: Bearer $GH_TOKEN" \
     https://raw.githubusercontent.com/EBD-Sweden/CNATrace/main/install.sh | sh
```

With the GitHub CLI logged in (`gh auth login`) you can skip the token plumbing:

```bash
gh api -H 'Accept: application/vnd.github.raw' \
  repos/EBD-Sweden/CNATrace/contents/install.sh | sh
```

Once the repo is public this becomes the plain one-liner, no token:
`curl -fsSL https://raw.githubusercontent.com/EBD-Sweden/CNATrace/main/install.sh | sh`

This downloads a prebuilt `cnunify` to `~/.local/bin` (override with `CNATRACE_INSTALL_DIR`)
and verifies its SHA-256. **Prebuilt binaries are currently x86_64 Linux only**
(glibc ≥ 2.30 — Ubuntu 20.04+, Debian 11+, RHEL/Rocky 9, most HPC clusters).
On arm64 (Apple Silicon, Grace/GB10) build from source — see below. On HPC/older
systems, use the container instead:

```bash
# Docker
docker run --rm -v "$PWD:/data" ghcr.io/ebd-sweden/cnatrace cnunify run --bam /data/sample.bam ...
# Apptainer / Singularity (rootless, for clusters)
apptainer run docker://ghcr.io/ebd-sweden/cnatrace cnunify run --bam sample.bam ...
```

See [`PACKAGING.md`](PACKAGING.md) for the full distribution plan (installer, containers,
release process) and how the results view and public dataset finder are shipped.

## Build from source

Only needed for development. Requires cmake (to build the bundled HDF5) and clang:

```bash
# System deps (Ubuntu/Debian)
sudo apt-get install -y clang libclang-dev cmake libbz2-dev liblzma-dev zlib1g-dev

# No Python is required for the mainline BAM / cool / mcool / hic runtime path.
cargo build --release
# binary at: target/release/cnunify
```

## Usage

### Full pipeline (one shot)
```bash
cnunify run \
  --bam sample.bam \
  --fasta hg38.fa \
  --bin-size 50000 \
  --output sample_cn.tsv
```

### Orchestration-friendly per-sample output directory
```bash
cnunify run \
  --bam sample.bam \
  --fasta hg38.fa \
  --bin-size 50000 \
  --sample-id K562_WGS \
  --assay WGS \
  --reference hg38 \
  --output-dir results/K562_WGS
```

This writes:
- `results/K562_WGS/K562_WGS.cn_profile.tsv`
- `results/K562_WGS/run_manifest.tsv`
- `results/K562_WGS/run_summary.json`

`run_summary.json` includes machine-readable batch metadata like:
- total runtime
- per-stage runtimes (`count`, `correct`, `segment`, `call`)
- CN-state bucket counts (`cn_state_0` … `cn_state_5_plus`)

### Aggregate many run summaries after a batch sweep
```bash
cnunify summarize-runs \
  --results-dir results \
  --output results/run_summaries.tsv
```

This scans for nested `run_summary.json` files and writes a combined TSV (or JSON with `--format json`).

### `.cool` input
```bash
cnunify run \
  --cool sample.cool \
  --fasta hg38.fa \
  --bin-size 50000 \
  --output sample_cn.tsv
```

### `.hic` input
```bash
cnunify run \
  --hic sample.hic \
  --fasta hg38.fa \
  --bin-size 50000 \
  --output sample_cn.tsv
```

### Step by step
```bash
cnunify count   --bam sample.bam --bin-size 50000 --output counts.tsv
cnunify correct --counts counts.tsv --fasta hg38.fa --output corrected.tsv
cnunify segment --corrected corrected.tsv --output segments.tsv
cnunify call    --segments segments.tsv --output cn_profile.tsv
```

## Output format

```text
chrom  start      end        log2_ratio  cn_state
chr1   0          12500000   0.010       2
chr1   12500000   34000000   0.550       3
chr1   34000000   35500000   -0.980      1
```

## GC correction methods

`--gc-method` normalises coverage before segmentation. Omit it and cnunify
auto-selects per `--assay`:

| method | what it models | notes |
|---|---|---|
| `loess` | local regression of count on **GC content** | the default for WGS, ATAC, Hi-C, ChIP, RADICL, GPSeq, CAGE |
| `modal` | kernel **mode** of counts per GC band | default for CUT&TAG; the mode resists amplified outliers that would drag a mean |
| `none` | nothing — raw counts | default for CUT&RUN and RNA-seq, where coverage is driven by enrichment/expression rather than GC |
| `quantile` | quantile-normalises each GC bucket to the genome-wide distribution | experimental |
| `markov` | expected count from a k-mer **sequence** model (richer than GC%) | experimental |

Every method divides the bin's own count by a modelled background, so **per-bin
resolution is preserved**: `cn_bins.tsv` always carries real per-bin signal.

For WGS, correction is skipped automatically when the GC–coverage r² is below
`--gc-bias-threshold` (default 0.3), because correcting an absent bias only adds
noise. The run summary records this as `method_used: none` with
`gc_skipped_due_to_weak_bias: true`.

> **`hmm` is not a GC-correction method** and was removed from `--gc-method` in
> v0.6.8. It normalised each bin by its own fitted *depth state* — and since a run
> of elevated depth is exactly what an amplification looks like, it removed the
> copy-number signal it was supposed to preserve (~8% of the chr5/chr15 amplitude
> survived on a test ChIP sample). The model is useful, but as a **segmenter**:
> see `--segmenter hmm` below.

## Segmentation

`--segmenter` chooses how corrected bins are grouped into segments. Both run
*after* GC correction.

| | `cbs` (default) | `hmm` |
|---|---|---|
| method | recursively tests for the single best split (circular binary segmentation) | assigns every bin to one of `--hmm-states` global levels with sticky transitions, then merges runs |
| levels | decided locally per split | shared genome-wide, so the same log2 level is labelled consistently |
| knobs | `--t-threshold` (3.0), `--min-bins` (5) — same for every assay | `--hmm-states` (6), `--hmm-iters` (20), `--hmm-self-trans` (0.999) |
| behaviour | conservative — fewer, longer segments | more granular; raise `--hmm-self-trans` for longer segments (it saturates near 0.999) |

On a test ChIP sample: CBS 346 segments, HMM 1 413. Both retain the amplification
(HMM ~93% of the CBS amplitude); they differ in granularity, not in whether the
signal survives.

```bash
cnunify run --bam sample.bam --fasta mm10.fa --assay ChIP \
  --gc-method loess --segmenter hmm --output-dir results/sample
```

## CN state thresholds (CNVkit defaults)

| log2 ratio | CN state |
|---|---|
| < −1.10 | 0 (homozygous deletion) |
| < −0.40 | 1 (het deletion) |
| ≤ 0.30 | 2 (diploid) |
| ≤ 0.85 | 3 (single gain) |
| ≤ 1.30 | 4 (two-copy gain) |
| > 1.30 | 5+ (amplification) |

## BAF allele-imbalance QC (optional, WGS only)

Coverage alone cannot tell a real amplification from a coverage artifact, and it
is blind to copy-neutral loss-of-heterozygosity (LOH — total copies still 2 but
one parental allele lost). The `baf` subcommand adds that orthogonal signal from
germline heterozygous SNP allele depths, and refines the CN calls:

```bash
# 1. Extract this sample's own het SNP allele depths from a VCF:
bcftools query -i 'GT="het"' -f '%CHROM\t%POS\t[%AD]\n' sample.vcf.gz > sample.het.tsv

# 2. Combine with the cnunify CN profile:
cnunify baf \
  --snps sample.het.tsv \
  --cn-profile results/sample/sample.cn_profile.tsv \
  --output results/sample/sample.baf_calls.tsv
```

For each CN segment it computes **f030** (the fraction of het SNPs whose B-allele
frequency lies more than 0.30 from 0.5, i.e. clearly allele-imbalanced),
z-scores it against a diploid baseline (CN=2 segments of `--baseline-chrom`,
default `chr15`), and emits a `combined_call`:

| CN state | allele balance | combined_call | meaning |
|---|---|---|---|
| ≥4 | imbalanced | `HIGH_CONF_AMP` | real amplification (coverage + allele skew agree) |
| ≥4 | balanced | `ARTIFACT_OR_CN3` | coverage gain not backed by allele skew — likely artifact / CN3 |
| 2 | imbalanced | `LOH_COPYNEUTRAL` | copy-neutral LOH the depth signal misses |
| 2 | balanced | `DIPLOID` | normal |

WGS only: in enrichment assays (ATAC/ChIP/CUT&*) allele balance reflects
allele-specific regulation, not copy number, so BAF is not a valid CN signal there.
Key flags: `--min-depth` (3), `--imbalance` (0.30), `--z-threshold` (3.0),
`--baseline-chrom` (chr15), `--min-snps-per-segment` (10).

## HTML Report

After a run, generate an interactive self-contained HTML report:

```bash
cnunify report --profile results/SAMPLE/SAMPLE.cn_profile.tsv
# → results/SAMPLE/SAMPLE.report.html   (or pass --output <path>)
```

If `SAMPLE.cn_bins.tsv` and `run_summary.json` exist alongside the profile, they are picked up automatically.

**Genome.** The assembly comes from `run_summary.json` (`reference`), which `cnunify run`
writes — so on the normal path there is nothing to pass. For a profile that arrived without
its summary, give it explicitly:

```bash
cnunify report --profile SAMPLE.cn_profile.tsv --genome mm10    # mm10 | mm9 | hg38 | hg19
```

Runs from v0.7.1 onward record the chromosome lengths they used in `run_summary.json`
(`chrom_lengths`, from the BAM header or the cooler `chroms` table), and the report
prefers those over any assembly name — exact for any genome, including ones with no
built-in size table. The name is kept as a label.

Without recorded lengths, a named build is looked up (hg38, hg19, mm10, mm9). Without
either, the report **stops** rather than guess. It is not inferred from chromosome
names: rat has chr1–20 and would read as human, and a wrong assembly produces a
plausible-looking but wrong figure — on a real mm10 sample, rendering it as human moved
CN=2 from 54.7% to 48.3% and left 11.7% of the plot blank. Only human and mouse are
supported; a declared assembly the coordinates do not fit is flagged in the report.

**Bin-level detail.** `cnunify run` writes `<sample>.cn_bins.tsv` by default and the report
picks it up automatically, giving the per-bin scatter under the segment calls. Pass
`--no-output-bins` to skip it — the report then shows segments only, without saying so.

**File size.** Each report embeds plotly.js (~4.7 MB) so it works offline and survives being
sent on its own. For a whole cohort in one directory, `--plotlyjs directory` writes
`plotly.min.js` once beside the reports and shrinks each to ~34 kB — 50 samples go from
~235 MB to ~7 MB. A report moved away from that file renders blank, so keep `embed` (the
default) for anything you send onward.

**Cache location.** The engine unpacks to `$CNUNIFY_CACHE_DIR`, else `$XDG_CACHE_HOME`, else
`~/.cache`, else the temp dir — whichever is writable first. Set `CNUNIFY_CACHE_DIR` on a
cluster with a read-only home. The directory name includes a fingerprint of the bundled
script, so upgrading cnunify always re-unpacks rather than reusing an older renderer.

**Engine.** `cnunify report` renders with **Plotly**, the renderer behind every validated
report (WebGL bin + segment layers, legend toggles, 3x PNG export, CN distribution bar).
Plotly 6.6.0 — which bundles plotly.js v3.4.0 — **ships inside the binary**; the only
runtime requirement is `python3 >= 3.9` on PATH. Nothing is installed system-wide, no venv,
no pip, no network. On first use it unpacks into the cache directory (about 2 s); later runs
take ~1.8 s. Point `CNUNIFY_PYTHON` at a specific interpreter if needed.

The output is one self-contained HTML file (~15 MB for a 25 kb WGS profile, Plotly.js
inlined) that works offline. See `--plotlyjs directory` above to share one copy of
plotly.js across a directory of reports.

For a machine with no `python3`, `--engine rust` renders a canvas report. It has fewer
features — a static plot, so no zoom, hover, legend toggles or PNG export — so prefer the
default when comparing against existing reports. The CN numbers are identical.

Size is driven by the per-bin data, not the engine; Plotly adds a fixed ~4.7 MB for
plotly.js on top:

| profile | `--engine rust` | default (Plotly) |
|---|---|---|
| 105 segments, no `cn_bins.tsv` | 17 kB | 4.8 MB |
| 109,268 bins / 1,283 segments (25 kb WGS) | 3.7 MB | 14.4 MB |

(An earlier version of this section claimed ~100–200 kB for the canvas report; that holds
only for a profile with no bin-level data.)

**Reading it:** points on a flat line at **log2 = -5** are **no-coverage bins, not
deletions** — assembly N-gaps, repeats where `--min-mapq` removed every read, and absent
chromosomes (on `bicro-CD16`, 7,669 of 109,032 bins, 3,666 of them chrY).

### What it shows

| Panel | Description |
|---|---|
| **Genome-wide CN profile** | Interactive Plotly scatter — bins (grey dots) + CBS segments (colored lines). Zoom/pan, hover tooltips showing chrom, position, log₂ ratio and CN state. PNG export (3× scale) via toolbar. |
| **Genome coverage by CN state** | Length-weighted horizontal bar showing % of reference genome in each CN class. |
| **Run metadata** | Assay, reference, bin size, GC correction details, runtime. |
| **Run command** | Reconstructed `cnunify run` command for reproducibility. |

### Segment color coding

Segment colors match the CN distribution bar panel exactly:

| Color | Hex | CN state |
|---|---|---|
| Grey | `#9ca3af` | CN=2 Normal |
| Light blue | `#93c5fd` | CN=1 Deletion |
| Dark blue | `#1d4ed8` | CN=0 Hom. deletion |
| Salmon | `#f87171` | CN=3–4 Gain |
| Dark red | `#b91c1c` | CN≥5 Amplification |

Use the **Bins** / **Segments** legend toggles (top-right of plot) to show/hide each layer. A color swatch legend is shown below the plot.

### Species detection

Mouse genomes (mm9/mm10/GRCm) are detected automatically from `run_summary.json` → correct chromosome set and sizes are used for both the genome plot and CN distribution bar.

## Validation plan

1. **Round 1** — Run on WGS BAMs, compare to CNVkit ground truth
2. **Round 2** — Run same command on ATAC-seq / Hi-C / RNA-contact / RNA-seq BAMs
3. **Round 3** — Add corrections only where data shows a specific problem

## Development checks

```bash
make ci
```

This runs:
- Python syntax checks for helper/viewer scripts
- Rust formatting / check / tests
- Python unit tests for format extraction helpers

## Architecture

```text
src/
├── main.rs             CLI (run / count / correct / segment / call / benchmark)
├── io.rs               Shared types + TSV I/O
├── count.rs            Step 1 — read counting per bin (rust-htslib)
├── gc_correct.rs       Step 2 — GC correction methods + shared utilities
├── segment.rs          Step 3 — deterministic CBS segmentation
├── call.rs             Step 4 — discrete CN state assignment
├── benchmark.rs        Bin-level benchmark metrics
├── grid_search.rs      Parameter sweeps
└── final_benchmark.rs  Best-params evaluation vs external truth

scripts/
└── extract_counts.py   Legacy/helper extraction utilities (not used by the native cool/hic mainline)
```
