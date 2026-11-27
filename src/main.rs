use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::Result;
use clap::{Parser, Subcommand};

mod baf;
mod benchmark;
mod call;
mod compare;
mod cool;
mod count;
mod final_benchmark;
mod gc_correct;
mod genome;
mod grid_search;
mod hic;
mod io;
mod mask;
mod render_model;
mod report;
mod report_plotly;
mod segment;
mod summarize;

use gc_correct::GcMethod;
use io::RunSummary;

/// CBS defaults: (t_threshold, min_bins) = (3.0, 5) for every assay.
///
/// v0.6.5 made these assay-specific — ATAC/ChIP/CUTRUN (4.0, 8), CUTTAG (3.5, 6) —
/// on the B1 ablation. Revisited in v0.6.8 against the noise floor: six ATAC
/// replicates run with identical parameters span r = 0.777–0.821 (SD 0.016), while
/// the ablation's gains were Δr = +0.022 (ATAC), +0.029 (CUTRUN), +0.005 (CUTTAG),
/// each from a single sample. So the accuracy gain sits inside replicate variance,
/// while the cost was a 2.4–2.7x change in segment count that silently broke
/// reproduction of every published ATAC/ChIP/CUT&* result.
///
/// RMSE did improve more consistently (−0.054 to −0.097), so the stricter values
/// are a reasonable choice for suppressing spurious breakpoints on sparse assays —
/// they are just not a measurable accuracy win, and not worth making the default.
/// Pass --t-threshold 4.0 --min-bins 8 explicitly to get the old v0.6.5 behaviour.
fn auto_cbs_for_assay(_assay: Option<&str>) -> (f64, usize) {
    (3.0, 5)
}

fn ensure_positive_bin_size(bin_size: u64) -> Result<()> {
    anyhow::ensure!(bin_size > 0, "--bin-size must be > 0");
    Ok(())
}

fn ensure_file_exists(path: &str, label: &str) -> Result<()> {
    anyhow::ensure!(Path::new(path).exists(), "{label} file not found: {path}");
    Ok(())
}

fn infer_sample_id(input_path: &str) -> String {
    let path = Path::new(input_path);
    let file_name = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or(input_path);

    if let Some(stripped) = file_name.strip_suffix(".sorted.bam") {
        return stripped.to_string();
    }
    if let Some(stripped) = file_name.strip_suffix(".bam") {
        return stripped.to_string();
    }
    if let Some(stripped) = file_name.strip_suffix(".mcool") {
        return stripped.to_string();
    }
    if let Some(stripped) = file_name.strip_suffix(".cool") {
        return stripped.to_string();
    }
    if let Some(stripped) = file_name.strip_suffix(".hic") {
        return stripped.to_string();
    }

    path.file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("sample")
        .to_string()
}

/// The invocation, quoted so it can be pasted back into a shell.
///
/// Only args needing it are quoted, so the common case stays readable. Paths with
/// spaces and glob characters are the ones that matter — an unquoted replay of
/// those silently runs against different inputs.
/// `<stem>.run_summary.json` beside the given file, which is where `report` looks.
///
/// `segment` cannot know what the eventual profile will be called, so it names the
/// summary after its own output. Following the documented recipe — `segment --output
/// X.seg.tsv` then `call --output X.cn_profile.tsv` — puts the two beside each other
/// with the same stem, which is what `report` resolves.
fn summary_path_for(output: &str) -> std::path::PathBuf {
    let p = std::path::Path::new(output);
    let dir = p.parent().unwrap_or_else(|| std::path::Path::new("."));
    // Strip compound extensions (`X.seg.tsv`, `X.cn_profile.tsv`) down to the sample stem
    // so a re-segmentation lands on the same name the original run used.
    let mut stem = p.file_name().and_then(|f| f.to_str()).unwrap_or("out");
    for suffix in [
        ".seg.tsv",
        ".segments.tsv",
        ".cn_profile.tsv",
        ".cn_bins.tsv",
        ".tsv",
    ] {
        if let Some(base) = stem.strip_suffix(suffix) {
            stem = base;
            break;
        }
    }
    dir.join(format!("{stem}.run_summary.json"))
}

/// The summary belonging to a `cn_bins.tsv`, if one sits beside it.
///
/// Read leniently and on a best-effort basis: this is provenance, so a summary that
/// cannot be parsed must not fail the segmentation the user actually asked for.
fn carry_forward_summary(corrected: &str) -> Option<io::RunSummary> {
    let path = summary_path_for(corrected);
    let candidates = [
        path.clone(),
        path.parent()
            .unwrap_or_else(|| std::path::Path::new("."))
            .join("run_summary.json"),
    ];
    for c in candidates {
        if let Ok(text) = std::fs::read_to_string(&c) {
            if let Ok(s) = serde_json::from_str::<io::RunSummary>(&text) {
                return Some(s);
            }
        }
    }
    None
}

fn shell_quoted_argv() -> String {
    std::env::args()
        .map(|a| {
            if !a.is_empty()
                && a.chars()
                    .all(|c| c.is_ascii_alphanumeric() || "-_=/.,:+@".contains(c))
            {
                a
            } else {
                format!("'{}'", a.replace('\'', r"'\''"))
            }
        })
        .collect::<Vec<_>>()
        .join(" ")
}

fn resolve_run_outputs(
    input_path: &str,
    sample_id: Option<&str>,
    output: Option<&str>,
    output_dir: Option<&str>,
) -> Result<(String, PathBuf, Option<PathBuf>, Option<PathBuf>)> {
    anyhow::ensure!(
        output.is_some() ^ output_dir.is_some(),
        "Provide exactly one of --output or --output-dir"
    );

    let sample_id = sample_id
        .map(|s| s.to_string())
        .unwrap_or_else(|| infer_sample_id(input_path));

    if let Some(output) = output {
        // --output used to write neither a manifest nor a summary, so `cnatrace
        // report` had no metadata, no run command, and no reference — which made
        // it lay mouse samples out on human chromosomes. Write both next to the
        // profile so --output and --output-dir produce the same evidence.
        let profile_path = PathBuf::from(output);
        let dir = profile_path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .map(PathBuf::from)
            .unwrap_or_else(|| PathBuf::from("."));
        // Name them after the profile, not the directory: --output mode may put
        // several samples side by side in one directory.
        let stem = profile_path
            .file_name()
            .map(|s| s.to_string_lossy().to_string())
            .map(|n| {
                n.strip_suffix(".cn_profile.tsv")
                    .map(str::to_string)
                    .unwrap_or_else(|| n.strip_suffix(".tsv").unwrap_or(&n).to_string())
            })
            .unwrap_or_else(|| sample_id.clone());
        return Ok((
            sample_id,
            profile_path,
            Some(dir.join(format!("{stem}.run_manifest.tsv"))),
            Some(dir.join(format!("{stem}.run_summary.json"))),
        ));
    }

    let dir = PathBuf::from(output_dir.unwrap());
    std::fs::create_dir_all(&dir)?;

    let profile_path = dir.join(format!("{sample_id}.cn_profile.tsv"));
    // Named after the sample, like the profile and bins beside them. They used to
    // be bare `run_manifest.tsv` / `run_summary.json`, so a second run into the same
    // directory silently replaced the first's — leaving the earlier profile to be
    // reported against another sample's metadata, and (since v0.7.1) another
    // sample's chromosome lengths. Two samples of the same genome collided with no
    // warning at all.
    let manifest_path = dir.join(format!("{sample_id}.run_manifest.tsv"));
    let summary_path = dir.join(format!("{sample_id}.run_summary.json"));

    Ok((
        sample_id,
        profile_path,
        Some(manifest_path),
        Some(summary_path),
    ))
}

fn cn_state_histogram(calls: &[io::CnCall]) -> [usize; 6] {
    let mut hist = [0usize; 6];
    for call in calls {
        let idx = match call.cn_state {
            i32::MIN..=0 => 0,
            1 => 1,
            2 => 2,
            3 => 3,
            4 => 4,
            _ => 5,
        };
        hist[idx] += 1;
    }
    hist
}

/// Unified CNA detection from multi-omics coverage inputs.
/// Pipeline: count → GC-correct → segment → call
#[derive(Parser)]
#[command(name = "cnatrace", version, about)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
enum Commands {
    /// Run the full pipeline in one shot
    Run {
        /// BAM file (WGS, ATAC-seq, ChIP-seq, RNA-seq)
        #[arg(long)]
        bam: Option<String>,
        /// Hi-C .cool or .mcool contact matrix
        #[arg(long)]
        cool: Option<String>,
        /// Hi-C .hic (Juicer) contact matrix
        #[arg(long)]
        hic: Option<String>,
        /// Reference FASTA. Required for all methods except 'none'.
        #[arg(long)]
        fasta: Option<String>,
        #[arg(long, default_value = "50000")]
        bin_size: u64,
        /// Direct output profile path
        #[arg(long)]
        output: Option<String>,
        /// Per-sample output directory. When used, cnatrace writes:
        ///   <dir>/<sample_id>.cn_profile.tsv
        ///   <dir>/run_manifest.tsv
        ///   <dir>/run_summary.json
        #[arg(long)]
        output_dir: Option<String>,
        /// Optional sample identifier. If omitted, inferred from input filename.
        #[arg(long)]
        sample_id: Option<String>,
        /// Optional assay label for manifest/summary metadata (e.g. WGS, ATAC, HiC).
        #[arg(long)]
        assay: Option<String>,
        /// Optional reference label for manifest/summary metadata (e.g. hg38, mm10).
        #[arg(long)]
        reference: Option<String>,
        /// GC bias correction method: none | loess | modal | quantile | markov
        /// If omitted, auto-selects based on --assay: loess
        /// (WGS/ATAC/HiC/ChIP/RADICL/GPSeq/CAGE), modal (CUTTAG),
        /// none (CUTRUN/RNAseq). 'quantile' and 'markov' are experimental.
        /// For HMM, see --segmenter hmm — it is a segmenter, not a GC correction.
        #[arg(long)]
        gc_method: Option<String>,
        /// Skip GC correction when GC–log(coverage) r² is below this threshold.
        /// Default 0.3 for WGS (skip when bias is absent — improves r by ~0.045).
        /// Non-WGS assays always apply correction regardless of this value.
        /// Ignored when --gc-method is none.
        #[arg(long, default_value = "0.3")]
        gc_bias_threshold: f64,
        /// Minimum BAM mapping quality. 0 = no filter. Set to 40 to mirror the
        /// Wenjing/OLINE pipeline (sambamba mapping_quality>=40). Ignored for
        /// --cool / --hic inputs.
        #[arg(long, default_value = "0")]
        min_mapq: u8,
        /// Cut a segment wherever this many consecutive bins are masked or have no
        /// coverage. Shorter runs stay inside their segment, as do depth-floored bins
        /// at any run length.
        ///
        /// 0 disables cutting and restores the pre-v0.8.0 behaviour, where a segment
        /// spanned any excluded region and counted it at its own copy number. Use it
        /// only to reproduce numbers from an earlier release.
        #[arg(long, default_value = "10")]
        min_gap_bins: usize,
        /// BED of regions that are not evidence: bins overlapping them are excluded
        /// from the GC fit and from segmentation, and reported as "masked" in their
        /// own coverage bucket rather than as a copy-number call.
        ///
        /// Applied at count time, so it also keeps those bins out of the depth median.
        /// Pass the same BED to `segment --blacklist` to mask an existing result from
        /// its retained cn_bins.tsv instead, with no BAM.
        #[arg(long)]
        blacklist: Option<String>,
        /// C3: zero out bins whose depth is below this fraction of the genome-wide
        /// median depth. Removes centromeric / satellite-repeat noise.
        /// Default 0.0 = disabled. Use 0.2 to remove the bottom 6.5% of mm10 bins.
        #[arg(long, default_value = "0.0")]
        min_bin_depth_fraction: f64,
        /// A3: path to a BED file of enrichment peaks (e.g. called by MACS3/SEACR).
        /// Peak-overlapping bins are excluded from the GC regression fit but their
        /// counts are kept intact — the GC model learned from background bins is
        /// applied to peak bins too. Reduces enrichment-driven GC distortion for
        /// IP-based assays (CUT&Tag, CUT&RUN, ChIP). Requires --fasta.
        #[arg(long)]
        peaks: Option<String>,
        /// CBS t-statistic threshold for splitting segments. Default 3.0 for every
        /// assay. For sparse enrichment assays (ATAC/ChIP/CUT&*) 4.0 with
        /// --min-bins 8 yields fewer spurious breakpoints, at no measurable
        /// accuracy cost — opt in explicitly if you want that.
        #[arg(long)]
        t_threshold: Option<f64>,
        /// Minimum bins per segment; splits creating smaller segments are rejected.
        /// Default 5 for every assay. See --t-threshold for the sparse-assay note.
        #[arg(long)]
        min_bins: Option<usize>,
        /// Segmentation algorithm: cbs (default) | hmm.
        /// cbs recursively tests for the best split; hmm assigns every bin to one
        /// of --hmm-states global levels with sticky transitions and merges runs.
        /// Both run *after* GC correction — the HMM is a segmenter, not a
        /// GC-correction method.
        #[arg(long, default_value = "cbs", value_parser = ["cbs", "hmm"])]
        segmenter: String,
        /// Number of HMM levels (--segmenter hmm only).
        #[arg(long, default_value = "6")]
        hmm_states: usize,
        /// HMM Baum-Welch iterations (--segmenter hmm only).
        #[arg(long, default_value = "20")]
        hmm_iters: usize,
        /// HMM self-transition probability — higher = longer, smoother segments.
        /// Saturates around 0.999, which is also where amplification amplitude is
        /// best preserved (--segmenter hmm only).
        #[arg(long, default_value = "0.999")]
        hmm_self_trans: f64,
        /// Accepted for compatibility; per-bin output is on by default since
        /// v0.7.1. Use --no-output-bins to turn it off.
        #[arg(long)]
        output_bins: bool,
        /// Skip <sample_id>.cn_bins.tsv, the per-bin GC-corrected log2 ratios.
        ///
        /// Bins are written by default because the report's bin-level scatter is the
        /// layer that shows what the segments were drawn from, and a report rendered
        /// without it silently loses that track. The cost is real but bounded: 4.6 MB
        /// for a 25 kb WGS sample (109,268 bins). Turn it off for large sweeps where
        /// only the segment calls matter.
        #[arg(long)]
        no_output_bins: bool,
    },

    /// Step 1 – count reads per genomic bin
    Count {
        #[arg(long)]
        bam: String,
        #[arg(long, default_value = "50000")]
        bin_size: u64,
        #[arg(long)]
        output: String,
        /// Minimum BAM mapping quality. 0 = no filter.
        #[arg(long, default_value = "0")]
        min_mapq: u8,
        /// C2: ENCODE blacklist BED. Bins overlapping blacklisted regions are zeroed.
        #[arg(long)]
        blacklist: Option<String>,
        /// C3: zero bins below this fraction of genome-wide median depth.
        /// Default 0.0 = disabled. Use 0.2 for centromere/satellite noise removal.
        #[arg(long, default_value = "0.0")]
        min_bin_depth_fraction: f64,
    },

    /// Step 2 – GC-correct counts and produce log2 ratios
    Correct {
        #[arg(long)]
        counts: String,
        /// Required for all methods except 'none'
        #[arg(long)]
        fasta: Option<String>,
        #[arg(long)]
        output: String,
        #[arg(long, default_value = "loess")]
        gc_method: String,
        /// Skip GC correction when GC–log(coverage) r² is below this threshold.
        /// Default 0.0 = always apply. Ignored when --gc-method is none.
        #[arg(long, default_value = "0.0")]
        gc_bias_threshold: f64,
    },

    /// Step 3 – CBS segmentation on corrected log2 ratios
    Segment {
        #[arg(long)]
        corrected: String,
        #[arg(long)]
        output: String,
        /// B1: CBS t-statistic threshold. Splits below this are not made.
        /// Default 3.0 (WGS). Use 4.0+ for sparse assays (ATAC/ChIP) to reduce
        /// over-segmentation at low coverage.
        #[arg(long, default_value = "3.0")]
        t_threshold: f64,
        /// B1: minimum bins per segment. Splits that would create a segment
        /// smaller than this are rejected. Default 5.
        #[arg(long, default_value = "5")]
        min_bins: usize,
        /// Segmentation algorithm: cbs (default) | hmm.
        #[arg(long, default_value = "cbs", value_parser = ["cbs", "hmm"])]
        segmenter: String,
        /// Number of HMM levels (--segmenter hmm only).
        #[arg(long, default_value = "6")]
        hmm_states: usize,
        /// HMM Baum-Welch iterations (--segmenter hmm only).
        #[arg(long, default_value = "20")]
        hmm_iters: usize,
        /// HMM self-transition probability — higher = longer, smoother segments.
        /// Saturates around 0.999, which is also where amplification amplitude is
        /// best preserved (--segmenter hmm only).
        #[arg(long, default_value = "0.999")]
        hmm_self_trans: f64,
        /// BED of regions that are not evidence: bins overlapping them are excluded
        /// from segmentation and reported as "masked", in their own coverage bucket.
        ///
        /// Applying the mask here rather than at count time is what lets an existing
        /// result be re-segmented from its retained cn_bins.tsv, with no BAM. The
        /// median was fitted upstream with those bins included; measured on 40 runs
        /// that shifts the median log2 by ~0.01.
        #[arg(long)]
        blacklist: Option<String>,
        /// Cut a segment wherever this many consecutive bins are masked or have no
        /// coverage. Shorter runs stay inside their segment, as do depth-floored bins
        /// at any run length.
        ///
        /// 0 disables cutting and restores the pre-v0.8.0 behaviour, where a segment
        /// spanned any excluded region and counted it at its own copy number. Use it
        /// only to reproduce numbers from an earlier release.
        #[arg(long, default_value = "10")]
        min_gap_bins: usize,
    },

    /// Step 4 – assign discrete CN states to segments
    Call {
        #[arg(long)]
        segments: String,
        #[arg(long)]
        output: String,
    },

    /// Benchmark all GC correction methods on a BAM and compare to a ground-truth CN profile
    Benchmark {
        #[arg(long)]
        bam: String,
        #[arg(long)]
        fasta: String,
        #[arg(long, default_value = "50000")]
        bin_size: u64,
        /// Ground-truth CN profile TSV (e.g. from WGS run or CNVkit)
        #[arg(long)]
        truth: String,
        /// Output directory for per-method results + summary TSV
        #[arg(long)]
        outdir: String,
        /// Minimum BAM mapping quality. 0 = no filter.
        #[arg(long, default_value = "0")]
        min_mapq: u8,
    },

    /// Final benchmark: run each method with its grid-search best params vs external truth
    FinalBenchmark {
        #[arg(long)]
        bam: String,
        #[arg(long)]
        fasta: String,
        #[arg(long, default_value = "50000")]
        bin_size: u64,
        /// External ground-truth CN profile (e.g. SNP array)
        #[arg(long)]
        truth: String,
        /// grid_best.tsv from a prior grid-search run
        #[arg(long)]
        grid_best: String,
        /// Output directory
        #[arg(long)]
        outdir: String,
        /// Minimum BAM mapping quality. 0 = no filter.
        #[arg(long, default_value = "0")]
        min_mapq: u8,
    },

    /// Deep grid search over HMM hyperparameters only
    HmmSearch {
        #[arg(long)]
        bam: String,
        #[arg(long)]
        fasta: String,
        #[arg(long, default_value = "50000")]
        bin_size: u64,
        #[arg(long)]
        truth: String,
        #[arg(long)]
        outdir: String,
        /// Minimum BAM mapping quality. 0 = no filter.
        #[arg(long, default_value = "0")]
        min_mapq: u8,
    },

    /// Grid-search hyperparameters for all GC correction methods
    GridSearch {
        #[arg(long)]
        bam: String,
        #[arg(long)]
        fasta: String,
        #[arg(long, default_value = "50000")]
        bin_size: u64,
        /// Ground-truth CN profile TSV (cross-assay: e.g. WGS profile for an ATAC BAM)
        #[arg(long)]
        truth: String,
        /// Output directory for grid_summary.tsv + grid_best.tsv
        #[arg(long)]
        outdir: String,
        /// Minimum BAM mapping quality. 0 = no filter.
        #[arg(long, default_value = "0")]
        min_mapq: u8,
    },

    /// Compare two cn_profile.tsv files for cross-modality CN consistency.
    Compare {
        /// First cn_profile.tsv (any modality: WGS, Hi-C, ATAC, …).
        #[arg(long)]
        profile_a: String,
        /// Second cn_profile.tsv (any modality).
        #[arg(long)]
        profile_b: String,
        /// Rebin resolution in bp for comparison (default 1 Mb).
        #[arg(long, default_value = "1000000")]
        bin_size: u64,
        /// Optional TSV output path for per-chromosome metrics.
        #[arg(long)]
        output: Option<String>,
    },

    /// Aggregate per-sample run_summary.json files from a results tree.
    SummarizeRuns {
        #[arg(long)]
        results_dir: String,
        /// Optional output path. Defaults to <results_dir>/run_summaries.tsv
        #[arg(long)]
        output: Option<String>,
        /// Output format: tsv | json
        #[arg(long, default_value = "tsv")]
        format: String,
    },

    /// BAF allele-imbalance QC on a WGS CN profile (opt-in). Uses germline het
    /// SNP allele depths to separate real amplifications (CN≥4 + allele skew)
    /// from coverage artifacts, and to flag copy-neutral LOH the depth signal
    /// misses. WGS only — allele balance in enrichment assays reflects
    /// regulation, not copy number.
    Baf {
        /// Het-SNP allele-depth TSV: columns `chrom pos ref_ad alt_ad`
        /// (or `chrom pos ref,alt`). Generate with e.g.
        ///   bcftools query -i 'GT="het"' -f '%CHROM\t%POS\t[%AD]\n' sample.vcf.gz
        #[arg(long)]
        snps: String,
        /// cn_profile.tsv from `cnatrace run` for the same sample.
        #[arg(long)]
        cn_profile: String,
        /// Output TSV of per-segment BAF calls.
        #[arg(long)]
        output: String,
        /// Minimum total allele depth for a SNP to be used. Default 3.
        #[arg(long, default_value = "3")]
        min_depth: u32,
        /// |BAF − 0.5| above which a SNP counts as imbalanced (f030). Default 0.30.
        #[arg(long, default_value = "0.30")]
        imbalance: f64,
        /// |z| above which a segment's f030 is called IMBALANCED/LOW_BAF. Default 3.0.
        #[arg(long, default_value = "3.0")]
        z_threshold: f64,
        /// Chromosome whose CN=2 segments set the diploid f030 baseline. Default chr15.
        #[arg(long, default_value = "chr15")]
        baseline_chrom: String,
        /// Minimum het SNPs in a segment before its BAF is judged. Default 10.
        #[arg(long, default_value = "10")]
        min_snps_per_segment: usize,
    },

    /// Generate a self-contained interactive HTML report from a cn_profile.tsv.
    /// Reads the profile (and cn_bins.tsv / run_summary.json if present alongside it)
    /// and writes one self-contained offline HTML file.
    ///
    /// Uses the Plotly engine bundled inside this binary — the renderer behind every
    /// validated report. It needs only python3 >= 3.9 on PATH; Plotly itself ships in
    /// the binary, so there is nothing to install and no network access.
    Report {
        /// cn_profile.tsv produced by `cnatrace run`.
        #[arg(long)]
        profile: String,
        /// Output HTML path. Default: <dir>/<sample>.report.html next to the profile.
        #[arg(long)]
        output: Option<String>,
        /// Rendering engine. "plotly" (default) is the validated Python renderer.
        /// "rust" is the Plotly-free fallback for machines with no python3 — it is
        /// smaller but has fewer features, so prefer plotly when comparing to
        /// existing reports.
        #[arg(long, default_value = "plotly", value_parser = ["plotly", "rust"])]
        engine: String,
        /// Reference assembly: mm10/mm9 or hg38/hg19. Normally unnecessary —
        /// `cnatrace run` records it in run_summary.json and the report reads it
        /// from there. Supply it only for a profile separated from its summary;
        /// without either, the report stops rather than guess the assembly.
        #[arg(long)]
        genome: Option<String>,
        /// How plotly.js is delivered. "embed" (default) makes each report a
        /// single self-contained file that works offline and survives being sent
        /// on its own. "directory" writes plotly.min.js once beside the reports
        /// and shrinks each one by ~4.7 MB — worthwhile for a whole cohort in one
        /// folder, but a report moved away from that file renders blank. "cdn"
        /// is smallest and needs internet to display.
        #[arg(long, default_value = "embed", value_parser = ["embed", "directory", "cdn"])]
        plotlyjs: String,
    },
}

fn main() -> Result<()> {
    // Disable HDF5's advisory file locking before anything can initialise the
    // library. HDF5 reads this variable once, at library init, so setting it later
    // — as cool.rs did on its retry path — is a no-op, which is why the retry
    // never actually helped. cnatrace only ever *reads* .cool/.mcool files, so the
    // lock buys nothing and costs real failures: a reader hits EAGAIN whenever
    // another process still has the file open, and on NFS/Lustre locking may be
    // unavailable entirely. An explicit setting from the user still wins.
    if std::env::var_os("HDF5_USE_FILE_LOCKING").is_none() {
        std::env::set_var("HDF5_USE_FILE_LOCKING", "FALSE");
    }
    env_logger::init();
    let cli = Cli::parse();

    match cli.command {
        Commands::Run {
            bam,
            cool,
            hic,
            fasta,
            bin_size,
            output,
            output_dir,
            sample_id,
            assay,
            reference,
            gc_method,
            min_mapq,
            gc_bias_threshold,
            blacklist,
            min_gap_bins,
            min_bin_depth_fraction,
            peaks,
            t_threshold,
            min_bins,
            segmenter,
            hmm_states,
            hmm_iters,
            hmm_self_trans,
            output_bins,
            no_output_bins,
        } => {
            ensure_positive_bin_size(bin_size)?;
            // Resolve GC method: explicit --gc-method wins; otherwise auto-select per --assay.
            let (gc_method, method_source) = match gc_method.as_deref() {
                Some(s) => (GcMethod::from_str(s)?, "explicit"),
                None => (gc_correct::auto_method_for_assay(assay.as_deref()), "auto"),
            };
            let method = gc_method.name().to_string();
            if method_source == "auto" {
                eprintln!(
                    "      Auto-selected --gc-method {} (assay={})",
                    method,
                    assay.as_deref().unwrap_or("unspecified")
                );
            }
            // Resolve CBS params: explicit flags win; otherwise auto-select per --assay.
            let (auto_t, auto_min) = auto_cbs_for_assay(assay.as_deref());
            let t_threshold = t_threshold.unwrap_or_else(|| {
                eprintln!(
                    "      Auto-selected CBS t={:.1} min_bins={} (assay={})",
                    auto_t,
                    auto_min,
                    assay.as_deref().unwrap_or("unspecified")
                );
                auto_t
            });
            let min_bins = min_bins.unwrap_or(auto_min);

            // Task 19/20/21: assay-specific warnings
            match assay.as_deref().map(str::to_ascii_uppercase).as_deref() {
                Some("CUTRUN") | Some("CUTTAG") => eprintln!(
                    "      Warning: CUT&RUN/CUT&Tag have very high signal-to-noise (~100× enrichment), \
leaving insufficient background genomic coverage for reliable CN estimation. \
Results are qualitative only. Use --peaks to mask enrichment regions if available. \
ChIP-seq (lower S/N) gives better CN accuracy."
                ),
                Some("RNA") | Some("CAGE") => eprintln!(
                    "      Warning: RNA-seq and CAGE coverage reflects transcription levels, not genomic \
DNA content — CN estimates will be confounded by gene expression. \
Recommend using WGS, ATAC, ChIP, Hi-C, RADICL, or GPSeq for CN calling."
                ),
                Some("GPSEQ") => eprintln!(
                    "      Warning: GPSeq coverage reflects nuclear radial position (chromatin proximity \
to the nuclear lamina), not raw copy number. Short timepoints (≤1 min) are \
strongly biased toward peripheral/lamin-associated chromatin; use ≥20 min \
timepoints for CN inference and interpret results with caution."
                ),
                _ => {}
            }

            let input_count = [bam.is_some(), cool.is_some(), hic.is_some()]
                .into_iter()
                .filter(|present| *present)
                .count();
            anyhow::ensure!(
                input_count == 1,
                "Provide exactly one of --bam, --cool, or --hic"
            );

            let (input_type, input_path) = if let Some(ref bam_path) = bam {
                ("bam", bam_path.as_str())
            } else if let Some(ref cool_path) = cool {
                ("cool", cool_path.as_str())
            } else if let Some(ref hic_path) = hic {
                ("hic", hic_path.as_str())
            } else {
                anyhow::bail!("Provide exactly one of --bam, --cool, or --hic");
            };

            ensure_file_exists(input_path, &format!("--{input_type}"))?;
            if gc_method != GcMethod::None {
                let fasta_path = fasta.as_deref().ok_or_else(|| {
                    anyhow::anyhow!("--fasta is required for method '{}'", gc_method.name())
                })?;
                ensure_file_exists(fasta_path, "--fasta")?;
            }

            let (sample_id, profile_path, manifest_path, summary_path) = resolve_run_outputs(
                input_path,
                sample_id.as_deref(),
                output.as_deref(),
                output_dir.as_deref(),
            )?;

            let run_start = Instant::now();

            // Step 1: extract counts (format-aware)
            let stage_start = Instant::now();
            let counts = if let Some(ref bam_path) = bam {
                eprintln!(
                    "[1/4] Counting reads from BAM ({bin_size}-bp bins, min_mapq={min_mapq})…"
                );
                count::count_reads(bam_path, bin_size, min_mapq)?
            } else if let Some(ref cool_path) = cool {
                eprintln!("[1/4] Extracting 1D marginals from .cool ({bin_size}-bp bins)…");
                cool::read_cool_counts(cool_path, bin_size)?
            } else if let Some(ref hic_path) = hic {
                eprintln!("[1/4] Extracting 1D marginals from .hic ({bin_size}-bp bins)…");
                hic::read_hic_counts(hic_path, bin_size)?
            } else {
                anyhow::bail!("Provide exactly one of --bam, --cool, or --hic");
            };
            let stage_count_s = stage_start.elapsed().as_secs_f64();
            eprintln!("      {} bins", counts.len());

            // C2: blacklist masking
            let mut counts = counts;
            let mask_info = match blacklist {
                Some(ref bl_path) => Some(count::apply_blacklist(&mut counts, bl_path)?),
                None => None,
            };
            // Measured over bins rather than taken from the BED: intervals can fall
            // outside the binned space or share a bin, so the BED's own span is not
            // what was removed here.
            let masked_bp: u64 = counts
                .iter()
                .filter(|b| b.status == io::BinStatus::Masked)
                .map(|b| b.end.saturating_sub(b.start))
                .sum();
            let binned_bp: u64 = counts.iter().map(|b| b.end.saturating_sub(b.start)).sum();
            let masked_frac = if binned_bp > 0 {
                masked_bp as f64 / binned_bp as f64
            } else {
                0.0
            };
            // C3: low-coverage bin filtering
            count::filter_low_coverage(&mut counts, min_bin_depth_fraction);
            // A3: peak mask for GC regression (counts are NOT zeroed; mask passed to gc_correct)
            let peak_mask_vec: Option<Vec<bool>> = if let Some(ref peaks_path) = peaks {
                Some(count::build_peak_mask(&counts, peaks_path)?)
            } else {
                None
            };
            let peak_mask: Option<&[bool]> = peak_mask_vec.as_deref();

            eprintln!("[2/4] GC correction (method: {})…", gc_method.name());
            let stage_start = Instant::now();
            let fasta_path = fasta.as_deref().unwrap_or("");
            // A2 is WGS-only: per the 2026-05-28 GC-bias survey, per-bin r²
            // only meaningfully separates WGS (max 0.012) from bias-having
            // assays (ATAC 0.02–0.04, GPSeq 0.02–0.05, CAGE 0.15). For other
            // assays the metric can't distinguish "flat but needs correction"
            // (e.g. ChIP r²~0.001 still benefits from HMM per the 2026-05-21
            // GC benchmark) — so we don't second-guess A1's choice there.
            let effective_threshold = match assay.as_deref().map(str::to_ascii_lowercase).as_deref()
            {
                Some("wgs") => gc_bias_threshold,
                _ => 0.0,
            };
            let gc_outcome = gc_correct::gc_correct(
                &counts,
                fasta_path,
                &gc_method,
                effective_threshold,
                peak_mask,
            )?;
            if gc_outcome.skipped_due_to_weak_bias {
                eprintln!(
                    "      A2: skipped {} (GC–log(count) r²={:.3} < {:.3}); using uncorrected counts",
                    gc_method.name(),
                    gc_outcome.gc_bias_r2,
                    effective_threshold
                );
            } else if gc_method != gc_correct::GcMethod::None {
                eprintln!("      GC–log(count) r²={:.3}", gc_outcome.gc_bias_r2);
            }
            let corrected = gc_outcome.bins;
            let effective_method = gc_outcome.method_used.name().to_string();
            let stage_correct_s = stage_start.elapsed().as_secs_f64();

            let stage_start = Instant::now();
            let segments = if segmenter == "hmm" {
                eprintln!(
                    "[3/4] HMM segmentation (states={hmm_states}, iters={hmm_iters}, self_trans={hmm_self_trans:.2})…"
                );
                segment::segment_hmm(&corrected, hmm_states, hmm_iters, hmm_self_trans)?
            } else {
                eprintln!("[3/4] CBS segmentation (t={t_threshold}, min_bins={min_bins})…");
                segment::segment(&corrected, t_threshold, min_bins, min_gap_bins)?
            };
            let stage_segment_s = stage_start.elapsed().as_secs_f64();
            eprintln!("      {} segments", segments.len());

            eprintln!("[4/4] CN calling…");
            let stage_start = Instant::now();
            let calls = call::call_cn(&segments)?;
            let stage_call_s = stage_start.elapsed().as_secs_f64();
            io::write_cn_calls(&profile_path, &calls)?;

            // Task 17: optionally emit the bin-level GC-corrected log2 ratios
            // (cn_profile.tsv is segment-level only). Named from the *profile*,
            // not the sample id: under --output the profile name comes from the
            // flag while sample_id is inferred from the BAM, so the two diverged
            // (OLINEU_WGS_bicro_CD16.cn_profile.tsv beside
            // OLINEU_WGS_bicro-CD16.cn_bins.tsv) and `cnatrace report` — which
            // looks for <profile stem>.cn_bins.tsv — silently dropped the bins
            // track with no warning.
            // On by default; --output-bins is still accepted and means the same.
            let _ = output_bins;
            if !no_output_bins {
                let bins_stem = profile_path
                    .file_name()
                    .map(|s| s.to_string_lossy().to_string())
                    .map(|n| {
                        n.strip_suffix(".cn_profile.tsv")
                            .map(str::to_string)
                            .unwrap_or_else(|| n.strip_suffix(".tsv").unwrap_or(&n).to_string())
                    })
                    .unwrap_or_else(|| sample_id.clone());
                let bins_path = profile_path
                    .parent()
                    .map(|p| p.join(format!("{bins_stem}.cn_bins.tsv")))
                    .unwrap_or_else(|| PathBuf::from(format!("{bins_stem}.cn_bins.tsv")));
                io::write_corrected(&bins_path, &corrected)?;
                eprintln!(
                    "      Wrote {} per-bin log2 ratios → {}",
                    corrected.len(),
                    bins_path.display()
                );
            }

            if let (Some(manifest_path), Some(summary_path)) = (manifest_path, summary_path) {
                let cn_hist = cn_state_histogram(&calls);
                // Record the coordinate space this profile was built in, so the
                // report never has to infer chromosome sizes from an assembly name.
                // Best-effort: a failure here must not lose a completed run.
                let (chrom_lengths, n_other_contigs) = match input_type {
                    "bam" => count::chrom_lengths_from_bam(input_path).unwrap_or_default(),
                    "cool" | "mcool" => {
                        cool::chrom_lengths_from_cool(input_path, bin_size).unwrap_or_default()
                    }
                    _ => Default::default(),
                };
                let summary = RunSummary {
                    chrom_lengths,
                    n_other_contigs,
                    cnatrace_version: env!("CARGO_PKG_VERSION").to_string(),
                    command_line: shell_quoted_argv(),
                    sample_id: sample_id.clone(),
                    input_type: input_type.to_string(),
                    input_path: input_path.to_string(),
                    fasta: fasta.clone().unwrap_or_default(),
                    assay,
                    reference,
                    bin_size,
                    min_mapq,
                    method: method.clone(),
                    method_used: effective_method.clone(),
                    gc_bias_r2: gc_outcome.gc_bias_r2,
                    gc_skipped_due_to_weak_bias: gc_outcome.skipped_due_to_weak_bias,
                    output_profile: profile_path.display().to_string(),
                    n_bins: counts.len(),
                    n_segments: segments.len(),
                    n_calls: calls.len(),
                    runtime_total_s: run_start.elapsed().as_secs_f64(),
                    stage_count_s,
                    stage_correct_s,
                    stage_segment_s,
                    stage_call_s,
                    cn_state_0: cn_hist[0],
                    cn_state_1: cn_hist[1],
                    cn_state_2: cn_hist[2],
                    cn_state_3: cn_hist[3],
                    cn_state_4: cn_hist[4],
                    cn_state_5_plus: cn_hist[5],
                    cbs_t: t_threshold,
                    cbs_min_bins: min_bins,
                    mask_file: mask_info.as_ref().map(|m| m.name.clone()),
                    mask_md5: mask_info.as_ref().map(|m| m.md5.clone()),
                    mask_n_intervals: mask_info.as_ref().map(|m| m.n_intervals),
                    mask_total_bp: mask_info.as_ref().map(|m| m.total_bp),
                    masked_bp,
                    masked_frac,
                };
                io::write_run_manifest_tsv(&manifest_path, &summary)?;
                io::write_run_summary_json(&summary_path, &summary)?;
            }

            eprintln!("Done → {}", profile_path.display());
        }

        Commands::Count {
            bam,
            bin_size,
            output,
            min_mapq,
            blacklist,
            min_bin_depth_fraction,
        } => {
            ensure_positive_bin_size(bin_size)?;
            ensure_file_exists(&bam, "--bam")?;
            let mut counts = count::count_reads(&bam, bin_size, min_mapq)?;
            eprintln!("{} bins", counts.len());
            if let Some(ref bl_path) = blacklist {
                count::apply_blacklist(&mut counts, bl_path)?;
            }
            count::filter_low_coverage(&mut counts, min_bin_depth_fraction);
            io::write_bin_counts(&output, &counts)?;
            eprintln!("→ {output}");
        }

        Commands::Correct {
            counts,
            fasta,
            output,
            gc_method,
            gc_bias_threshold,
        } => {
            ensure_file_exists(&counts, "--counts")?;
            let gc_method = GcMethod::from_str(&gc_method)?;
            if gc_method != GcMethod::None {
                let fasta_path = fasta.as_deref().ok_or_else(|| {
                    anyhow::anyhow!("--fasta is required for method '{}'", gc_method.name())
                })?;
                ensure_file_exists(fasta_path, "--fasta")?;
            }
            let bins = io::read_bin_counts(&counts)?;
            let fasta_path = fasta.as_deref().unwrap_or("");
            let outcome =
                gc_correct::gc_correct(&bins, fasta_path, &gc_method, gc_bias_threshold, None)?;
            if outcome.skipped_due_to_weak_bias {
                eprintln!(
                    "A2: skipped {} (r²={:.3} < {:.3}); writing uncorrected counts",
                    gc_method.name(),
                    outcome.gc_bias_r2,
                    gc_bias_threshold
                );
            }
            io::write_corrected(&output, &outcome.bins)?;
            eprintln!("→ {output}");
        }

        Commands::Segment {
            corrected,
            output,
            t_threshold,
            min_bins,
            segmenter,
            hmm_states,
            hmm_iters,
            hmm_self_trans,
            blacklist,
            min_gap_bins,
        } => {
            let mut bins = io::read_corrected(&corrected)?;
            // The retroactive path: mask an existing result from its retained
            // cn_bins.tsv, no BAM required.
            let mut seg_mask: Option<mask::BedMask> = None;
            if let Some(ref bl) = blacklist {
                let bm = mask::BedMask::load(bl)?;
                bm.check_fits(&bins)?;
                let n = bm.apply_to_bins(&mut bins);
                eprintln!(
                    "      blacklist {} ({}): {} intervals, {:.1} Mb -> {n} / {} bins masked",
                    bm.name,
                    &bm.md5[..8],
                    bm.n_intervals,
                    bm.total_bp as f64 / 1e6,
                    bins.len()
                );
                seg_mask = Some(bm);
            }
            let masked_bp: u64 = bins
                .iter()
                .filter(|b| b.status == io::BinStatus::Masked)
                .map(|b| b.end.saturating_sub(b.start))
                .sum();
            let binned_bp: u64 = bins.iter().map(|b| b.end.saturating_sub(b.start)).sum();
            let segments = if segmenter == "hmm" {
                segment::segment_hmm(&bins, hmm_states, hmm_iters, hmm_self_trans)?
            } else {
                segment::segment(&bins, t_threshold, min_bins, min_gap_bins)?
            };
            eprintln!("{} segments", segments.len());
            io::write_segments(&output, &segments)?;
            eprintln!("→ {output}");

            // Provenance for the retroactive path. Re-segmenting produces a result whose
            // mask is otherwise unrecorded anywhere: `masked` means whatever the panel
            // said, so a profile that cannot name its panel cannot be read. The input's
            // own summary is carried forward when one sits beside it, so the new result
            // keeps its assembly lengths and sample identity instead of losing them.
            if let Some(mut sum) = carry_forward_summary(&corrected) {
                sum.cnatrace_version = env!("CARGO_PKG_VERSION").to_string();
                sum.command_line = shell_quoted_argv();
                sum.n_segments = segments.len();
                sum.cbs_t = t_threshold;
                sum.cbs_min_bins = min_bins;
                sum.output_profile = output.clone();
                sum.masked_bp = masked_bp;
                sum.masked_frac = if binned_bp > 0 {
                    masked_bp as f64 / binned_bp as f64
                } else {
                    0.0
                };
                if let Some(ref m) = seg_mask {
                    sum.mask_file = Some(m.name.clone());
                    sum.mask_md5 = Some(m.md5.clone());
                    sum.mask_n_intervals = Some(m.n_intervals);
                    sum.mask_total_bp = Some(m.total_bp);
                }
                let sum_path = summary_path_for(&output);
                io::write_run_summary_json(&sum_path, &sum)?;
                eprintln!("→ {} (provenance)", sum_path.display());
            } else {
                eprintln!(
                    "      note: no run_summary.json beside {corrected}, so this result \
                     records no mask or assembly provenance"
                );
            }
        }

        Commands::Call { segments, output } => {
            let segs = io::read_segments(&segments)?;
            let calls = call::call_cn(&segs)?;
            io::write_cn_calls(&output, &calls)?;
            eprintln!("→ {output}");
        }

        Commands::Benchmark {
            bam,
            fasta,
            bin_size,
            truth,
            outdir,
            min_mapq,
        } => {
            ensure_positive_bin_size(bin_size)?;
            benchmark::run_benchmark(&bam, &fasta, bin_size, &truth, &outdir, min_mapq)?;
        }

        Commands::HmmSearch {
            bam,
            fasta,
            bin_size,
            truth,
            outdir,
            min_mapq,
        } => {
            ensure_positive_bin_size(bin_size)?;
            grid_search::run_hmm_search(&bam, &fasta, bin_size, &truth, &outdir, min_mapq)?;
        }

        Commands::GridSearch {
            bam,
            fasta,
            bin_size,
            truth,
            outdir,
            min_mapq,
        } => {
            ensure_positive_bin_size(bin_size)?;
            grid_search::run_grid_search(&bam, &fasta, bin_size, &truth, &outdir, min_mapq)?;
        }

        Commands::FinalBenchmark {
            bam,
            fasta,
            bin_size,
            truth,
            grid_best,
            outdir,
            min_mapq,
        } => {
            ensure_positive_bin_size(bin_size)?;
            final_benchmark::run_final_benchmark(
                &bam, &fasta, bin_size, &truth, &grid_best, &outdir, min_mapq,
            )?;
        }

        Commands::Compare {
            profile_a,
            profile_b,
            bin_size,
            output,
        } => {
            compare::run_compare(&profile_a, &profile_b, bin_size, output.as_deref())?;
        }

        Commands::SummarizeRuns {
            results_dir,
            output,
            format,
        } => {
            let summaries = summarize::collect_run_summaries(&results_dir)?;
            let output_path = output
                .map(PathBuf::from)
                .unwrap_or_else(|| summarize::default_summary_output(&results_dir));

            match format.as_str() {
                "tsv" => summarize::write_run_summaries_tsv(&output_path, &summaries)?,
                "json" => summarize::write_run_summaries_json(&output_path, &summaries)?,
                other => anyhow::bail!("Unsupported --format '{}'. Use 'tsv' or 'json'", other),
            }

            eprintln!(
                "Wrote {} run summaries → {}",
                summaries.len(),
                output_path.display()
            );
        }

        Commands::Baf {
            snps,
            cn_profile,
            output,
            min_depth,
            imbalance,
            z_threshold,
            baseline_chrom,
            min_snps_per_segment,
        } => {
            ensure_file_exists(&snps, "--snps")?;
            ensure_file_exists(&cn_profile, "--cn-profile")?;
            anyhow::ensure!(
                (0.0..0.5).contains(&imbalance),
                "--imbalance must be in [0, 0.5) (got {imbalance})"
            );
            anyhow::ensure!(
                z_threshold >= 0.0 && z_threshold.is_finite(),
                "--z-threshold must be finite and >= 0 (got {z_threshold})"
            );
            let params = baf::BafParams {
                imbalance,
                z_threshold,
                baseline_chrom,
                min_snps_per_segment,
            };
            eprintln!("BAF allele-imbalance QC (WGS)…");
            let summary = baf::run_baf(&snps, &cn_profile, &output, min_depth, &params)?;
            let mut keys: Vec<_> = summary.keys().cloned().collect();
            keys.sort();
            for k in keys {
                eprintln!("      {:<16} {}", k, summary[&k]);
            }
            eprintln!("Done → {output}");
        }

        Commands::Report {
            profile,
            output,
            engine,
            genome,
            plotlyjs,
        } => {
            ensure_file_exists(&profile, "--profile")?;
            let out = if engine == "rust" {
                report::generate(&profile, output.as_deref(), genome.as_deref())?
            } else {
                report_plotly::generate(
                    std::path::Path::new(&profile),
                    output.as_deref().map(std::path::Path::new),
                    genome.as_deref(),
                    &plotlyjs,
                )?
            };
            eprintln!("Report → {}", out.display());
        }
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn infer_sample_id_handles_common_extensions() {
        assert_eq!(infer_sample_id("/tmp/K562_WGS.sorted.bam"), "K562_WGS");
        assert_eq!(infer_sample_id("/tmp/sample.hic"), "sample");
        assert_eq!(infer_sample_id("/tmp/sample.mcool"), "sample");
    }

    #[test]
    fn resolve_run_outputs_supports_output_dir_contract() {
        let dir = tempfile::tempdir().unwrap();
        let outdir = dir.path().join("sample_out");
        let (sample_id, profile, manifest, summary) = resolve_run_outputs(
            "/tmp/K562_WGS.sorted.bam",
            None,
            None,
            Some(outdir.to_str().unwrap()),
        )
        .unwrap();

        assert_eq!(sample_id, "K562_WGS");
        assert!(profile.ends_with("K562_WGS.cn_profile.tsv"));
        // Named after the sample, so two runs sharing an output directory cannot
        // overwrite each other's metadata.
        assert!(manifest.unwrap().ends_with("K562_WGS.run_manifest.tsv"));
        assert!(summary.unwrap().ends_with("K562_WGS.run_summary.json"));
    }

    #[test]
    fn cn_state_histogram_buckets_states_as_expected() {
        let calls = vec![
            io::CnCall {
                chrom: "chr1".into(),
                start: 0,
                end: 1,
                log2_ratio: -2.0,
                cn_state: 0,
                status: io::CallStatus::Called,
            },
            io::CnCall {
                chrom: "chr1".into(),
                start: 1,
                end: 2,
                log2_ratio: -0.8,
                cn_state: 1,
                status: io::CallStatus::Called,
            },
            io::CnCall {
                chrom: "chr1".into(),
                start: 2,
                end: 3,
                log2_ratio: 0.0,
                cn_state: 2,
                status: io::CallStatus::Called,
            },
            io::CnCall {
                chrom: "chr1".into(),
                start: 3,
                end: 4,
                log2_ratio: 0.5,
                cn_state: 3,
                status: io::CallStatus::Called,
            },
            io::CnCall {
                chrom: "chr1".into(),
                start: 4,
                end: 5,
                log2_ratio: 1.0,
                cn_state: 4,
                status: io::CallStatus::Called,
            },
            io::CnCall {
                chrom: "chr1".into(),
                start: 5,
                end: 6,
                log2_ratio: 2.0,
                cn_state: 6,
                status: io::CallStatus::Called,
            },
        ];

        assert_eq!(cn_state_histogram(&calls), [1, 1, 1, 1, 1, 1]);
    }
}
