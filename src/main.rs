use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::Result;
use clap::{Parser, Subcommand};

mod benchmark;
mod call;
mod cool;
mod count;
mod final_benchmark;
mod gc_correct;
mod grid_search;
mod hic;
mod io;
mod segment;
mod summarize;

use gc_correct::GcMethod;
use io::RunSummary;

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
        return Ok((sample_id, PathBuf::from(output), None, None));
    }

    let dir = PathBuf::from(output_dir.unwrap());
    std::fs::create_dir_all(&dir)?;

    let profile_path = dir.join(format!("{sample_id}.cn_profile.tsv"));
    let manifest_path = dir.join("run_manifest.tsv");
    let summary_path = dir.join("run_summary.json");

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
#[command(name = "cnunify", version, about)]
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
        /// Per-sample output directory. When used, cnunify writes:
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
        /// GC correction method: none | loess | quantile | modal | markov | hmm
        /// Use 'none' for Hi-C/contact-matrix inputs to preserve CN signal
        #[arg(long, default_value = "loess")]
        method: String,
        /// Minimum BAM mapping quality. 0 = no filter. Set to 40 to mirror the
        /// Wenjing/OLINE pipeline (sambamba mapping_quality>=40). Ignored for
        /// --cool / --hic inputs.
        #[arg(long, default_value = "0")]
        min_mapq: u8,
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
        method: String,
    },

    /// Step 3 – CBS segmentation on corrected log2 ratios
    Segment {
        #[arg(long)]
        corrected: String,
        #[arg(long)]
        output: String,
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
}

fn main() -> Result<()> {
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
            method,
            min_mapq,
        } => {
            ensure_positive_bin_size(bin_size)?;
            let gc_method = GcMethod::from_str(&method)?;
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

            eprintln!("[2/4] GC correction (method: {})…", gc_method.name());
            let stage_start = Instant::now();
            let fasta_path = fasta.as_deref().unwrap_or("");
            let corrected = gc_correct::gc_correct(&counts, fasta_path, &gc_method)?;
            let stage_correct_s = stage_start.elapsed().as_secs_f64();

            eprintln!("[3/4] CBS segmentation…");
            let stage_start = Instant::now();
            let segments = segment::segment(&corrected)?;
            let stage_segment_s = stage_start.elapsed().as_secs_f64();
            eprintln!("      {} segments", segments.len());

            eprintln!("[4/4] CN calling…");
            let stage_start = Instant::now();
            let calls = call::call_cn(&segments)?;
            let stage_call_s = stage_start.elapsed().as_secs_f64();
            io::write_cn_calls(&profile_path, &calls)?;

            if let (Some(manifest_path), Some(summary_path)) = (manifest_path, summary_path) {
                let cn_hist = cn_state_histogram(&calls);
                let summary = RunSummary {
                    sample_id: sample_id.clone(),
                    input_type: input_type.to_string(),
                    input_path: input_path.to_string(),
                    fasta: fasta.clone().unwrap_or_default(),
                    assay,
                    reference,
                    bin_size,
                    min_mapq,
                    method: method.clone(),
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
        } => {
            ensure_positive_bin_size(bin_size)?;
            ensure_file_exists(&bam, "--bam")?;
            let counts = count::count_reads(&bam, bin_size, min_mapq)?;
            eprintln!("{} bins", counts.len());
            io::write_bin_counts(&output, &counts)?;
            eprintln!("→ {output}");
        }

        Commands::Correct {
            counts,
            fasta,
            output,
            method,
        } => {
            ensure_file_exists(&counts, "--counts")?;
            let gc_method = GcMethod::from_str(&method)?;
            if gc_method != GcMethod::None {
                let fasta_path = fasta.as_deref().ok_or_else(|| {
                    anyhow::anyhow!("--fasta is required for method '{}'", gc_method.name())
                })?;
                ensure_file_exists(fasta_path, "--fasta")?;
            }
            let bins = io::read_bin_counts(&counts)?;
            let fasta_path = fasta.as_deref().unwrap_or("");
            let corrected = gc_correct::gc_correct(&bins, fasta_path, &gc_method)?;
            io::write_corrected(&output, &corrected)?;
            eprintln!("→ {output}");
        }

        Commands::Segment { corrected, output } => {
            let bins = io::read_corrected(&corrected)?;
            let segments = segment::segment(&bins)?;
            eprintln!("{} segments", segments.len());
            io::write_segments(&output, &segments)?;
            eprintln!("→ {output}");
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
        assert!(manifest.unwrap().ends_with("run_manifest.tsv"));
        assert!(summary.unwrap().ends_with("run_summary.json"));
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
            },
            io::CnCall {
                chrom: "chr1".into(),
                start: 1,
                end: 2,
                log2_ratio: -0.8,
                cn_state: 1,
            },
            io::CnCall {
                chrom: "chr1".into(),
                start: 2,
                end: 3,
                log2_ratio: 0.0,
                cn_state: 2,
            },
            io::CnCall {
                chrom: "chr1".into(),
                start: 3,
                end: 4,
                log2_ratio: 0.5,
                cn_state: 3,
            },
            io::CnCall {
                chrom: "chr1".into(),
                start: 4,
                end: 5,
                log2_ratio: 1.0,
                cn_state: 4,
            },
            io::CnCall {
                chrom: "chr1".into(),
                start: 5,
                end: 6,
                log2_ratio: 2.0,
                cn_state: 6,
            },
        ];

        assert_eq!(cn_state_histogram(&calls), [1, 1, 1, 1, 1, 1]);
    }
}
