use anyhow::Result;
use clap::{Parser, Subcommand};

mod benchmark;
mod call;
mod count;
mod final_benchmark;
mod gc_correct;
mod grid_search;
mod hic;
mod io;
mod segment;

use gc_correct::GcMethod;

fn ensure_positive_bin_size(bin_size: u64) -> Result<()> {
    anyhow::ensure!(bin_size > 0, "--bin-size must be > 0");
    Ok(())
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
        #[arg(long)]
        fasta: String,
        #[arg(long, default_value = "50000")]
        bin_size: u64,
        #[arg(long)]
        output: String,
        /// GC correction method: loess | quantile | modal | markov | hmm
        #[arg(long, default_value = "loess")]
        method: String,
    },

    /// Step 1 – count reads per genomic bin
    Count {
        #[arg(long)]
        bam: String,
        #[arg(long, default_value = "50000")]
        bin_size: u64,
        #[arg(long)]
        output: String,
    },

    /// Step 2 – GC-correct counts and produce log2 ratios
    Correct {
        #[arg(long)]
        counts: String,
        #[arg(long)]
        fasta: String,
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
    },
}

/// Call the Python helper extractor script for helper-routed matrix inputs.
/// The temporary output file is managed internally so callers never need to
/// care about temp paths or cleanup.
fn extract_helper_counts(path: &str, bin_size: u64, fmt: &str) -> Result<Vec<io::BinCount>> {
    use std::process::Command;
    use tempfile::NamedTempFile;

    let tmp = NamedTempFile::new()?;
    let tmp_path = tmp.path().to_path_buf();
    let script = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("scripts/extract_counts.py");

    let status = Command::new("python3")
        .arg(&script)
        .arg("--input")
        .arg(path)
        .arg("--bin-size")
        .arg(bin_size.to_string())
        .arg("--format")
        .arg(fmt)
        .arg("--output")
        .arg(&tmp_path)
        .status()?;

    if !status.success() {
        anyhow::bail!("extract_counts.py failed for {}", path);
    }
    let counts = io::read_bin_counts(tmp_path.to_str().unwrap())?;
    Ok(counts)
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
            method,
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

            // Step 1: extract counts (format-aware)
            let counts = if let Some(ref bam_path) = bam {
                eprintln!("[1/4] Counting reads from BAM ({bin_size}-bp bins)…");
                count::count_reads(bam_path, bin_size)?
            } else if let Some(ref cool_path) = cool {
                eprintln!("[1/4] Extracting 1D marginals from .cool ({bin_size}-bp bins)…");
                extract_helper_counts(cool_path, bin_size, "cool")?
            } else if let Some(ref hic_path) = hic {
                eprintln!("[1/4] Extracting 1D marginals from .hic ({bin_size}-bp bins)…");
                hic::read_hic_counts(hic_path, bin_size)?
            } else {
                anyhow::bail!("Provide exactly one of --bam, --cool, or --hic");
            };
            eprintln!("      {} bins", counts.len());

            eprintln!("[2/4] GC correction (method: {})…", gc_method.name());
            let corrected = gc_correct::gc_correct(&counts, &fasta, &gc_method)?;

            eprintln!("[3/4] CBS segmentation…");
            let segments = segment::segment(&corrected)?;
            eprintln!("      {} segments", segments.len());

            eprintln!("[4/4] CN calling…");
            let calls = call::call_cn(&segments)?;
            io::write_cn_calls(&output, &calls)?;
            eprintln!("Done → {output}");
        }

        Commands::Count {
            bam,
            bin_size,
            output,
        } => {
            ensure_positive_bin_size(bin_size)?;
            let counts = count::count_reads(&bam, bin_size)?;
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
            let gc_method = GcMethod::from_str(&method)?;
            let bins = io::read_bin_counts(&counts)?;
            let corrected = gc_correct::gc_correct(&bins, &fasta, &gc_method)?;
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
        } => {
            ensure_positive_bin_size(bin_size)?;
            benchmark::run_benchmark(&bam, &fasta, bin_size, &truth, &outdir)?;
        }

        Commands::HmmSearch {
            bam,
            fasta,
            bin_size,
            truth,
            outdir,
        } => {
            ensure_positive_bin_size(bin_size)?;
            grid_search::run_hmm_search(&bam, &fasta, bin_size, &truth, &outdir)?;
        }

        Commands::GridSearch {
            bam,
            fasta,
            bin_size,
            truth,
            outdir,
        } => {
            ensure_positive_bin_size(bin_size)?;
            grid_search::run_grid_search(&bam, &fasta, bin_size, &truth, &outdir)?;
        }

        Commands::FinalBenchmark {
            bam,
            fasta,
            bin_size,
            truth,
            grid_best,
            outdir,
        } => {
            ensure_positive_bin_size(bin_size)?;
            final_benchmark::run_final_benchmark(
                &bam, &fasta, bin_size, &truth, &grid_best, &outdir,
            )?;
        }
    }

    Ok(())
}
