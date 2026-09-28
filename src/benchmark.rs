/// Benchmark subcommand.
///
/// Runs all 5 GC correction methods on the same BAM file, calls the full
/// pipeline for each, then compares each result to a ground-truth CN profile
/// (typically the WGS output) and reports:
///
///   - Pearson correlation of log2 ratios vs ground truth
///   - RMSE of log2 ratios vs ground truth
///   - CN-state accuracy (% of matched bins with correct CN state)
///   - Runtime per method
///
/// Output:
///   <outdir>/benchmark_summary.tsv    — one row per method
///   <outdir>/<method>.cn_profile.tsv  — full CN profile per method
use std::collections::HashMap;
use std::path::Path;
use std::time::Instant;

use anyhow::Result;

use crate::call;
use crate::count;
use crate::gc_correct::{gc_correct_with_seqs, load_fasta, GcMethod};
use crate::io::{self, CallStatus, CnCall};
use crate::segment;

const METHODS: &[GcMethod] = &[
    GcMethod::None,
    GcMethod::Loess,
    GcMethod::Quantile,
    GcMethod::Modal,
    GcMethod::Markov,
    GcMethod::Hmm,
];

pub fn run_benchmark(
    bam: &str,
    fasta: &str,
    bin_size: u64,
    truth_path: &str,
    outdir: &str,
    min_mapq: u8,
) -> Result<()> {
    std::fs::create_dir_all(outdir)?;

    // Step 1 — count reads once (shared across all methods)
    eprintln!("[bench] Counting reads ({bin_size}-bp bins, min_mapq={min_mapq})…");
    let t0 = Instant::now();
    let counts = count::count_reads(bam, bin_size, min_mapq)?;
    eprintln!(
        "        {} bins in {:.1}s",
        counts.len(),
        t0.elapsed().as_secs_f64()
    );

    // Load FASTA once — shared across all 5 methods (hg38 ~3GB, no need to load 5×)
    eprintln!("[bench] Loading reference FASTA (once): {fasta}");
    let t0 = Instant::now();
    let seqs = load_fasta(fasta)?;
    eprintln!(
        "        loaded {} chroms in {:.1}s",
        seqs.len(),
        t0.elapsed().as_secs_f64()
    );

    // Load ground truth
    eprintln!("[bench] Loading ground truth: {truth_path}");
    let truth = io::read_cn_calls(truth_path)?;
    let truth_map = build_truth_map(&truth, bin_size);

    // Run each method
    let mut summary_rows: Vec<SummaryRow> = Vec::new();

    for method in METHODS {
        let name = method.name();
        eprintln!("[bench] Running method: {name}");
        let t_start = Instant::now();

        // Benchmark always runs the requested method (no A2 skip) — that's the point.
        let outcome = gc_correct_with_seqs(&counts, &seqs, method, 0.0, None)?;
        let corrected = outcome.bins;
        let segments = segment::segment(
            &corrected,
            segment::DEFAULT_T_THRESHOLD,
            segment::DEFAULT_MIN_BINS,
            segment::DEFAULT_MIN_GAP_BINS,
        )?;
        let calls = call::call_cn(&segments)?;
        let elapsed = t_start.elapsed().as_secs_f64();

        // Write per-method output
        let out_path = Path::new(outdir).join(format!("{name}.cn_profile.tsv"));
        io::write_cn_calls(&out_path, &calls)?;

        // Compute metrics vs ground truth
        let metrics = compute_metrics(&calls, &truth_map, bin_size);
        eprintln!(
            "        pearson_r={:.4}  rmse={:.4}  cn_acc={:.1}%  time={:.1}s",
            metrics.pearson_r,
            metrics.rmse,
            metrics.cn_accuracy * 100.0,
            elapsed
        );

        summary_rows.push(SummaryRow {
            method: name.to_string(),
            n_segments: calls.len(),
            pearson_r: metrics.pearson_r,
            rmse: metrics.rmse,
            cn_accuracy: metrics.cn_accuracy,
            runtime_s: elapsed,
        });
    }

    // Write summary TSV
    let summary_path = Path::new(outdir).join("benchmark_summary.tsv");
    write_summary(&summary_path, &summary_rows)?;

    eprintln!("\n[bench] Summary → {}", summary_path.display());
    eprintln!(
        "{:<12} {:>10} {:>10} {:>10} {:>10} {:>10}",
        "method", "segments", "pearson_r", "rmse", "cn_acc%", "time_s"
    );
    eprintln!("{}", "-".repeat(65));
    for r in &summary_rows {
        eprintln!(
            "{:<12} {:>10} {:>10.4} {:>10.4} {:>9.1}% {:>10.1}",
            r.method,
            r.n_segments,
            r.pearson_r,
            r.rmse,
            r.cn_accuracy * 100.0,
            r.runtime_s
        );
    }

    Ok(())
}

// ── Metrics ──────────────────────────────────────────────────────────────────

pub struct Metrics {
    pub pearson_r: f64,
    pub rmse: f64,
    pub cn_accuracy: f64,
}

pub fn build_truth_map_pub(truth: &[CnCall], bin_size: u64) -> HashMap<(String, u64), (f64, i32)> {
    build_truth_map(truth, bin_size)
}

pub fn compute_metrics_pub(
    calls: &[CnCall],
    truth_map: &HashMap<(String, u64), (f64, i32)>,
    bin_size: u64,
) -> Metrics {
    compute_metrics(calls, truth_map, bin_size)
}

/// Build a lookup: (chrom, bin_start) -> (log2_ratio, cn_state) from ground truth.
///
/// Metrics are computed at the bin level, not by nearest segment starts. This
/// makes the benchmark length-aware and avoids under/over-weighting segments.
fn build_truth_map(truth: &[CnCall], bin_size: u64) -> HashMap<(String, u64), (f64, i32)> {
    let mut map = HashMap::new();
    for c in truth {
        let mut pos = c.start;
        while pos < c.end {
            map.insert((c.chrom.clone(), pos), (c.log2_ratio, c.cn_state));
            pos += bin_size;
        }
    }
    map
}

fn compute_metrics(
    calls: &[CnCall],
    truth_map: &HashMap<(String, u64), (f64, i32)>,
    bin_size: u64,
) -> Metrics {
    let mut pairs: Vec<(f64, f64, i32, i32)> = Vec::new(); // (pred_lr, truth_lr, pred_cn, truth_cn)

    for c in calls {
        let mut pos = c.start;
        while pos < c.end {
            if let Some((truth_lr, truth_cn)) = truth_map.get(&(c.chrom.clone(), pos)) {
                pairs.push((c.log2_ratio, *truth_lr, c.cn_state, *truth_cn));
            }
            pos += bin_size;
        }
    }

    if pairs.is_empty() {
        return Metrics {
            pearson_r: 0.0,
            rmse: 0.0,
            cn_accuracy: 0.0,
        };
    }

    let n = pairs.len() as f64;
    let (xs, ys): (Vec<f64>, Vec<f64>) = pairs.iter().map(|&(p, t, _, _)| (p, t)).unzip();

    // Pearson r
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let cov = xs
        .iter()
        .zip(ys.iter())
        .map(|(&x, &y)| (x - mx) * (y - my))
        .sum::<f64>();
    let sx = (xs.iter().map(|&x| (x - mx).powi(2)).sum::<f64>() / n).sqrt();
    let sy = (ys.iter().map(|&y| (y - my).powi(2)).sum::<f64>() / n).sqrt();
    let pearson_r = if sx * sy > 0.0 {
        cov / (n * sx * sy)
    } else {
        0.0
    };

    // RMSE
    let rmse = (xs
        .iter()
        .zip(ys.iter())
        .map(|(&x, &y)| (x - y).powi(2))
        .sum::<f64>()
        / n)
        .sqrt();

    // CN accuracy
    let correct = pairs.iter().filter(|&&(_, _, pc, tc)| pc == tc).count();
    let cn_accuracy = correct as f64 / n;

    Metrics {
        pearson_r,
        rmse,
        cn_accuracy,
    }
}

// ── Output ────────────────────────────────────────────────────────────────────

struct SummaryRow {
    method: String,
    n_segments: usize,
    pearson_r: f64,
    rmse: f64,
    cn_accuracy: f64,
    runtime_s: f64,
}

fn write_summary(path: impl AsRef<Path>, rows: &[SummaryRow]) -> Result<()> {
    use std::io::Write;
    let mut f = std::fs::File::create(path)?;
    writeln!(
        f,
        "method\tn_segments\tpearson_r\trmse\tcn_accuracy\truntime_s"
    )?;
    for r in rows {
        writeln!(
            f,
            "{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{:.2}",
            r.method, r.n_segments, r.pearson_r, r.rmse, r.cn_accuracy, r.runtime_s
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn call(chrom: &str, start: u64, end: u64, log2_ratio: f64, cn_state: i32) -> CnCall {
        CnCall {
            chrom: chrom.to_string(),
            start,
            end,
            log2_ratio,
            cn_state,
            status: CallStatus::Called,
        }
    }

    #[test]
    fn truth_map_expands_segments_to_bins() {
        let truth = vec![call("chr1", 0, 150, 0.5, 3)];
        let truth_map = build_truth_map(&truth, 50);

        assert_eq!(truth_map.len(), 3);
        assert_eq!(truth_map.get(&("chr1".to_string(), 0)), Some(&(0.5, 3)));
        assert_eq!(truth_map.get(&("chr1".to_string(), 50)), Some(&(0.5, 3)));
        assert_eq!(truth_map.get(&("chr1".to_string(), 100)), Some(&(0.5, 3)));
    }

    #[test]
    fn compute_metrics_scores_exact_bin_matches() {
        let truth = vec![call("chr1", 0, 100, 0.0, 2), call("chr1", 100, 200, 1.0, 4)];
        let calls = truth.clone();
        let truth_map = build_truth_map(&truth, 50);
        let metrics = compute_metrics(&calls, &truth_map, 50);

        assert!((metrics.pearson_r - 1.0).abs() < 1e-9);
        assert!(metrics.rmse.abs() < 1e-9);
        assert!((metrics.cn_accuracy - 1.0).abs() < 1e-9);
    }

    #[test]
    fn compute_metrics_returns_zero_for_no_overlap() {
        let truth = vec![call("chr1", 0, 100, 0.0, 2)];
        let calls = vec![call("chr2", 0, 100, 1.0, 4)];
        let truth_map = build_truth_map(&truth, 50);
        let metrics = compute_metrics(&calls, &truth_map, 50);

        assert_eq!(metrics.pearson_r, 0.0);
        assert_eq!(metrics.rmse, 0.0);
        assert_eq!(metrics.cn_accuracy, 0.0);
    }
}
