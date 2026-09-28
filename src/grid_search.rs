/// Grid search over GC correction hyperparameters.
///
/// Loads counts + FASTA once, then sweeps all parameter combinations for each
/// method, scoring each against the provided ground-truth CN profile.
/// Outputs:
///   <outdir>/grid_summary.tsv     — all combos, all methods
///   <outdir>/grid_best.tsv        — best combo per method
use std::collections::HashMap;
use std::path::Path;
use std::time::Instant;

use anyhow::Result;

use crate::benchmark::{build_truth_map_pub, compute_metrics_pub};
use crate::call;
use crate::count;
use crate::gc_correct::{gc_correct_with_seqs_params, load_fasta, GcParams};
use crate::io::{self};
use crate::segment;

// ── Parameter grids ───────────────────────────────────────────────────────────

fn loess_grid() -> Vec<GcParams> {
    [0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.50]
        .iter()
        .map(|&span| GcParams::Loess { span })
        .collect()
}

fn quantile_grid() -> Vec<GcParams> {
    let mut v = vec![];
    for n_buckets in [20usize, 40, 60, 80, 100] {
        for quantile in [0.40f64, 0.45, 0.50, 0.55, 0.60] {
            v.push(GcParams::Quantile {
                n_buckets,
                quantile,
            });
        }
    }
    v
}

fn modal_grid() -> Vec<GcParams> {
    let mut v = vec![];
    for n_bands in [20usize, 30, 40, 60] {
        for bw_mult in [0.5f64, 0.75, 1.0, 1.5] {
            for smooth_radius in [2usize, 3, 5] {
                v.push(GcParams::Modal {
                    n_bands,
                    bw_mult,
                    smooth_radius,
                });
            }
        }
    }
    v
}

fn hmm_grid() -> Vec<GcParams> {
    let mut v = vec![];
    for n_states in [4usize, 6, 8] {
        for iters in [10usize, 20, 40] {
            for self_trans in [0.85f64, 0.90, 0.95, 0.99] {
                v.push(GcParams::Hmm {
                    n_states,
                    iters,
                    self_trans,
                });
            }
        }
    }
    v
}

/// Deeper HMM-only grid for targeted tuning.
pub fn hmm_grid_deep() -> Vec<GcParams> {
    let mut v = vec![];
    for n_states in [4usize, 5, 6, 7, 8, 10, 12] {
        for iters in [10usize, 20, 40, 80] {
            for self_trans in [0.80f64, 0.85, 0.90, 0.93, 0.95, 0.97, 0.99] {
                v.push(GcParams::Hmm {
                    n_states,
                    iters,
                    self_trans,
                });
            }
        }
    }
    v
}

// Markov is 2nd-order only; very few knobs. We vary GC integration weight.
fn markov_grid() -> Vec<GcParams> {
    [0.5f64, 0.75, 1.0, 1.25, 1.5]
        .iter()
        .map(|&weight| GcParams::Markov { weight })
        .collect()
}

// ── Row ───────────────────────────────────────────────────────────────────────

#[derive(Debug)]
pub struct GridRow {
    pub method: String,
    pub params: String, // human-readable param string
    pub n_segments: usize,
    pub pearson_r: f64,
    pub rmse: f64,
    pub cn_accuracy: f64,
    pub runtime_s: f64,
}

// ── Main ─────────────────────────────────────────────────────────────────────

pub fn run_hmm_search(
    bam: &str,
    fasta: &str,
    bin_size: u64,
    truth_path: &str,
    outdir: &str,
    min_mapq: u8,
) -> Result<()> {
    std::fs::create_dir_all(outdir)?;

    eprintln!("[hmm-search] Counting reads ({bin_size}-bp bins, min_mapq={min_mapq})…");
    let t0 = Instant::now();
    let counts = count::count_reads(bam, bin_size, min_mapq)?;
    eprintln!(
        "             {} bins in {:.1}s",
        counts.len(),
        t0.elapsed().as_secs_f64()
    );

    eprintln!("[hmm-search] Loading FASTA (once)…");
    let t0 = Instant::now();
    let seqs = load_fasta(fasta)?;
    eprintln!(
        "             {} chroms in {:.1}s",
        seqs.len(),
        t0.elapsed().as_secs_f64()
    );

    eprintln!("[hmm-search] Loading truth: {truth_path}");
    let truth = io::read_cn_calls(truth_path)?;
    let truth_map = build_truth_map_pub(&truth, bin_size);

    let grid = hmm_grid_deep();
    eprintln!("[hmm-search] Sweeping {} HMM combinations…\n", grid.len());

    let mut rows: Vec<GridRow> = Vec::new();

    for params in &grid {
        let t_start = Instant::now();
        let corrected = match gc_correct_with_seqs_params(&counts, &seqs, params) {
            Ok(c) => c,
            Err(e) => {
                eprintln!("     skip {:?}: {e}", params.label());
                continue;
            }
        };
        let segments = segment::segment(
            &corrected,
            segment::DEFAULT_T_THRESHOLD,
            segment::DEFAULT_MIN_BINS,
            segment::DEFAULT_MIN_GAP_BINS,
        )?;
        let calls = call::call_cn(&segments)?;
        let elapsed = t_start.elapsed().as_secs_f64();
        let metrics = compute_metrics_pub(&calls, &truth_map, bin_size);

        eprintln!(
            "     {:40} pearson={:.4}  cn_acc={:.1}%  segs={}",
            params.label(),
            metrics.pearson_r,
            metrics.cn_accuracy * 100.0,
            calls.len()
        );

        rows.push(GridRow {
            method: "hmm".to_string(),
            params: params.label(),
            n_segments: calls.len(),
            pearson_r: metrics.pearson_r,
            rmse: metrics.rmse,
            cn_accuracy: metrics.cn_accuracy,
            runtime_s: elapsed,
        });
    }

    rows.sort_by(|a, b| b.pearson_r.partial_cmp(&a.pearson_r).unwrap());

    let out = Path::new(outdir).join("hmm_grid.tsv");
    write_grid(&out, &rows)?;

    eprintln!("\n[hmm-search] Top 10 by Pearson r:");
    eprintln!(
        "{:<44} {:>10} {:>10} {:>10}",
        "params", "pearson_r", "cn_acc%", "time_s"
    );
    eprintln!("{}", "─".repeat(80));
    for r in rows.iter().take(10) {
        eprintln!(
            "{:<44} {:>10.4} {:>9.1}% {:>10.2}",
            r.params,
            r.pearson_r,
            r.cn_accuracy * 100.0,
            r.runtime_s
        );
    }
    eprintln!("\n[hmm-search] Results → {}", out.display());

    Ok(())
}

pub fn run_grid_search(
    bam: &str,
    fasta: &str,
    bin_size: u64,
    truth_path: &str,
    outdir: &str,
    min_mapq: u8,
) -> Result<()> {
    std::fs::create_dir_all(outdir)?;

    eprintln!("[grid] Counting reads ({bin_size}-bp bins, min_mapq={min_mapq})…");
    let t0 = Instant::now();
    let counts = count::count_reads(bam, bin_size, min_mapq)?;
    eprintln!(
        "       {} bins in {:.1}s",
        counts.len(),
        t0.elapsed().as_secs_f64()
    );

    eprintln!("[grid] Loading FASTA (once)…");
    let t0 = Instant::now();
    let seqs = load_fasta(fasta)?;
    eprintln!(
        "       {} chroms in {:.1}s",
        seqs.len(),
        t0.elapsed().as_secs_f64()
    );

    eprintln!("[grid] Loading truth: {truth_path}");
    let truth = io::read_cn_calls(truth_path)?;
    let truth_map = build_truth_map_pub(&truth, bin_size);

    let all_grids: Vec<(&str, Vec<GcParams>)> = vec![
        ("loess", loess_grid()),
        ("quantile", quantile_grid()),
        ("modal", modal_grid()),
        ("hmm", hmm_grid()),
        ("markov", markov_grid()),
    ];

    let total: usize = all_grids.iter().map(|(_, g)| g.len()).sum();
    eprintln!("[grid] Sweeping {} parameter combinations…\n", total);

    let mut all_rows: Vec<GridRow> = Vec::new();

    for (method_name, grid) in &all_grids {
        eprintln!("  ── {} ({} combos) ──", method_name, grid.len());
        let method_start = all_rows.len();

        for params in grid {
            let t_start = Instant::now();
            let corrected = match gc_correct_with_seqs_params(&counts, &seqs, params) {
                Ok(c) => c,
                Err(e) => {
                    eprintln!("     skip {:?}: {e}", params.label());
                    continue;
                }
            };
            let segments = segment::segment(
                &corrected,
                segment::DEFAULT_T_THRESHOLD,
                segment::DEFAULT_MIN_BINS,
                segment::DEFAULT_MIN_GAP_BINS,
            )?;
            let calls = call::call_cn(&segments)?;
            let elapsed = t_start.elapsed().as_secs_f64();
            let metrics = compute_metrics_pub(&calls, &truth_map, bin_size);

            let row = GridRow {
                method: method_name.to_string(),
                params: params.label(),
                n_segments: calls.len(),
                pearson_r: metrics.pearson_r,
                rmse: metrics.rmse,
                cn_accuracy: metrics.cn_accuracy,
                runtime_s: elapsed,
            };
            eprintln!(
                "     {:40} pearson={:.4}  cn_acc={:.1}%",
                row.params,
                row.pearson_r,
                row.cn_accuracy * 100.0
            );
            all_rows.push(row);
        }

        // best for this method
        let method_rows = &all_rows[method_start..];
        if let Some(best_row) = method_rows
            .iter()
            .max_by(|a, b| a.pearson_r.partial_cmp(&b.pearson_r).unwrap())
        {
            eprintln!(
                "  ✓  best: {}  pearson={:.4}  cn_acc={:.1}%\n",
                best_row.params,
                best_row.pearson_r,
                best_row.cn_accuracy * 100.0
            );
        }
    }

    // Write full grid
    let grid_path = Path::new(outdir).join("grid_summary.tsv");
    write_grid(&grid_path, &all_rows)?;
    eprintln!("[grid] Full results → {}", grid_path.display());

    // Write best per method
    let best_rows = best_per_method(&all_rows);
    let best_path = Path::new(outdir).join("grid_best.tsv");
    write_grid(&best_path, &best_rows)?;
    eprintln!("[grid] Best per method → {}", best_path.display());

    // Print summary table
    eprintln!(
        "\n{:<12} {:<42} {:>10} {:>10} {:>10}",
        "method", "best_params", "pearson_r", "cn_acc%", "time_s"
    );
    eprintln!("{}", "─".repeat(90));
    for r in &best_rows {
        eprintln!(
            "{:<12} {:<42} {:>10.4} {:>9.1}% {:>10.2}",
            r.method,
            r.params,
            r.pearson_r,
            r.cn_accuracy * 100.0,
            r.runtime_s
        );
    }

    Ok(())
}

fn best_per_method(rows: &[GridRow]) -> Vec<GridRow> {
    let mut by_method: HashMap<&str, &GridRow> = HashMap::new();
    for r in rows {
        let entry = by_method.entry(&r.method).or_insert(r);
        if r.pearson_r > entry.pearson_r {
            *entry = r;
        }
    }
    let mut best: Vec<GridRow> = by_method
        .values()
        .map(|&r| GridRow {
            method: r.method.clone(),
            params: r.params.clone(),
            n_segments: r.n_segments,
            pearson_r: r.pearson_r,
            rmse: r.rmse,
            cn_accuracy: r.cn_accuracy,
            runtime_s: r.runtime_s,
        })
        .collect();
    best.sort_by(|a, b| b.pearson_r.partial_cmp(&a.pearson_r).unwrap());
    best
}

fn write_grid(path: impl AsRef<Path>, rows: &[GridRow]) -> Result<()> {
    use std::io::Write;
    let mut f = std::fs::File::create(path)?;
    writeln!(
        f,
        "method\tparams\tn_segments\tpearson_r\trmse\tcn_accuracy\truntime_s"
    )?;
    for r in rows {
        writeln!(
            f,
            "{}\t{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{:.3}",
            r.method, r.params, r.n_segments, r.pearson_r, r.rmse, r.cn_accuracy, r.runtime_s
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn best_per_method_keeps_top_row_for_each_method() {
        let rows = vec![
            GridRow {
                method: "loess".to_string(),
                params: "span=0.10".to_string(),
                n_segments: 10,
                pearson_r: 0.4,
                rmse: 1.0,
                cn_accuracy: 0.5,
                runtime_s: 1.0,
            },
            GridRow {
                method: "loess".to_string(),
                params: "span=0.20".to_string(),
                n_segments: 8,
                pearson_r: 0.8,
                rmse: 0.8,
                cn_accuracy: 0.6,
                runtime_s: 1.2,
            },
            GridRow {
                method: "hmm".to_string(),
                params: "states=8 iters=20 st=0.95".to_string(),
                n_segments: 12,
                pearson_r: 0.7,
                rmse: 0.7,
                cn_accuracy: 0.7,
                runtime_s: 2.0,
            },
        ];

        let best = best_per_method(&rows);

        assert_eq!(best.len(), 2);
        assert_eq!(best[0].method, "loess");
        assert_eq!(best[0].params, "span=0.20");
        assert_eq!(best[1].method, "hmm");
    }
}
