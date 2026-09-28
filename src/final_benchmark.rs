/// Final benchmark: run each method with its grid-search best params,
/// score against an external ground truth (e.g. SNP array).
use std::path::Path;
use std::time::Instant;

use anyhow::Result;

use crate::benchmark::{build_truth_map_pub, compute_metrics_pub};
use crate::call;
use crate::count;
use crate::gc_correct::{gc_correct_with_seqs_params, load_fasta, GcParams};
use crate::io::{self};
use crate::segment;

/// Parse a params label string back into GcParams.
/// Labels are written by GcParams::label() in gc_correct.rs.
fn parse_params(method: &str, params: &str) -> Result<GcParams> {
    // Helper: extract a value by key from "key=val key2=val2"
    let get = |key: &str| -> Option<&str> {
        params
            .split_whitespace()
            .find_map(|tok| tok.strip_prefix(&format!("{key}=")))
    };

    match method {
        "loess" => {
            let span = get("span")
                .ok_or_else(|| anyhow::anyhow!("missing span"))?
                .parse::<f64>()?;
            Ok(GcParams::Loess { span })
        }
        "quantile" => {
            let n_buckets = get("buckets")
                .ok_or_else(|| anyhow::anyhow!("missing buckets"))?
                .parse::<usize>()?;
            let quantile = get("q")
                .ok_or_else(|| anyhow::anyhow!("missing q"))?
                .parse::<f64>()?;
            Ok(GcParams::Quantile {
                n_buckets,
                quantile,
            })
        }
        "modal" => {
            let n_bands = get("bands")
                .ok_or_else(|| anyhow::anyhow!("missing bands"))?
                .parse::<usize>()?;
            let bw_mult = get("bw")
                .ok_or_else(|| anyhow::anyhow!("missing bw"))?
                .parse::<f64>()?;
            let smooth_radius = get("r")
                .ok_or_else(|| anyhow::anyhow!("missing r"))?
                .parse::<usize>()?;
            Ok(GcParams::Modal {
                n_bands,
                bw_mult,
                smooth_radius,
            })
        }
        "hmm" => {
            let n_states = get("states")
                .ok_or_else(|| anyhow::anyhow!("missing states"))?
                .parse::<usize>()?;
            let iters = get("iters")
                .ok_or_else(|| anyhow::anyhow!("missing iters"))?
                .parse::<usize>()?;
            let self_trans = get("st")
                .ok_or_else(|| anyhow::anyhow!("missing st"))?
                .parse::<f64>()?;
            Ok(GcParams::Hmm {
                n_states,
                iters,
                self_trans,
            })
        }
        "markov" => {
            let weight = get("weight")
                .ok_or_else(|| anyhow::anyhow!("missing weight"))?
                .parse::<f64>()?;
            Ok(GcParams::Markov { weight })
        }
        other => anyhow::bail!("Unknown method: {}", other),
    }
}

/// Load grid_best.tsv → Vec<(method, params_label)>
fn load_best_params(grid_best_path: &str) -> Result<Vec<(String, String)>> {
    use std::io::BufRead;
    let file = std::fs::File::open(grid_best_path)?;
    let reader = std::io::BufReader::new(file);
    let mut out = vec![];
    for (i, line) in reader.lines().enumerate() {
        let line = line?;
        if i == 0 {
            continue;
        } // header
        let cols: Vec<&str> = line.splitn(7, '\t').collect();
        if cols.len() >= 2 {
            out.push((cols[0].to_string(), cols[1].to_string()));
        }
    }
    Ok(out)
}

pub fn run_final_benchmark(
    bam: &str,
    fasta: &str,
    bin_size: u64,
    truth_path: &str,
    grid_best_path: &str,
    outdir: &str,
    min_mapq: u8,
) -> Result<()> {
    std::fs::create_dir_all(outdir)?;

    eprintln!("[final] Loading best params from: {grid_best_path}");
    let best = load_best_params(grid_best_path)?;
    for (m, p) in &best {
        eprintln!("        {m:<12} → {p}");
    }

    eprintln!("\n[final] Counting reads ({bin_size}-bp bins, min_mapq={min_mapq})…");
    let t0 = Instant::now();
    let counts = count::count_reads(bam, bin_size, min_mapq)?;
    eprintln!(
        "        {} bins in {:.1}s",
        counts.len(),
        t0.elapsed().as_secs_f64()
    );

    eprintln!("[final] Loading FASTA (once)…");
    let t0 = Instant::now();
    let seqs = load_fasta(fasta)?;
    eprintln!(
        "        {} chroms in {:.1}s",
        seqs.len(),
        t0.elapsed().as_secs_f64()
    );

    eprintln!("[final] Loading truth: {truth_path}");
    let truth = io::read_cn_calls(truth_path)?;
    let truth_map = build_truth_map_pub(&truth, bin_size);
    eprintln!("        {} truth segments\n", truth.len());

    let mut rows = vec![];

    for (method, params_label) in &best {
        let params = match parse_params(method, params_label) {
            Ok(p) => p,
            Err(e) => {
                eprintln!("  [skip] {method}: {e}");
                continue;
            }
        };

        eprintln!("[final] {method} ({params_label})…");
        let t_start = Instant::now();

        let corrected = gc_correct_with_seqs_params(&counts, &seqs, &params)?;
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
            "        pearson_r={:.4}  rmse={:.4}  cn_acc={:.1}%  segs={}  time={:.1}s",
            metrics.pearson_r,
            metrics.rmse,
            metrics.cn_accuracy * 100.0,
            calls.len(),
            elapsed
        );

        // Write per-method CN profile
        let out_path = Path::new(outdir).join(format!("final_{method}.cn_profile.tsv"));
        io::write_cn_calls(&out_path, &calls)?;

        rows.push((
            method.clone(),
            params_label.clone(),
            calls.len(),
            metrics.pearson_r,
            metrics.rmse,
            metrics.cn_accuracy,
            elapsed,
        ));
    }

    // Write summary
    let summary_path = Path::new(outdir).join("final_benchmark_summary.tsv");
    {
        use std::io::Write;
        let mut f = std::fs::File::create(&summary_path)?;
        writeln!(
            f,
            "method\tparams\tn_segments\tpearson_r\trmse\tcn_accuracy\truntime_s"
        )?;
        for (m, p, n, r, rmse, acc, t) in &rows {
            writeln!(f, "{m}\t{p}\t{n}\t{r:.6}\t{rmse:.6}\t{acc:.6}\t{t:.2}")?;
        }
    }

    // Print final table
    eprintln!("\n{}", "─".repeat(90));
    eprintln!(
        "{:<12} {:<42} {:>10} {:>10} {:>10}",
        "method", "params", "pearson_r", "cn_acc%", "time_s"
    );
    eprintln!("{}", "─".repeat(90));
    let mut sorted = rows.clone();
    sorted.sort_by(|a, b| b.3.partial_cmp(&a.3).unwrap());
    for (m, p, _, r, _, acc, t) in &sorted {
        eprintln!("{m:<12} {p:<42} {r:>10.4} {:>9.1}% {t:>10.1}", acc * 100.0);
    }
    eprintln!("\n[final] Summary → {}", summary_path.display());

    Ok(())
}
