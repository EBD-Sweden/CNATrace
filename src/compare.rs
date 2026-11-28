//! Task 12: cross-modality CN consistency comparison.
//!
//! Rebins two cn_profile.tsv files to fixed-width bins and computes per-chromosome
//! and genome-wide agreement (Pearson r, RMSE, mean |Δcn_state|) on matched bins.

use std::collections::BTreeMap;
use std::path::Path;

use anyhow::Result;

use crate::io::{read_cn_calls, CallStatus, CnCall};

/// Bins with log2_ratio below this in either profile are dropped (mappability floor).
const LOG2_FLOOR: f64 = -3.5;

/// Canonical human chromosomes (chr1–22, chrX, chrY).
fn human_chroms() -> Vec<String> {
    let mut v: Vec<String> = (1..=22).map(|i| format!("chr{i}")).collect();
    v.push("chrX".to_string());
    v.push("chrY".to_string());
    v
}

/// Canonical mouse chromosomes (chr1–19, chrX, chrY).
fn mouse_chroms() -> Vec<String> {
    let mut v: Vec<String> = (1..=19).map(|i| format!("chr{i}")).collect();
    v.push("chrX".to_string());
    v.push("chrY".to_string());
    v
}

/// A chromosome under its UCSC name, so `1` in one profile and `chr1` in the other match.
fn ucsc_name(chrom: &str) -> String {
    if chrom.starts_with("chr") {
        chrom.to_string()
    } else {
        format!("chr{chrom}")
    }
}

/// Auto-detect organism from the chrom names present. Mouse has no chr20–22.
/// Returns the canonical chromosome set to keep.
fn canonical_chroms(calls_a: &[CnCall], calls_b: &[CnCall]) -> Vec<String> {
    let has_high_autosome = calls_a
        .iter()
        .chain(calls_b.iter())
        .any(|c| matches!(ucsc_name(&c.chrom).as_str(), "chr20" | "chr21" | "chr22"));
    if has_high_autosome {
        human_chroms()
    } else {
        mouse_chroms()
    }
}

/// One rebinned chromosome: dense per-bin log2_ratio / cn_state, with `None` for
/// uncovered bins.
struct RebinnedChrom {
    log2: Vec<Option<f64>>,
    cn: Vec<Option<i32>>,
}

/// Rebin one chromosome's segments into fixed-width bins. For each bin, the value
/// comes from the segment with the largest overlap; uncovered bins stay `None`.
fn rebin_chrom(segments: &[&CnCall], bin_size: u64) -> RebinnedChrom {
    let chrom_end = segments.iter().map(|s| s.end).max().unwrap_or(0);
    let n_bins = (chrom_end / bin_size + 1) as usize;
    let mut log2 = vec![None; n_bins];
    let mut cn = vec![None; n_bins];
    // Track the best (largest) overlap seen for each bin so far.
    let mut best_overlap = vec![0u64; n_bins];

    for seg in segments {
        if seg.end <= seg.start {
            continue;
        }
        let first_bin = (seg.start / bin_size) as usize;
        let last_bin = ((seg.end - 1) / bin_size) as usize;
        for bin in first_bin..=last_bin {
            let bin_start = bin as u64 * bin_size;
            let bin_end = bin_start + bin_size;
            let overlap = seg
                .end
                .min(bin_end)
                .saturating_sub(seg.start.max(bin_start));
            if overlap > best_overlap[bin] {
                best_overlap[bin] = overlap;
                log2[bin] = Some(seg.log2_ratio);
                cn[bin] = Some(seg.cn_state);
            }
        }
    }

    RebinnedChrom { log2, cn }
}

/// Group calls by chromosome, keeping only canonical chromosomes.
fn group_by_chrom<'a>(calls: &'a [CnCall], keep: &[String]) -> BTreeMap<String, Vec<&'a CnCall>> {
    let mut map: BTreeMap<String, Vec<&CnCall>> = BTreeMap::new();
    for c in calls {
        let name = ucsc_name(&c.chrom);
        if keep.contains(&name) {
            map.entry(name).or_default().push(c);
        }
    }
    map
}

/// Pearson correlation. Returns NaN if n < 2 or either series has zero variance.
fn pearson(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len();
    if n < 2 {
        return f64::NAN;
    }
    let nf = n as f64;
    let mean_x = xs.iter().sum::<f64>() / nf;
    let mean_y = ys.iter().sum::<f64>() / nf;
    let mut cov = 0.0;
    let mut var_x = 0.0;
    let mut var_y = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mean_x;
        let dy = y - mean_y;
        cov += dx * dy;
        var_x += dx * dx;
        var_y += dy * dy;
    }
    if var_x == 0.0 || var_y == 0.0 {
        return f64::NAN;
    }
    cov / (var_x.sqrt() * var_y.sqrt())
}

fn rmse(xs: &[f64], ys: &[f64]) -> f64 {
    if xs.is_empty() {
        return f64::NAN;
    }
    let sse: f64 = xs
        .iter()
        .zip(ys.iter())
        .map(|(&x, &y)| (x - y) * (x - y))
        .sum();
    (sse / xs.len() as f64).sqrt()
}

fn mean_abs(deltas: &[f64]) -> f64 {
    if deltas.is_empty() {
        return f64::NAN;
    }
    deltas.iter().map(|d| d.abs()).sum::<f64>() / deltas.len() as f64
}

/// Per-chromosome metric row.
struct ChromMetric {
    chrom: String,
    n_bins: usize,
    pearson_r: f64,
    rmse: f64,
    mean_abs_delta_cn: f64,
}

/// Format a bin size in bp as a short human label (e.g. 1_000_000 → "1 Mb").
fn bin_size_label(bin_size: u64) -> String {
    if bin_size % 1_000_000 == 0 {
        format!("{} Mb", bin_size / 1_000_000)
    } else if bin_size % 1_000 == 0 {
        format!("{} kb", bin_size / 1_000)
    } else {
        format!("{bin_size} bp")
    }
}

pub fn run_compare(
    profile_a: &str,
    profile_b: &str,
    bin_size: u64,
    output: Option<&str>,
) -> Result<()> {
    anyhow::ensure!(bin_size > 0, "--bin-size must be > 0");
    anyhow::ensure!(
        Path::new(profile_a).exists(),
        "--profile-a file not found: {profile_a}"
    );
    anyhow::ensure!(
        Path::new(profile_b).exists(),
        "--profile-b file not found: {profile_b}"
    );

    let calls_a = read_cn_calls(profile_a)?;
    let calls_b = read_cn_calls(profile_b)?;

    let keep = canonical_chroms(&calls_a, &calls_b);
    let by_chrom_a = group_by_chrom(&calls_a, &keep);
    let by_chrom_b = group_by_chrom(&calls_b, &keep);

    let mut per_chrom: Vec<ChromMetric> = Vec::new();
    // Genome-wide pooled matched bins.
    let mut all_log2_a: Vec<f64> = Vec::new();
    let mut all_log2_b: Vec<f64> = Vec::new();
    let mut all_delta_cn: Vec<f64> = Vec::new();

    // Iterate canonical chroms in canonical order for deterministic output.
    for chrom in &keep {
        let (segs_a, segs_b) = match (by_chrom_a.get(chrom), by_chrom_b.get(chrom)) {
            (Some(a), Some(b)) => (a, b),
            _ => continue, // chrom missing from one profile → no matched bins
        };
        let rebinned_a = rebin_chrom(segs_a, bin_size);
        let rebinned_b = rebin_chrom(segs_b, bin_size);

        let n_bins = rebinned_a.log2.len().min(rebinned_b.log2.len());
        let mut log2_a: Vec<f64> = Vec::new();
        let mut log2_b: Vec<f64> = Vec::new();
        let mut delta_cn: Vec<f64> = Vec::new();

        for bin in 0..n_bins {
            let (la, lb) = match (rebinned_a.log2[bin], rebinned_b.log2[bin]) {
                (Some(la), Some(lb)) => (la, lb),
                _ => continue, // not matched in both profiles
            };
            // Mappability floor: skip bins with very low log2 in either profile.
            if la < LOG2_FLOOR || lb < LOG2_FLOOR {
                continue;
            }
            log2_a.push(la);
            log2_b.push(lb);
            if let (Some(ca), Some(cb)) = (rebinned_a.cn[bin], rebinned_b.cn[bin]) {
                delta_cn.push((ca - cb) as f64);
            }
        }

        if log2_a.is_empty() {
            continue;
        }

        per_chrom.push(ChromMetric {
            chrom: chrom.clone(),
            n_bins: log2_a.len(),
            pearson_r: pearson(&log2_a, &log2_b),
            rmse: rmse(&log2_a, &log2_b),
            mean_abs_delta_cn: mean_abs(&delta_cn),
        });

        all_log2_a.extend_from_slice(&log2_a);
        all_log2_b.extend_from_slice(&log2_b);
        all_delta_cn.extend_from_slice(&delta_cn);
    }

    let gw_n = all_log2_a.len();
    let gw_pearson = pearson(&all_log2_a, &all_log2_b);
    let gw_rmse = rmse(&all_log2_a, &all_log2_b);
    let gw_delta = mean_abs(&all_delta_cn);

    // Genome-wide summary → stdout, exact required format.
    println!("cnatrace compare");
    println!("  Profile A : {profile_a}");
    println!("  Profile B : {profile_b}");
    println!("  Bin size  : {}", bin_size_label(bin_size));
    println!("  Bins      : {gw_n}");
    println!("  Pearson r : {gw_pearson:.4}");
    println!("  RMSE      : {gw_rmse:.4}");
    println!("  Mean |ΔCN|: {gw_delta:.4}");

    // Human-readable summary → stderr.
    eprintln!(
        "compare: {} bins across {} chromosomes (bin size {})",
        gw_n,
        per_chrom.len(),
        bin_size_label(bin_size)
    );
    eprintln!(
        "compare: genome-wide Pearson r={:.4} RMSE={:.4} mean|ΔCN|={:.4}",
        gw_pearson, gw_rmse, gw_delta
    );

    if let Some(out_path) = output {
        use std::io::Write;
        let mut file = std::fs::File::create(out_path)?;
        writeln!(file, "chrom\tn_bins\tpearson_r\trmse\tmean_abs_delta_cn")?;
        for m in &per_chrom {
            writeln!(
                file,
                "{}\t{}\t{:.6}\t{:.6}\t{:.6}",
                m.chrom, m.n_bins, m.pearson_r, m.rmse, m.mean_abs_delta_cn
            )?;
        }
        eprintln!("Wrote per-chromosome metrics → {out_path}");
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn call(chrom: &str, start: u64, end: u64, log2: f64, cn: i32) -> CnCall {
        CnCall {
            chrom: chrom.to_string(),
            start,
            end,
            log2_ratio: log2,
            cn_state: cn,
            status: CallStatus::Called,
        }
    }

    #[test]
    fn pearson_perfect_correlation() {
        let xs = [1.0, 2.0, 3.0, 4.0];
        let ys = [2.0, 4.0, 6.0, 8.0];
        assert!((pearson(&xs, &ys) - 1.0).abs() < 1e-9);
    }

    #[test]
    fn pearson_handles_small_n() {
        assert!(pearson(&[1.0], &[2.0]).is_nan());
        assert!(pearson(&[], &[]).is_nan());
    }

    #[test]
    fn rebin_assigns_largest_overlap() {
        // bin 0 = [0,100). Segment a covers [0,30), segment b covers [30,100).
        // b has the larger overlap (70 vs 30) → bin 0 takes b's value.
        let a = call("chr1", 0, 30, 0.1, 2);
        let b = call("chr1", 30, 100, 0.9, 3);
        let segs = vec![&a, &b];
        let rb = rebin_chrom(&segs, 100);
        assert_eq!(rb.log2[0], Some(0.9));
        assert_eq!(rb.cn[0], Some(3));
    }

    #[test]
    fn mouse_detection_when_no_high_autosomes() {
        let a = vec![call("chr19", 0, 100, 0.0, 2)];
        let b = vec![call("chr1", 0, 100, 0.0, 2)];
        let keep = canonical_chroms(&a, &b);
        assert!(keep.contains(&"chr19".to_string()));
        assert!(!keep.contains(&"chr20".to_string()));
    }

    #[test]
    fn profiles_with_and_without_the_chr_prefix_share_chromosomes() {
        let bare = vec![call("1", 0, 100, 0.0, 2), call("22", 0, 100, 0.5, 3)];
        let named = vec![call("chr1", 0, 100, 0.0, 2), call("chr22", 0, 100, 0.5, 3)];
        let keep = canonical_chroms(&bare, &named);
        assert_eq!(keep.len(), 24);
        let grouped = group_by_chrom(&bare, &keep);
        assert_eq!(
            grouped.keys().collect::<Vec<_>>(),
            group_by_chrom(&named, &keep).keys().collect::<Vec<_>>()
        );
        assert_eq!(grouped.len(), 2);
    }

    #[test]
    fn human_detection_with_chr22() {
        let a = vec![call("chr22", 0, 100, 0.0, 2)];
        let b = vec![call("chr1", 0, 100, 0.0, 2)];
        let keep = canonical_chroms(&a, &b);
        assert!(keep.contains(&"chr22".to_string()));
    }
}
