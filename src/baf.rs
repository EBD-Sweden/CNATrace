//! BAF (B-allele frequency) allele-imbalance classifier — an opt-in, WGS-only
//! QC layer on top of the coverage-based CN calls.
//!
//! ## Why
//! Coverage alone cannot tell a true amplification (CN≥4) from a coverage
//! artifact, nor can it see a copy-neutral loss-of-heterozygosity (LOH) event
//! (both parental copies replaced by one — total copies still 2, but the
//! allelic balance is gone). The allele balance at heterozygous germline SNPs
//! carries that orthogonal information: at a balanced diploid locus the two
//! alleles are read ~50/50 (BAF≈0.5); amplification or LOH skews that ratio.
//!
//! ## Method (reproduces the validated 2026-06-10 prototype)
//! For a set of het SNPs we compute **f030** = the fraction whose BAF sits more
//! than `imbalance` (default 0.30) away from 0.5 — i.e. the fraction of clearly
//! allele-imbalanced sites. A balanced diploid region has a low f030; an
//! amplified or LOH region has a high one.
//!
//! We establish a **diploid baseline** f030 from the CN=2 segments of a
//! reference chromosome (default chr15; falls back to genome-wide CN=2), then
//! z-score each segment's f030 against it using the binomial standard error
//! `sqrt(p(1-p)/n)`. Each segment gets:
//!   - `cov_call` from its CN state (coverage):  ≤1 DEL · 2 DIPLOID · 3 GAIN · ≥4 AMP
//!   - `baf_call` from its z-score:  z>+t IMBALANCED · z<−t LOW_BAF · else BALANCED
//!   - `combined_call`, the QC verdict:
//!       CN≥4 + IMBALANCED → HIGH_CONF_AMP     (real amplification)
//!       CN≥4 + BALANCED   → ARTIFACT_OR_CN3   (coverage gain not backed by allele skew)
//!       CN=2 + IMBALANCED → LOH_COPYNEUTRAL   (copy-neutral LOH the depth signal misses)
//!       CN=2 + BALANCED   → DIPLOID
//!       CN=3              → GAIN
//!       CN≤1              → DELETION
//! Segments with too few SNPs to judge are reported with baf_call = NA.

use crate::io::CallStatus;
use anyhow::{bail, Context, Result};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Write};

use crate::io::CnCall;

/// A heterozygous germline SNP with its per-allele read depths in one sample.
#[derive(Debug, Clone)]
pub struct HetSnp {
    pub chrom: String,
    pub pos: u64,
    pub ref_ad: u32,
    pub alt_ad: u32,
}

impl HetSnp {
    fn depth(&self) -> u32 {
        self.ref_ad + self.alt_ad
    }
    /// B-allele frequency = alt / total depth. Caller guarantees depth > 0.
    fn baf(&self) -> f64 {
        self.alt_ad as f64 / self.depth() as f64
    }
}

/// Tunable parameters for the classifier. Defaults reproduce the validated run.
#[derive(Debug, Clone)]
pub struct BafParams {
    /// |BAF − 0.5| above which a SNP counts as imbalanced (f030 → 0.30).
    pub imbalance: f64,
    /// |z| above which a segment's f030 is called IMBALANCED / LOW_BAF.
    pub z_threshold: f64,
    /// Chromosome whose CN=2 segments define the diploid f030 baseline.
    pub baseline_chrom: String,
    /// Minimum het SNPs in a segment before its BAF is judged (else NA).
    pub min_snps_per_segment: usize,
}

impl Default for BafParams {
    fn default() -> Self {
        Self {
            imbalance: 0.30,
            z_threshold: 3.0,
            baseline_chrom: "chr15".to_string(),
            min_snps_per_segment: 10,
        }
    }
}

/// One output row: a CN segment annotated with its allele-balance verdict.
#[derive(Debug, Clone)]
pub struct BafSegmentCall {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
    pub cn_state: i32,
    pub n_snps: usize,
    pub f030: f64,
    /// z-score of f030 vs the diploid baseline; None when n_snps is too small.
    pub z_score: Option<f64>,
    pub cov_call: String,
    pub baf_call: String,
    pub combined_call: String,
}

/// Result of a classification run: the per-segment calls plus the baseline used.
pub struct BafResult {
    pub calls: Vec<BafSegmentCall>,
    pub baseline_f030: f64,
    pub baseline_n_segments: usize,
    pub baseline_source: String,
}

/// Read a het-SNP allele-depth TSV. Tab-separated; a header line and any line
/// starting with '#' are skipped. Accepted column layouts:
///   chrom  pos  ref_ad  alt_ad        (4 columns)
///   chrom  pos  ref,alt               (3 columns; AD field as emitted by `bcftools query -f '%CHROM\t%POS\t[%AD]\n'`)
/// SNPs with total depth < `min_depth`, or unparseable depths, are dropped.
pub fn read_het_snps(path: &str, min_depth: u32) -> Result<Vec<HetSnp>> {
    let file = File::open(path).with_context(|| format!("Cannot open SNP file: {path}"))?;
    let reader = BufReader::new(file);
    let mut out = Vec::new();
    let mut skipped = 0usize;

    for line in reader.lines() {
        let line = line?;
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 3 {
            continue;
        }
        // pos must be numeric — this also skips a header row automatically.
        let pos: u64 = match cols[1].parse() {
            Ok(p) => p,
            Err(_) => continue,
        };
        let (ref_ad, alt_ad) = if cols.len() >= 4 && !cols[2].contains(',') {
            match (cols[2].parse::<u32>(), cols[3].parse::<u32>()) {
                (Ok(r), Ok(a)) => (r, a),
                _ => {
                    skipped += 1;
                    continue;
                }
            }
        } else {
            // 3-column AD form "ref,alt" (bcftools %AD)
            let mut it = cols[2].split(',');
            match (
                it.next().and_then(|s| s.parse::<u32>().ok()),
                it.next().and_then(|s| s.parse::<u32>().ok()),
            ) {
                (Some(r), Some(a)) => (r, a),
                _ => {
                    skipped += 1;
                    continue;
                }
            }
        };
        if ref_ad + alt_ad < min_depth || ref_ad + alt_ad == 0 {
            continue;
        }
        out.push(HetSnp {
            chrom: cols[0].to_string(),
            pos,
            ref_ad,
            alt_ad,
        });
    }
    if skipped > 0 {
        eprintln!("      Warning: skipped {skipped} SNP lines with unparseable allele depths");
    }
    anyhow::ensure!(
        !out.is_empty(),
        "No usable het SNPs in {path} (need columns 'chrom pos ref_ad alt_ad' and depth ≥ {min_depth})"
    );
    Ok(out)
}

/// f030 = fraction of SNPs whose BAF is more than `imbalance` away from 0.5.
fn f030(snps: &[&HetSnp], imbalance: f64) -> f64 {
    if snps.is_empty() {
        return 0.0;
    }
    let n_imb = snps
        .iter()
        .filter(|s| (s.baf() - 0.5).abs() > imbalance)
        .count();
    n_imb as f64 / snps.len() as f64
}

fn cov_call(cn_state: i32) -> &'static str {
    if cn_state <= 1 {
        "DEL"
    } else if cn_state == 2 {
        "DIPLOID"
    } else if cn_state == 3 {
        "GAIN"
    } else {
        "AMP"
    }
}

/// Classify every CN segment by allele balance. Pure (no file IO) for testing.
pub fn classify(snps: &[HetSnp], calls: &[CnCall], params: &BafParams) -> Result<BafResult> {
    if calls.is_empty() {
        bail!("CN profile has no segments");
    }
    // Index SNPs per chromosome, sorted by position, for fast range lookup.
    let mut by_chrom: HashMap<&str, Vec<&HetSnp>> = HashMap::new();
    for s in snps {
        by_chrom.entry(s.chrom.as_str()).or_default().push(s);
    }
    for v in by_chrom.values_mut() {
        v.sort_by_key(|s| s.pos);
    }

    // SNPs whose position falls within [start, end] of a segment.
    let snps_in = |chrom: &str, start: u64, end: u64| -> Vec<&HetSnp> {
        match by_chrom.get(chrom) {
            None => Vec::new(),
            Some(v) => {
                let lo = v.partition_point(|s| s.pos < start);
                let hi = v.partition_point(|s| s.pos <= end);
                v[lo..hi].to_vec()
            }
        }
    };

    // ── Diploid baseline: mean f030 over CN=2 segments of the baseline chrom ──
    // (matches the validated prototype). Fall back to genome-wide CN=2 if the
    // baseline chromosome has too few informative segments.
    let baseline_from = |restrict_chrom: Option<&str>| -> (Vec<f64>, ()) {
        let mut vals = Vec::new();
        for c in calls.iter().filter(|c| c.cn_state == 2) {
            if let Some(rc) = restrict_chrom {
                if c.chrom != rc {
                    continue;
                }
            }
            let seg_snps = snps_in(&c.chrom, c.start, c.end);
            if seg_snps.len() >= params.min_snps_per_segment {
                vals.push(f030(&seg_snps, params.imbalance));
            }
        }
        (vals, ())
    };

    let (mut base_vals, _) = baseline_from(Some(&params.baseline_chrom));
    let mut baseline_source = format!("{} CN=2 segments", params.baseline_chrom);
    if base_vals.len() < 3 {
        let (genome_vals, _) = baseline_from(None);
        if genome_vals.len() > base_vals.len() {
            eprintln!(
                "      BAF: only {} informative CN=2 segment(s) on {} — using genome-wide CN=2 baseline instead",
                base_vals.len(),
                params.baseline_chrom
            );
            base_vals = genome_vals;
            baseline_source = "genome-wide CN=2 segments".to_string();
        }
    }
    anyhow::ensure!(
        !base_vals.is_empty(),
        "Cannot establish a diploid BAF baseline: no CN=2 segment has ≥ {} het SNPs. \
Provide more SNPs, lower --min-snps-per-segment, or a --baseline-chrom with a diploid region.",
        params.min_snps_per_segment
    );
    let baseline_n = base_vals.len();
    let baseline_p = base_vals.iter().sum::<f64>() / baseline_n as f64;
    // Guard the binomial SE against a degenerate baseline of exactly 0 or 1.
    let p_for_se = baseline_p.clamp(1e-4, 1.0 - 1e-4);

    // ── Per-segment classification ──────────────────────────────────────────
    let mut out = Vec::with_capacity(calls.len());
    for c in calls {
        let seg_snps = snps_in(&c.chrom, c.start, c.end);
        let n = seg_snps.len();
        let f = f030(&seg_snps, params.imbalance);
        let cov = cov_call(c.cn_state).to_string();

        let (z_opt, baf_call) = if n < params.min_snps_per_segment {
            (None, "NA".to_string())
        } else {
            let se = (p_for_se * (1.0 - p_for_se) / n as f64).sqrt();
            let z = if se > 0.0 { (f - baseline_p) / se } else { 0.0 };
            let call = if z > params.z_threshold {
                "IMBALANCED"
            } else if z < -params.z_threshold {
                "LOW_BAF"
            } else {
                "BALANCED"
            };
            (Some(z), call.to_string())
        };

        let imbalanced = baf_call == "IMBALANCED";
        let combined = match (c.cn_state, baf_call.as_str()) {
            (_, "NA") => cov.clone(), // not enough SNPs — fall back to coverage call
            (cn, _) if cn >= 4 && imbalanced => "HIGH_CONF_AMP".to_string(),
            (cn, _) if cn >= 4 => "ARTIFACT_OR_CN3".to_string(),
            (3, _) => "GAIN".to_string(),
            (2, _) if imbalanced => "LOH_COPYNEUTRAL".to_string(),
            (2, _) => "DIPLOID".to_string(),
            (cn, _) if cn <= 1 => "DELETION".to_string(),
            _ => cov.clone(),
        };

        out.push(BafSegmentCall {
            chrom: c.chrom.clone(),
            start: c.start,
            end: c.end,
            cn_state: c.cn_state,
            n_snps: n,
            f030: f,
            z_score: z_opt,
            cov_call: cov,
            baf_call,
            combined_call: combined,
        });
    }

    Ok(BafResult {
        calls: out,
        baseline_f030: baseline_p,
        baseline_n_segments: baseline_n,
        baseline_source,
    })
}

/// Write the per-segment BAF calls as a commented TSV.
pub fn write_baf_calls(path: &str, result: &BafResult, params: &BafParams) -> Result<()> {
    let mut file = File::create(path).with_context(|| format!("Cannot create {path}"))?;
    writeln!(
        file,
        "# CNATrace BAF allele-imbalance calls (WGS)\n\
# Diploid baseline ({}): mean_f030={:.4}  n_segments={}\n\
# imbalance={:.2}  z_threshold={:.1}  min_snps_per_segment={}\n\
# combined_call: HIGH_CONF_AMP=CN≥4+imbalanced · ARTIFACT_OR_CN3=CN≥4+balanced · LOH_COPYNEUTRAL=CN2+imbalanced · DIPLOID · GAIN · DELETION",
        result.baseline_source,
        result.baseline_f030,
        result.baseline_n_segments,
        params.imbalance,
        params.z_threshold,
        params.min_snps_per_segment,
    )?;
    writeln!(
        file,
        "chrom\tstart\tend\tcn_state\tn_snps\tf030\tz_score\tcov_call\tbaf_call\tcombined_call"
    )?;
    for c in &result.calls {
        let z = c
            .z_score
            .map(|z| format!("{z:.3}"))
            .unwrap_or_else(|| "NA".to_string());
        writeln!(
            file,
            "{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{}",
            c.chrom,
            c.start,
            c.end,
            c.cn_state,
            c.n_snps,
            c.f030,
            z,
            c.cov_call,
            c.baf_call,
            c.combined_call,
        )?;
    }
    Ok(())
}

/// End-to-end: read SNPs + CN profile, classify, write output. Returns a short
/// summary count of each combined_call for the CLI to log.
pub fn run_baf(
    snps_path: &str,
    cn_profile_path: &str,
    output_path: &str,
    min_depth: u32,
    params: &BafParams,
) -> Result<HashMap<String, usize>> {
    let snps = read_het_snps(snps_path, min_depth)?;
    eprintln!("      {} het SNPs (depth ≥ {})", snps.len(), min_depth);
    let calls = crate::io::read_cn_calls(cn_profile_path)
        .with_context(|| format!("Cannot read CN profile: {cn_profile_path}"))?;
    let result = classify(&snps, &calls, params)?;
    eprintln!(
        "      Diploid baseline f030 = {:.4} ({}, n={})",
        result.baseline_f030, result.baseline_source, result.baseline_n_segments
    );
    write_baf_calls(output_path, &result, params)?;

    let mut summary: HashMap<String, usize> = HashMap::new();
    for c in &result.calls {
        *summary.entry(c.combined_call.clone()).or_default() += 1;
    }
    Ok(summary)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Build a het SNP with a target BAF at a given depth.
    fn snp(chrom: &str, pos: u64, alt_frac: f64, depth: u32) -> HetSnp {
        let alt = (alt_frac * depth as f64).round() as u32;
        HetSnp {
            chrom: chrom.into(),
            pos,
            ref_ad: depth - alt,
            alt_ad: alt,
        }
    }

    fn cn(chrom: &str, start: u64, end: u64, cn_state: i32) -> CnCall {
        CnCall {
            chrom: chrom.into(),
            start,
            end,
            log2_ratio: 0.0,
            cn_state,
            status: CallStatus::Called,
        }
    }

    /// Balanced SNPs (BAF≈0.5) → low f030; skewed SNPs (BAF≈0.2/0.8) → high f030.
    #[test]
    fn f030_separates_balanced_from_skewed() {
        let balanced: Vec<HetSnp> = (0..20).map(|i| snp("chr1", i, 0.5, 30)).collect();
        let brefs: Vec<&HetSnp> = balanced.iter().collect();
        assert!(f030(&brefs, 0.30) < 0.05);

        let skewed: Vec<HetSnp> = (0..20)
            .map(|i| snp("chr1", i, if i % 2 == 0 { 0.15 } else { 0.85 }, 30))
            .collect();
        let srefs: Vec<&HetSnp> = skewed.iter().collect();
        assert!(f030(&srefs, 0.30) > 0.9);
    }

    #[test]
    fn amplified_and_imbalanced_is_high_conf_amp() {
        // chr15 diploid baseline region (balanced) + a chr5 CN=5 imbalanced segment.
        let mut snps = Vec::new();
        for i in 0..40 {
            snps.push(snp("chr15", 1000 + i * 100, 0.5, 30)); // baseline: balanced
        }
        for i in 0..40 {
            let baf = if i % 2 == 0 { 0.2 } else { 0.8 }; // amplified: skewed
            snps.push(snp("chr5", 1000 + i * 100, baf, 30));
        }
        let calls = vec![
            cn("chr15", 0, 100_000, 2), // baseline segment
            cn("chr5", 0, 100_000, 5),  // amplified segment
        ];
        let res = classify(&snps, &calls, &BafParams::default()).unwrap();
        let chr5 = res.calls.iter().find(|c| c.chrom == "chr5").unwrap();
        assert_eq!(chr5.baf_call, "IMBALANCED");
        assert_eq!(chr5.combined_call, "HIGH_CONF_AMP");
        assert!(res.baseline_f030 < 0.1);
    }

    #[test]
    fn amplified_but_balanced_is_artifact_or_cn3() {
        let mut snps = Vec::new();
        for i in 0..40 {
            snps.push(snp("chr15", 1000 + i * 100, 0.5, 30)); // baseline
        }
        for i in 0..40 {
            snps.push(snp("chr5", 1000 + i * 100, 0.5, 30)); // "amplified" but balanced
        }
        let calls = vec![cn("chr15", 0, 100_000, 2), cn("chr5", 0, 100_000, 5)];
        let res = classify(&snps, &calls, &BafParams::default()).unwrap();
        let chr5 = res.calls.iter().find(|c| c.chrom == "chr5").unwrap();
        assert_eq!(chr5.baf_call, "BALANCED");
        assert_eq!(chr5.combined_call, "ARTIFACT_OR_CN3");
    }

    #[test]
    fn copy_neutral_loh_detected_at_cn2() {
        let mut snps = Vec::new();
        for i in 0..40 {
            snps.push(snp("chr15", 1000 + i * 100, 0.5, 30)); // baseline balanced
        }
        for i in 0..40 {
            let baf = if i % 2 == 0 { 0.1 } else { 0.9 }; // CN=2 but strongly imbalanced
            snps.push(snp("chr5", 1000 + i * 100, baf, 30));
        }
        let calls = vec![cn("chr15", 0, 100_000, 2), cn("chr5", 0, 100_000, 2)];
        let res = classify(&snps, &calls, &BafParams::default()).unwrap();
        let chr5 = res.calls.iter().find(|c| c.chrom == "chr5").unwrap();
        assert_eq!(chr5.combined_call, "LOH_COPYNEUTRAL");
    }

    #[test]
    fn low_snp_segment_reports_na() {
        let mut snps: Vec<HetSnp> = (0..40)
            .map(|i| snp("chr15", 1000 + i * 100, 0.5, 30))
            .collect();
        snps.push(snp("chr5", 500, 0.2, 30)); // only 1 SNP on chr5
        let calls = vec![cn("chr15", 0, 100_000, 2), cn("chr5", 0, 100_000, 5)];
        let res = classify(&snps, &calls, &BafParams::default()).unwrap();
        let chr5 = res.calls.iter().find(|c| c.chrom == "chr5").unwrap();
        assert_eq!(chr5.baf_call, "NA");
        assert!(chr5.z_score.is_none());
        assert_eq!(chr5.combined_call, "AMP"); // falls back to coverage call
    }

    #[test]
    fn read_het_snps_parses_both_layouts() {
        use std::io::Write as _;
        let dir = std::env::temp_dir();
        let p4 = dir.join(format!("baf4_{}.tsv", std::process::id()));
        let mut f = File::create(&p4).unwrap();
        writeln!(f, "chrom\tpos\tref_ad\talt_ad").unwrap(); // header (skipped)
        writeln!(f, "chr1\t100\t10\t10").unwrap();
        writeln!(f, "# comment").unwrap();
        writeln!(f, "chr1\t200\t1\t1").unwrap(); // depth 2 → dropped at min_depth 3
        drop(f);
        let snps = read_het_snps(p4.to_str().unwrap(), 3).unwrap();
        assert_eq!(snps.len(), 1);
        assert_eq!(snps[0].pos, 100);
        assert!((snps[0].baf() - 0.5).abs() < 1e-9);
        let _ = std::fs::remove_file(&p4);

        let p3 = dir.join(format!("baf3_{}.tsv", std::process::id()));
        let mut f = File::create(&p3).unwrap();
        writeln!(f, "chr2\t300\t4,12").unwrap(); // %AD form
        drop(f);
        let snps = read_het_snps(p3.to_str().unwrap(), 3).unwrap();
        assert_eq!(snps.len(), 1);
        assert_eq!((snps[0].ref_ad, snps[0].alt_ad), (4, 12));
        let _ = std::fs::remove_file(&p3);
    }
}
