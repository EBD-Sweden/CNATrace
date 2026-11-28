/// Step 2 – GC correction with pluggable algorithms.
///
/// Available methods (select via --method flag):
///
///   loess       LOESS locally-weighted regression (default, current baseline)
///   quantile    GC-bin quantile normalisation  (non-parametric, robust)
///   modal       Modal regression per GC bin     (QDNAseq-style)
///   markov      k-mer Markov sequence model     (context-aware, novel)
///   (hmm was removed from this stage — it is a segmenter, see segment::segment_hmm)
///
/// All methods produce the same output: log2 ratio per bin vs genome median.
use anyhow::{bail, Result};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};

use crate::io::{BinCount, BinStatus, CorrectedBin};

// ─────────────────────────────────────────────────────────────────────────────
// Method selector
// ─────────────────────────────────────────────────────────────────────────────

#[derive(Debug, Clone, PartialEq)]
pub enum GcMethod {
    None,
    Loess,
    Quantile,
    Modal,
    Markov,
    Hmm,
}

impl GcMethod {
    pub fn from_str(s: &str) -> Result<Self> {
        match s.to_lowercase().as_str() {
            "none" => Ok(Self::None),
            "loess" => Ok(Self::Loess),
            "quantile" => Ok(Self::Quantile),
            "modal" => Ok(Self::Modal),
            "markov" => Ok(Self::Markov),
            // Deliberately not selectable. hmm normalises each bin by its own
            // fitted depth state, and a run of elevated depth *is* an
            // amplification — so it removes the copy-number signal it is meant to
            // preserve (~8% retained on a test ChIP sample). The model is useful,
            // but as a segmenter: see --segmenter hmm. The variant is retained for
            // the benchmark/grid-search tools, which construct it directly to
            // evaluate methods against each other.
            "hmm" => bail!(
                "'hmm' is not a GC-correction method: it normalises each bin by its own \
fitted depth state, which removes most copy-number signal. For HMM segmentation use \
`--gc-method loess --segmenter hmm` instead."
            ),
            other => bail!(
                "Unknown GC correction method '{}'. Options: none, loess, quantile, modal, markov",
                other
            ),
        }
    }

    pub fn name(&self) -> &'static str {
        match self {
            Self::None => "none",
            Self::Loess => "loess",
            Self::Quantile => "quantile",
            Self::Modal => "modal",
            Self::Markov => "markov",
            Self::Hmm => "hmm",
        }
    }
}

/// Auto-select a GC-correction method when the user passes `--assay` without
/// `--method`. Sources: GC benchmark 2026-05-21 + cross-assay benchmark 2026-05-29
/// (18 samples, 6 methods, `gc_benchmark/final_*/benchmark_summary.tsv`).
///
/// Defaults (v0.6.2, 2026-06-06):
///   ChIP                         → hmm   (best r in GC benchmark)
///   CUTTAG                       → modal (modal outperformed loess on sparse-coverage data)
///   RADICL                       → loess (behaves like WGS in GC structure; modal hurt RMSE +0.032)
///   CUTRUN, RNAseq               → none  (GC correction hurts these assays; correction adds noise)
///   WGS, ATAC, HiC, CAGE, GPSeq → loess (standard; biggest lift on ATAC)
///   unknown / None               → loess (safe default)
///
/// Case-insensitive prefix matching for ChIP variants.
pub fn auto_method_for_assay(assay: Option<&str>) -> GcMethod {
    match assay.map(str::to_ascii_lowercase).as_deref() {
        // ChIP defaults to loess like most assays. It previously auto-selected
        // hmm, which made a bare `--assay ChIP` run behave very differently from
        // every manuscript ChIP result (all of which passed loess explicitly).
        // hmm remains available via --gc-method hmm.
        Some("chip") | Some("chipseq") | Some("chip-seq") => GcMethod::Loess,
        Some("cuttag") | Some("cut&tag") => GcMethod::Modal,
        Some("radicl") => GcMethod::Loess,
        Some("cutrun") | Some("cut&run") => GcMethod::None,
        Some("rnaseq") | Some("rna-seq") | Some("rna") => GcMethod::None,
        _ => GcMethod::Loess,
    }
}

/// The FASTA sequence of an input contig. The two naming schemes of one assembly are
/// the same chromosome: `1` and `chr1`, `MT` and `chrM`.
fn sequence_of<'a>(seqs: &'a HashMap<String, Vec<u8>>, chrom: &str) -> Option<&'a Vec<u8>> {
    if let Some(seq) = seqs.get(chrom) {
        return Some(seq);
    }
    let other = match chrom {
        "MT" => "chrM".to_string(),
        "chrM" => "MT".to_string(),
        _ => match chrom.strip_prefix("chr") {
            Some(bare) => bare.to_string(),
            None => format!("chr{chrom}"),
        },
    };
    seqs.get(&other)
}

/// Load a FASTA file into memory. Returns chrom → uppercase bases.
/// Call once and reuse across methods to avoid loading the genome N times.
pub fn load_fasta(path: &str) -> Result<HashMap<String, Vec<u8>>> {
    read_fasta(path)
}

/// Compute Pearson r² between GC content and log(count+1) over the given bins.
/// Used by A2 (skip-GC-if-bias-weak): if r² is below the threshold, GC correction
/// would add noise rather than remove it, so skip and return the uncorrected path.
pub fn gc_bias_r_squared(bins: &[BinCount], gc_per_bin: &[f64]) -> f64 {
    let n = bins.len();
    if n < 2 || gc_per_bin.len() != n {
        return 0.0;
    }
    let log_counts: Vec<f64> = bins.iter().map(|b| ((b.count + 1) as f64).ln()).collect();
    let mean_x: f64 = gc_per_bin.iter().sum::<f64>() / n as f64;
    let mean_y: f64 = log_counts.iter().sum::<f64>() / n as f64;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    let mut sxy = 0.0;
    for i in 0..n {
        let dx = gc_per_bin[i] - mean_x;
        let dy = log_counts[i] - mean_y;
        sxx += dx * dx;
        syy += dy * dy;
        sxy += dx * dy;
    }
    if sxx == 0.0 || syy == 0.0 {
        return 0.0;
    }
    let r = sxy / (sxx.sqrt() * syy.sqrt());
    r * r
}

/// Outcome of a GC correction call — exposes whether the A2 skip-weak-GC
/// check fired and what the measured r² was. The corrected bins are returned
/// in `bins`; consumers that don't care about the metadata can ignore it.
#[derive(Debug, Clone)]
pub struct GcCorrectOutcome {
    pub bins: Vec<CorrectedBin>,
    pub method_used: GcMethod,
    pub gc_bias_r2: f64,
    pub skipped_due_to_weak_bias: bool,
}

/// Run one GC-correction method given pre-loaded FASTA sequences.
/// Prefer this in loops (e.g. benchmark) to avoid re-reading the genome.
///
/// `bias_threshold` triggers A2: if `>0.0` and the measured GC–log(count) r²
/// is below it (and `method != None`), the correction is skipped and the
/// uncorrected (None) path is used instead.
pub fn gc_correct_with_seqs(
    bins: &[BinCount],
    seqs: &HashMap<String, Vec<u8>>,
    method: &GcMethod,
    bias_threshold: f64,
    peak_mask: Option<&[bool]>,
) -> Result<GcCorrectOutcome> {
    // Guard against silent chromosome-name mismatch (production audit HIGH #2):
    // if the FASTA uses '1/2/…' while the input uses 'chr1/chr2/…' (or vice
    // versa), every bin would fall back to gc=0.5 and GC correction becomes a
    // silent no-op. Detect it instead of returning wrong-but-successful output.
    if *method != GcMethod::None && !bins.is_empty() {
        let matched = bins
            .iter()
            .filter(|b| sequence_of(seqs, &b.chrom).is_some())
            .count();
        if matched == 0 {
            let example = bins.first().map(|b| b.chrom.as_str()).unwrap_or("?");
            anyhow::bail!(
                "None of the {} input bins lie on a sequence of the FASTA (e.g. contig '{}'). \
The FASTA is probably another assembly; use the one the input was aligned to.",
                bins.len(),
                example
            );
        } else if (matched as f64) < 0.5 * bins.len() as f64 {
            eprintln!(
                "      Warning: only {}/{} bins matched a FASTA contig; the rest use gc=0.5 \
(uncorrected). Possible partial chromosome-naming mismatch — check reference vs input contig names.",
                matched,
                bins.len()
            );
        }
    }

    let gc_per_bin: Vec<f64> = bins
        .iter()
        .map(|b| {
            sequence_of(seqs, &b.chrom)
                .map(|seq| gc_content(seq, b.start as usize, b.end as usize))
                .unwrap_or(0.5)
        })
        .collect();

    let r2 = gc_bias_r_squared(bins, &gc_per_bin);
    let skip = bias_threshold > 0.0 && *method != GcMethod::None && r2 < bias_threshold;
    let effective_method = if skip { GcMethod::None } else { method.clone() };
    let mask = peak_mask.unwrap_or(&[]);

    let corrected = match effective_method {
        GcMethod::None => bins.iter().map(|b| b.count as f64).collect(),
        GcMethod::Loess => correct_loess(bins, &gc_per_bin, mask),
        GcMethod::Quantile => correct_quantile(bins, &gc_per_bin),
        GcMethod::Modal => correct_modal(bins, &gc_per_bin, mask),
        GcMethod::Markov => correct_markov(bins, seqs),
        GcMethod::Hmm => correct_hmm(bins),
    };

    Ok(GcCorrectOutcome {
        bins: to_log2_ratios(bins, &corrected)?,
        method_used: effective_method,
        gc_bias_r2: r2,
        skipped_due_to_weak_bias: skip,
    })
}

/// Convenience wrapper: load FASTA then correct. Use for single-method calls.
/// When method is `None`, fasta_path is ignored. See `gc_correct_with_seqs`
/// for `bias_threshold` semantics.
pub fn gc_correct(
    bins: &[BinCount],
    fasta_path: &str,
    method: &GcMethod,
    bias_threshold: f64,
    peak_mask: Option<&[bool]>,
) -> Result<GcCorrectOutcome> {
    if *method == GcMethod::None {
        let corrected: Vec<f64> = bins.iter().map(|b| b.count as f64).collect();
        return Ok(GcCorrectOutcome {
            bins: to_log2_ratios(bins, &corrected)?,
            method_used: GcMethod::None,
            gc_bias_r2: 0.0,
            skipped_due_to_weak_bias: false,
        });
    }
    let seqs = read_fasta(fasta_path)?;
    gc_correct_with_seqs(bins, &seqs, method, bias_threshold, peak_mask)
}

// ─────────────────────────────────────────────────────────────────────────────
// Parameterised variants for grid search
// ─────────────────────────────────────────────────────────────────────────────

/// All tunable parameters for each method — used by the grid-search subcommand.
#[derive(Debug, Clone)]
pub enum GcParams {
    None,
    Loess {
        span: f64,
    },
    Quantile {
        n_buckets: usize,
        quantile: f64,
    },
    Modal {
        n_bands: usize,
        bw_mult: f64,
        smooth_radius: usize,
    },
    Hmm {
        n_states: usize,
        iters: usize,
        self_trans: f64,
    },
    Markov {
        weight: f64,
    },
}

impl GcParams {
    pub fn label(&self) -> String {
        match self {
            Self::None => "none".to_string(),
            Self::Loess { span } => format!("span={span:.2}"),
            Self::Quantile {
                n_buckets,
                quantile,
            } => format!("buckets={n_buckets} q={quantile:.2}"),
            Self::Modal {
                n_bands,
                bw_mult,
                smooth_radius,
            } => format!("bands={n_bands} bw={bw_mult:.2} r={smooth_radius}"),
            Self::Hmm {
                n_states,
                iters,
                self_trans,
            } => format!("states={n_states} iters={iters} st={self_trans:.2}"),
            Self::Markov { weight } => format!("weight={weight:.2}"),
        }
    }
}

/// Run one correction using explicit GcParams (for grid search).
pub fn gc_correct_with_seqs_params(
    bins: &[BinCount],
    seqs: &HashMap<String, Vec<u8>>,
    params: &GcParams,
) -> Result<Vec<CorrectedBin>> {
    let gc_per_bin: Vec<f64> = bins
        .iter()
        .map(|b| {
            sequence_of(seqs, &b.chrom)
                .map(|seq| gc_content(seq, b.start as usize, b.end as usize))
                .unwrap_or(0.5)
        })
        .collect();

    let corrected = match params {
        GcParams::Loess { span } => correct_loess_p(bins, &gc_per_bin, *span),
        GcParams::Quantile {
            n_buckets,
            quantile,
        } => correct_quantile_p(bins, &gc_per_bin, *n_buckets, *quantile),
        GcParams::Modal {
            n_bands,
            bw_mult,
            smooth_radius,
        } => correct_modal_p(bins, &gc_per_bin, *n_bands, *bw_mult, *smooth_radius),
        GcParams::Hmm {
            n_states,
            iters,
            self_trans,
        } => correct_hmm_p(bins, *n_states, *iters, *self_trans),
        GcParams::Markov { weight } => correct_markov_p(bins, seqs, *weight),
        GcParams::None => bins.iter().map(|b| b.count as f64).collect(),
    };

    to_log2_ratios(bins, &corrected)
}

// ── Parameterised implementations ──────────────────────────────────────────────────────────

fn correct_loess_p(bins: &[BinCount], gc: &[f64], span: f64) -> Vec<f64> {
    let (xs, ys): (Vec<f64>, Vec<f64>) = bins
        .iter()
        .zip(gc)
        .filter(|(b, _)| b.count > 0)
        .map(|(b, &g)| (g, b.count as f64))
        .unzip();
    if xs.is_empty() {
        return vec![1.0; bins.len()];
    }
    let predicted = loess_predict(&xs, &ys, gc, span);
    bins.iter()
        .zip(&predicted)
        .map(|(b, &p)| if p > 0.0 { b.count as f64 / p } else { 0.0 })
        .collect()
}

fn correct_quantile_p(bins: &[BinCount], gc: &[f64], n_buckets: usize, quantile: f64) -> Vec<f64> {
    let bucket_of: Vec<usize> = gc
        .iter()
        .map(|&g| ((g * n_buckets as f64) as usize).min(n_buckets - 1))
        .collect();
    let mut global: Vec<f64> = bins
        .iter()
        .filter(|b| b.count > 0)
        .map(|b| b.count as f64)
        .collect();
    global.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let gn = global.len();

    let mut result = vec![0.0_f64; bins.len()];
    for bkt in 0..n_buckets {
        let mut indices: Vec<usize> = (0..bins.len())
            .filter(|&i| bucket_of[i] == bkt && bins[i].count > 0)
            .collect();
        if indices.is_empty() {
            continue;
        }
        indices.sort_by_key(|&i| bins[i].count);
        let n = indices.len();
        // Use specified quantile of the global distribution as reference
        let ref_val = global[((quantile * gn as f64) as usize).min(gn - 1)];
        for &i in &indices {
            result[i] = bins[i].count as f64 / ref_val.max(1e-3);
        }
        // Quantile-normalise within bucket
        for (rank, &i) in indices.iter().enumerate() {
            result[i] = global[(rank * gn / n).min(gn - 1)];
        }
    }
    result
}

fn correct_modal_p(
    bins: &[BinCount],
    gc: &[f64],
    n_bands: usize,
    bw_mult: f64,
    smooth_radius: usize,
) -> Vec<f64> {
    let mut bands: Vec<Vec<f64>> = vec![vec![]; n_bands];
    for (b, &g) in bins.iter().zip(gc) {
        if b.count > 0 {
            bands[((g * n_bands as f64) as usize).min(n_bands - 1)].push(b.count as f64);
        }
    }
    let modes: Vec<f64> = bands.iter().map(|v| kernel_mode_bw(v, bw_mult)).collect();
    let smoothed: Vec<f64> = (0..n_bands)
        .map(|i| {
            let lo = i.saturating_sub(smooth_radius);
            let hi = (i + smooth_radius).min(n_bands - 1);
            let vals: Vec<f64> = (lo..=hi)
                .filter(|&j| modes[j] > 0.0)
                .map(|j| modes[j])
                .collect();
            if vals.is_empty() {
                1.0
            } else {
                vals.iter().sum::<f64>() / vals.len() as f64
            }
        })
        .collect();
    bins.iter()
        .zip(gc)
        .map(|(b, &g)| {
            let bkt = ((g * n_bands as f64) as usize).min(n_bands - 1);
            let s = smoothed[bkt].max(1.0);
            b.count as f64 / s
        })
        .collect()
}

fn kernel_mode_bw(values: &[f64], bw_mult: f64) -> f64 {
    if values.is_empty() {
        return 1.0;
    }
    if values.len() == 1 {
        return values[0];
    }
    let n = values.len() as f64;
    let mean = values.iter().sum::<f64>() / n;
    let std = (values.iter().map(|&v| (v - mean).powi(2)).sum::<f64>() / n).sqrt();
    let h = (bw_mult * 0.9 * std * n.powf(-0.2)).max(1e-10);
    let lo = values.iter().cloned().fold(f64::INFINITY, f64::min);
    let hi = values.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    (0..=200usize)
        .map(|i| lo + (hi - lo) * i as f64 / 200.0)
        .map(|x| {
            let d: f64 = values
                .iter()
                .map(|&v| (-(v - x).powi(2) / (2.0 * h * h)).exp())
                .sum();
            (d, x)
        })
        .max_by(|a, b| a.0.partial_cmp(&b.0).unwrap())
        .map(|(_, x)| x)
        .unwrap_or(mean)
}

fn correct_hmm_p(bins: &[BinCount], n_states: usize, iters: usize, self_trans: f64) -> Vec<f64> {
    let log_depths: Vec<f64> = bins
        .iter()
        .map(|b| {
            if b.count > 0 {
                (b.count as f64).ln()
            } else {
                f64::NEG_INFINITY
            }
        })
        .collect();
    let obs_nz: Vec<f64> = log_depths
        .iter()
        .cloned()
        .filter(|v| v.is_finite())
        .collect();
    if obs_nz.is_empty() {
        return vec![1.0; bins.len()];
    }
    let mut hmm = GaussianHmm::new_with_trans(n_states, &obs_nz, self_trans);
    hmm.baum_welch(&obs_nz, iters);
    let path = hmm.viterbi(&log_depths);
    // Every correct_*_p returns count / expected — the bin's own measurement
    // divided by the modelled background. The HMM state mean is the *expected*
    // depth, so divide by it. (Returning the state mean itself would discard the
    // per-bin measurement and quantise every bin to one of `n_states` values,
    // leaving cn_bins.tsv with no per-bin signal at all.)
    // Empty bins return 0.0 so to_log2_ratios assigns them log2 = -5.
    bins.iter()
        .zip(&path)
        .map(|(b, &st)| {
            if b.count == 0 {
                0.0
            } else {
                b.count as f64 / hmm.mu[st].exp().max(1e-6)
            }
        })
        .collect()
}

fn correct_markov_p(bins: &[BinCount], seqs: &HashMap<String, Vec<u8>>, weight: f64) -> Vec<f64> {
    let model = build_markov_model(seqs);
    let expected: Vec<f64> = bins
        .iter()
        .map(|b| {
            sequence_of(seqs, &b.chrom)
                .map(|seq| markov_expected(seq, b.start as usize, b.end as usize, &model))
                .unwrap_or(1.0)
                .max(1e-3)
                .powf(weight) // weight controls how strongly Markov expected modulates correction
        })
        .collect();
    let mut obs_nz: Vec<f64> = bins
        .iter()
        .filter(|b| b.count > 0)
        .map(|b| b.count as f64)
        .collect();
    let mut exp_nz: Vec<f64> = bins
        .iter()
        .zip(&expected)
        .filter(|(b, _)| b.count > 0)
        .map(|(_, &e)| e)
        .collect();
    let obs_med = median(&mut obs_nz);
    let exp_med = median(&mut exp_nz);
    let scale = if exp_med > 0.0 {
        obs_med / exp_med
    } else {
        1.0
    };
    bins.iter()
        .zip(&expected)
        .map(|(b, &e)| b.count as f64 / (e * scale).max(1e-3))
        .collect()
}

// ─────────────────────────────────────────────────────────────────────────────
// Shared utilities
// ─────────────────────────────────────────────────────────────────────────────

fn read_fasta(path: &str) -> Result<HashMap<String, Vec<u8>>> {
    // Sniff the gzip magic bytes (0x1f 0x8b) so a .fa.gz / .fa.bgz reference is
    // decompressed transparently. Previously a gzipped FASTA was read as raw
    // bytes and silently produced garbage GC content — see production audit HIGH #3.
    let mut magic = [0u8; 2];
    {
        use std::io::Read;
        let n = File::open(path)?.read(&mut magic)?;
        magic.iter_mut().skip(n).for_each(|b| *b = 0);
    }
    let is_gzip = magic == [0x1f, 0x8b];
    let file = File::open(path)?;
    let reader: Box<dyn BufRead> = if is_gzip {
        Box::new(BufReader::new(flate2::read::MultiGzDecoder::new(file)))
    } else {
        Box::new(BufReader::new(file))
    };

    let mut seqs: HashMap<String, Vec<u8>> = HashMap::new();
    let mut current: Option<String> = None;

    for line in reader.lines() {
        let line = line?;
        if line.starts_with('>') {
            let name = line
                .strip_prefix('>')
                .unwrap_or("")
                .split_whitespace()
                .next()
                .unwrap_or("")
                .to_string();
            current = Some(name.clone());
            seqs.entry(name).or_default();
        } else if let Some(ref c) = current {
            seqs.get_mut(c)
                .unwrap()
                .extend(line.bytes().map(|b| b.to_ascii_uppercase()));
        }
    }
    anyhow::ensure!(
        !seqs.is_empty(),
        "FASTA '{path}' yielded no sequences — is it a valid FASTA (plain or gzipped)?"
    );
    Ok(seqs)
}

fn gc_content(seq: &[u8], start: usize, end: usize) -> f64 {
    let end = end.min(seq.len());
    if start >= end {
        return 0.5;
    }
    let sl = &seq[start..end];
    let gc = sl.iter().filter(|&&b| b == b'G' || b == b'C').count();
    let valid = sl.iter().filter(|&&b| b != b'N').count();
    if valid == 0 {
        0.5
    } else {
        gc as f64 / valid as f64
    }
}

/// Median of a mutable slice (sorts in place).
fn median(v: &mut [f64]) -> f64 {
    if v.is_empty() {
        return 1.0;
    }
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    v[v.len() / 2]
}

/// Convert corrected counts → log2 ratio relative to the genome-wide median.
fn to_log2_ratios(bins: &[BinCount], corrected: &[f64]) -> Result<Vec<CorrectedBin>> {
    let mut nz: Vec<f64> = bins
        .iter()
        .zip(corrected)
        .filter(|(b, &c)| b.count > 0 && c > 0.0)
        .map(|(_, &c)| c)
        .collect();
    let med = median(&mut nz);

    Ok(bins
        .iter()
        .zip(corrected)
        .map(|(b, &c)| {
            let log2 = if b.count == 0 || c <= 0.0 || med <= 0.0 {
                -5.0
            } else {
                (c / med).log2().clamp(-5.0, 5.0)
            };
            // Carry the exclusion reason. A bin the user blacklisted and a bin with
            // no reads both land on -5, and before v0.7.3 that was all the output
            // said — so a masked pericentromere was indistinguishable from an
            // assembly gap in every downstream consumer.
            // Only an Ok bin with no reads becomes Nocov. Masked and Lowdepth
            // already say why they are zero and must not be relabelled.
            let status = match b.status {
                BinStatus::Ok if b.count == 0 || c <= 0.0 => BinStatus::Nocov,
                other => other,
            };
            CorrectedBin {
                chrom: b.chrom.clone(),
                start: b.start,
                end: b.end,
                log2_ratio: log2,
                status,
            }
        })
        .collect())
}

// ─────────────────────────────────────────────────────────────────────────────
// Method 1 – LOESS (locally-weighted regression, tricubic kernel)
// ─────────────────────────────────────────────────────────────────────────────

fn loess_predict(xs: &[f64], ys: &[f64], queries: &[f64], span: f64) -> Vec<f64> {
    let n = xs.len();
    let k = ((span * n as f64).ceil() as usize).max(2).min(n);

    queries
        .iter()
        .map(|&qx| {
            let mut dists: Vec<(f64, f64)> = xs
                .iter()
                .zip(ys)
                .map(|(&x, &y)| ((x - qx).abs(), y))
                .collect();
            dists.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());

            let max_d = dists[k - 1].0.max(1e-10);
            let (sw, swy) = dists
                .iter()
                .take(k)
                .fold((0.0_f64, 0.0_f64), |(sw, swy), &(d, y)| {
                    let u = (d / max_d).min(1.0);
                    let w = (1.0 - u * u * u).powi(3);
                    (sw + w, swy + w * y)
                });
            if sw > 0.0 {
                swy / sw
            } else {
                ys.iter().sum::<f64>() / n as f64
            }
        })
        .collect()
}

fn correct_loess(bins: &[BinCount], gc: &[f64], peak_mask: &[bool]) -> Vec<f64> {
    // Fit in log2 space so extreme amplifications don't skew the GC curve.
    // A3: exclude peak-overlapping bins from the fit; apply model to all bins.
    let (xs, ys): (Vec<f64>, Vec<f64>) = bins
        .iter()
        .zip(gc)
        .enumerate()
        .filter(|(i, (b, _))| b.count > 0 && !peak_mask.get(*i).copied().unwrap_or(false))
        .map(|(_, (b, &g))| (g, (b.count as f64).log2()))
        .unzip();

    if xs.is_empty() {
        return vec![1.0; bins.len()];
    }

    let predicted_log2 = loess_predict(&xs, &ys, gc, 0.3);
    bins.iter()
        .zip(&predicted_log2)
        .map(|(b, &p)| {
            if b.count > 0 {
                b.count as f64 / 2f64.powf(p)
            } else {
                0.0
            }
        })
        .collect()
}

// ─────────────────────────────────────────────────────────────────────────────
// Method 2 – GC-bin quantile normalisation
// ─────────────────────────────────────────────────────────────────────────────

fn correct_quantile(bins: &[BinCount], gc: &[f64]) -> Vec<f64> {
    const N_BUCKETS: usize = 100;

    let bucket_of: Vec<usize> = gc
        .iter()
        .map(|&g| ((g * N_BUCKETS as f64) as usize).min(N_BUCKETS - 1))
        .collect();

    let mut global: Vec<f64> = bins
        .iter()
        .filter(|b| b.count > 0)
        .map(|b| b.count as f64)
        .collect();
    global.sort_by(|a, b| a.partial_cmp(b).unwrap());

    let mut result = vec![0.0_f64; bins.len()];
    for bkt in 0..N_BUCKETS {
        let mut indices: Vec<usize> = (0..bins.len())
            .filter(|&i| bucket_of[i] == bkt && bins[i].count > 0)
            .collect();
        if indices.is_empty() {
            continue;
        }
        indices.sort_by_key(|&i| bins[i].count);
        let n = indices.len();
        let gn = global.len();
        for (rank, &i) in indices.iter().enumerate() {
            result[i] = global[(rank * gn / n).min(gn - 1)];
        }
    }
    result
}

// ─────────────────────────────────────────────────────────────────────────────
// Method 3 – Modal regression (QDNAseq-style)
// ─────────────────────────────────────────────────────────────────────────────

fn kernel_mode(values: &[f64]) -> f64 {
    if values.is_empty() {
        return 1.0;
    }
    if values.len() == 1 {
        return values[0];
    }

    let n = values.len() as f64;
    let mean = values.iter().sum::<f64>() / n;
    let std = (values.iter().map(|&v| (v - mean).powi(2)).sum::<f64>() / n).sqrt();
    let h = (0.9 * std * n.powf(-0.2)).max(1e-10);

    let lo = values.iter().cloned().fold(f64::INFINITY, f64::min);
    let hi = values.iter().cloned().fold(f64::NEG_INFINITY, f64::max);

    (0..=200usize)
        .map(|i| lo + (hi - lo) * i as f64 / 200.0)
        .map(|x| {
            let d: f64 = values
                .iter()
                .map(|&v| (-(v - x).powi(2) / (2.0 * h * h)).exp())
                .sum();
            (d, x)
        })
        .max_by(|a, b| a.0.partial_cmp(&b.0).unwrap())
        .map(|(_, x)| x)
        .unwrap_or(mean)
}

fn correct_modal(bins: &[BinCount], gc: &[f64], peak_mask: &[bool]) -> Vec<f64> {
    const N_BANDS: usize = 40;

    // A3: build GC-band histograms from non-peak bins only; apply to all bins.
    let mut bands: Vec<Vec<f64>> = vec![vec![]; N_BANDS];
    for (i, (b, &g)) in bins.iter().zip(gc).enumerate() {
        if b.count > 0 && !peak_mask.get(i).copied().unwrap_or(false) {
            bands[((g * N_BANDS as f64) as usize).min(N_BANDS - 1)].push(b.count as f64);
        }
    }

    let modes: Vec<f64> = bands.iter().map(|v| kernel_mode(v)).collect();
    let smoothed: Vec<f64> = (0..N_BANDS)
        .map(|i| {
            let lo = i.saturating_sub(3);
            let hi = (i + 3).min(N_BANDS - 1);
            let vals: Vec<f64> = (lo..=hi)
                .filter(|&j| modes[j] > 0.0)
                .map(|j| modes[j])
                .collect();
            if vals.is_empty() {
                1.0
            } else {
                vals.iter().sum::<f64>() / vals.len() as f64
            }
        })
        .collect();

    bins.iter()
        .zip(gc)
        .map(|(b, &g)| {
            let expected = smoothed[((g * N_BANDS as f64) as usize).min(N_BANDS - 1)].max(1e-3);
            b.count as f64 / expected
        })
        .collect()
}

// ─────────────────────────────────────────────────────────────────────────────
// Method 4 – k-mer Markov sequence model
// ─────────────────────────────────────────────────────────────────────────────

fn base_idx(b: u8) -> usize {
    match b {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => 4,
    }
}

fn build_markov_model(seqs: &HashMap<String, Vec<u8>>) -> HashMap<[u8; 2], [f64; 4]> {
    let mut counts: HashMap<[u8; 2], [u64; 4]> = HashMap::new();
    for seq in seqs.values() {
        for w in seq.windows(3) {
            let ci = base_idx(w[2]);
            if ci == 4 {
                continue;
            }
            counts.entry([w[0], w[1]]).or_insert([0u64; 4])[ci] += 1;
        }
    }
    counts
        .into_iter()
        .map(|(k, v)| {
            let total = v.iter().sum::<u64>() as f64;
            let probs = if total > 0.0 {
                [
                    v[0] as f64 / total,
                    v[1] as f64 / total,
                    v[2] as f64 / total,
                    v[3] as f64 / total,
                ]
            } else {
                [0.25; 4]
            };
            (k, probs)
        })
        .collect()
}

fn markov_expected(
    seq: &[u8],
    start: usize,
    end: usize,
    model: &HashMap<[u8; 2], [f64; 4]>,
) -> f64 {
    let end = end.min(seq.len());
    if start + 2 >= end {
        return 1.0;
    }
    let (mut log_p, mut valid) = (0.0_f64, 0usize);
    for w in seq[start..end].windows(3) {
        let ci = base_idx(w[2]);
        if ci == 4 {
            continue;
        }
        if let Some(probs) = model.get(&[w[0], w[1]]) {
            log_p += probs[ci].max(1e-10).ln();
            valid += 1;
        }
    }
    if valid == 0 {
        1.0
    } else {
        // (exp(log_p))^(1/n) * L  is mathematically equivalent to
        // exp(log_p / n) * L, but the first form underflows to 0.0 for any
        // realistic bin size (log_p ~ -n*ln(4) for n=100k → exp underflows).
        // Keeping the division inside the exponent avoids the underflow.
        (log_p / valid as f64).exp() * (end - start) as f64
    }
}

fn correct_markov(bins: &[BinCount], seqs: &HashMap<String, Vec<u8>>) -> Vec<f64> {
    let model = build_markov_model(seqs);
    let expected: Vec<f64> = bins
        .iter()
        .map(|b| {
            sequence_of(seqs, &b.chrom)
                .map(|seq| markov_expected(seq, b.start as usize, b.end as usize, &model))
                .unwrap_or(1.0)
                .max(1e-3)
        })
        .collect();

    let mut obs_nz: Vec<f64> = bins
        .iter()
        .filter(|b| b.count > 0)
        .map(|b| b.count as f64)
        .collect();
    let mut exp_nz: Vec<f64> = bins
        .iter()
        .zip(&expected)
        .filter(|(b, _)| b.count > 0)
        .map(|(_, &e)| e)
        .collect();
    let obs_med = median(&mut obs_nz);
    let exp_med = median(&mut exp_nz);
    let scale = if exp_med > 0.0 {
        obs_med / exp_med
    } else {
        1.0
    };

    bins.iter()
        .zip(&expected)
        .map(|(b, &e)| b.count as f64 / (e * scale).max(1e-3))
        .collect()
}

// ─────────────────────────────────────────────────────────────────────────────
// Method 5 – Gaussian HMM (Baum-Welch EM + Viterbi)
// ─────────────────────────────────────────────────────────────────────────────

pub(crate) struct GaussianHmm {
    n: usize,
    pi: Vec<f64>,
    trans: Vec<Vec<f64>>,
    mu: Vec<f64>,
    sigma: Vec<f64>,
}

impl GaussianHmm {
    fn new(n_states: usize, obs: &[f64]) -> Self {
        Self::new_with_trans(n_states, obs, 0.90)
    }

    pub(crate) fn new_with_trans(n_states: usize, obs: &[f64], self_trans: f64) -> Self {
        let lo = obs.iter().cloned().fold(f64::INFINITY, f64::min);
        let hi = obs.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let step = (hi - lo) / (n_states as f64 + 1.0);
        let mu = (0..n_states).map(|i| lo + step * (i + 1) as f64).collect();
        let sigma = vec![step * 0.5; n_states];
        let pi = vec![1.0 / n_states as f64; n_states];
        let sp = self_trans.clamp(0.5, 0.999);
        let op = (1.0 - sp) / (n_states as f64 - 1.0).max(1.0);
        let trans = (0..n_states)
            .map(|i| {
                (0..n_states)
                    .map(|j| if i == j { sp } else { op })
                    .collect()
            })
            .collect();
        Self {
            n: n_states,
            pi,
            trans,
            mu,
            sigma,
        }
    }

    fn emit(&self, x: f64, s: usize) -> f64 {
        let sig = self.sigma[s].max(1e-6);
        let z = (x - self.mu[s]) / sig;
        ((-0.5 * z * z).exp() / (sig * std::f64::consts::TAU.sqrt())).max(1e-300)
    }

    pub(crate) fn baum_welch(&mut self, obs: &[f64], iters: usize) {
        let (t, s) = (obs.len(), self.n);
        for _ in 0..iters {
            // Forward (log-space)
            let mut fwd = vec![vec![f64::NEG_INFINITY; s]; t];
            for j in 0..s {
                fwd[0][j] = self.pi[j].ln() + self.emit(obs[0], j).ln();
            }
            for i in 1..t {
                for j in 0..s {
                    let mx = (0..s)
                        .map(|k| fwd[i - 1][k] + self.trans[k][j].ln())
                        .fold(f64::NEG_INFINITY, f64::max);
                    let sm = (0..s)
                        .map(|k| (fwd[i - 1][k] + self.trans[k][j].ln() - mx).exp())
                        .sum::<f64>();
                    fwd[i][j] = mx + sm.ln() + self.emit(obs[i], j).ln();
                }
            }
            // Backward
            let mut bwd = vec![vec![0.0_f64; s]; t];
            for i in (0..t - 1).rev() {
                for j in 0..s {
                    let mx = (0..s)
                        .map(|k| {
                            self.trans[j][k].ln() + self.emit(obs[i + 1], k).ln() + bwd[i + 1][k]
                        })
                        .fold(f64::NEG_INFINITY, f64::max);
                    let sm = (0..s)
                        .map(|k| {
                            (self.trans[j][k].ln() + self.emit(obs[i + 1], k).ln() + bwd[i + 1][k]
                                - mx)
                                .exp()
                        })
                        .sum::<f64>();
                    bwd[i][j] = mx + sm.ln();
                }
            }
            // Gamma → re-estimate emissions
            for j in 0..s {
                let mut sum_g = 0.0_f64;
                let mut sum_go = 0.0_f64;
                let mut sum_go2 = 0.0_f64;
                for i in 0..t {
                    let log_norm = {
                        let mx = (0..s)
                            .map(|k| fwd[i][k] + bwd[i][k])
                            .fold(f64::NEG_INFINITY, f64::max);
                        mx + (0..s)
                            .map(|k| (fwd[i][k] + bwd[i][k] - mx).exp())
                            .sum::<f64>()
                            .ln()
                    };
                    let g = (fwd[i][j] + bwd[i][j] - log_norm).exp();
                    sum_g += g;
                    sum_go += g * obs[i];
                    sum_go2 += g * obs[i] * obs[i];
                }
                if sum_g > 1e-10 {
                    self.mu[j] = sum_go / sum_g;
                    self.sigma[j] = ((sum_go2 / sum_g - self.mu[j].powi(2)).sqrt()).max(0.01);
                }
            }
        }
    }

    pub(crate) fn viterbi(&self, obs: &[f64]) -> Vec<usize> {
        let (t, s) = (obs.len(), self.n);
        let mut dp = vec![vec![f64::NEG_INFINITY; s]; t];
        let mut ptr = vec![vec![0usize; s]; t];
        for j in 0..s {
            dp[0][j] = self.pi[j].ln() + self.emit(obs[0], j).ln();
        }
        for i in 1..t {
            for j in 0..s {
                let (bk, bv) = (0..s)
                    .map(|k| (k, dp[i - 1][k] + self.trans[k][j].ln()))
                    .max_by(|a, b| a.1.partial_cmp(&b.1).unwrap())
                    .unwrap();
                dp[i][j] = bv + self.emit(obs[i], j).ln();
                ptr[i][j] = bk;
            }
        }
        let mut path = vec![0usize; t];
        path[t - 1] = (0..s)
            .max_by(|&a, &b| dp[t - 1][a].partial_cmp(&dp[t - 1][b]).unwrap())
            .unwrap();
        for i in (0..t - 1).rev() {
            path[i] = ptr[i + 1][path[i + 1]];
        }
        path
    }
}

fn correct_hmm(bins: &[BinCount]) -> Vec<f64> {
    // Use -inf for truly empty bins so they don't corrupt training/Viterbi
    let log_depths: Vec<f64> = bins
        .iter()
        .map(|b| {
            if b.count > 0 {
                (b.count as f64).ln()
            } else {
                f64::NEG_INFINITY
            }
        })
        .collect();
    let obs_nz: Vec<f64> = log_depths
        .iter()
        .cloned()
        .filter(|v| v.is_finite())
        .collect();
    if obs_nz.is_empty() {
        return vec![1.0; bins.len()];
    }

    let mut hmm = GaussianHmm::new(6, &obs_nz);
    hmm.baum_welch(&obs_nz, 20);
    let path = hmm.viterbi(&log_depths);

    // The HMM state mean is the *expected* depth for the bin's state, so the
    // correction is count / expected — matching every other correct_* method,
    // which returns the bin's own measurement divided by its modelled
    // background. Returning the state mean instead would quantise every bin to
    // one of `n_states` values and wipe the per-bin signal out of cn_bins.tsv.
    // to_log2_ratios then normalises by the genome median and takes log2.
    // Empty bins return 0.0 so to_log2_ratios assigns them log2 = -5.
    bins.iter()
        .zip(&path)
        .map(|(b, &st)| {
            if b.count == 0 {
                0.0
            } else {
                b.count as f64 / hmm.mu[st].exp().max(1e-6)
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use std::time::{SystemTime, UNIX_EPOCH};

    #[test]
    fn gc_content_ignores_ns() {
        let seq = b"ANGCNN";
        let gc = gc_content(seq, 0, seq.len());
        assert!((gc - 0.6666666667).abs() < 1e-6);
    }

    // ─── A1: assay-aware auto-method selection ───
    #[test]
    fn auto_method_chip_picks_loess() {
        // ChIP used to auto-select hmm, which diverged sharply from every
        // manuscript ChIP run (all of which passed loess explicitly).
        assert_eq!(auto_method_for_assay(Some("ChIP")), GcMethod::Loess);
        assert_eq!(auto_method_for_assay(Some("chip")), GcMethod::Loess);
        assert_eq!(auto_method_for_assay(Some("CHIP-seq")), GcMethod::Loess);
    }

    /// The HMM correction must divide the bin count by the state mean, not
    /// replace it. Replacing collapsed every bin onto one of `n_states` values,
    /// so cn_bins.tsv carried no per-bin signal and plots showed no data points.
    #[test]
    fn hmm_preserves_per_bin_variation() {
        let mk = |c: u32, i: u64| BinCount {
            chrom: "chr1".into(),
            start: i * 100,
            end: i * 100 + 100,
            count: c as u64,
            gc: 0.5,
            status: BinStatus::Ok,
        };
        // Two depth regimes, each with real bin-to-bin scatter.
        let mut bins = Vec::new();
        for i in 0..60u64 {
            bins.push(mk(100 + (i % 7) as u32 * 3, i));
        }
        for i in 60..120u64 {
            bins.push(mk(400 + (i % 5) as u32 * 9, i));
        }
        let out = correct_hmm(&bins);
        let uniq = out
            .iter()
            .map(|v| format!("{v:.6}"))
            .collect::<std::collections::HashSet<_>>()
            .len();
        assert!(
            uniq > 10,
            "hmm quantised the bins to {uniq} distinct values — per-bin signal lost"
        );
    }

    #[test]
    fn auto_method_loess_assays() {
        for assay in ["WGS", "ATAC", "HiC", "CAGE", "GPSeq"] {
            assert_eq!(
                auto_method_for_assay(Some(assay)),
                GcMethod::Loess,
                "{} should default to loess",
                assay
            );
        }
    }

    #[test]
    fn auto_method_modal_assays() {
        for assay in ["CUTTAG"] {
            assert_eq!(
                auto_method_for_assay(Some(assay)),
                GcMethod::Modal,
                "{} should default to modal",
                assay
            );
        }
    }

    #[test]
    fn radicl_defaults_to_loess() {
        // v0.6.2: RADICL reverted to loess — modal hurt RMSE +0.032 in benchmark
        assert_eq!(auto_method_for_assay(Some("radicl")), GcMethod::Loess);
        assert_eq!(auto_method_for_assay(Some("RADICL")), GcMethod::Loess);
    }

    #[test]
    fn auto_method_none_assays() {
        for assay in ["CUTRUN", "RNAseq"] {
            assert_eq!(
                auto_method_for_assay(Some(assay)),
                GcMethod::None,
                "{} should default to none",
                assay
            );
        }
    }

    #[test]
    fn auto_method_no_assay_defaults_to_loess() {
        assert_eq!(auto_method_for_assay(None), GcMethod::Loess);
    }

    #[test]
    fn auto_method_unknown_assay_defaults_to_loess() {
        assert_eq!(auto_method_for_assay(Some("MysteryAssay")), GcMethod::Loess);
    }

    #[test]
    fn to_log2_ratios_uses_median_and_caps_empty_bins() {
        let bins = vec![
            BinCount {
                chrom: "chr1".into(),
                start: 0,
                end: 50,
                count: 10,
                gc: 0.0,
                status: BinStatus::Ok,
            },
            BinCount {
                chrom: "chr1".into(),
                start: 50,
                end: 100,
                count: 20,
                gc: 0.0,
                status: BinStatus::Ok,
            },
            BinCount {
                chrom: "chr1".into(),
                start: 100,
                end: 150,
                count: 0,
                gc: 0.0,
                status: BinStatus::Ok,
            },
        ];
        let corrected = to_log2_ratios(&bins, &[1.0, 2.0, 0.0]).unwrap();

        assert!((corrected[0].log2_ratio + 1.0).abs() < 1e-9);
        assert!(corrected[1].log2_ratio.abs() < 1e-9);
        assert_eq!(corrected[2].log2_ratio, -5.0);
    }

    #[test]
    fn load_fasta_reads_multiple_contigs() {
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let path = std::env::temp_dir().join(format!("cnatrace_fasta_{nanos}.fa"));
        fs::write(&path, b">chr1\nacgt\n>chr2 desc\nNNgc\n").unwrap();

        let seqs = load_fasta(path.to_str().unwrap()).unwrap();
        assert_eq!(seqs.get("chr1").unwrap(), b"ACGT");
        assert_eq!(seqs.get("chr2").unwrap(), b"NNGC");

        let _ = fs::remove_file(path);
    }

    #[test]
    fn gc_correct_errors_on_total_chrom_name_mismatch() {
        // No input contig is in the FASTA under either naming scheme: every bin would
        // fall back to gc=0.5 and correction would be a silent no-op. Must error instead.
        let bins = vec![
            BinCount {
                chrom: "scaffold_7".into(),
                start: 0,
                end: 50,
                count: 10,
                gc: 0.0,
                status: BinStatus::Ok,
            },
            BinCount {
                chrom: "scaffold_9".into(),
                start: 0,
                end: 50,
                count: 20,
                gc: 0.0,
                status: BinStatus::Ok,
            },
        ];
        let mut seqs: HashMap<String, Vec<u8>> = HashMap::new();
        seqs.insert("chr1".into(), b"ACGTACGTAC".to_vec());

        let res = gc_correct_with_seqs(&bins, &seqs, &GcMethod::Loess, 0.0, None);
        assert!(
            res.is_err(),
            "expected error on total chromosome-name mismatch"
        );

        // …but method=none never touches the FASTA, so it must still succeed.
        let ok = gc_correct_with_seqs(&bins, &seqs, &GcMethod::None, 0.0, None);
        assert!(
            ok.is_ok(),
            "method=none must not trigger the FASTA-match guard"
        );
    }

    #[test]
    fn input_without_the_chr_prefix_uses_the_chr_named_fasta() {
        let bins = |names: [&str; 2]| -> Vec<BinCount> {
            (0..40)
                .map(|i| BinCount {
                    chrom: names[i / 20].into(),
                    start: (i % 20) as u64 * 10,
                    end: (i % 20) as u64 * 10 + 10,
                    count: 50 + (i as u64 * 7) % 23,
                    gc: 0.0,
                    status: BinStatus::Ok,
                })
                .collect()
        };
        let mut seqs: HashMap<String, Vec<u8>> = HashMap::new();
        seqs.insert("chr1".into(), b"ACGTGGCCATATATGCGCGC".repeat(10));
        seqs.insert("chrM".into(), b"ATATATATGCATATATATAT".repeat(10));

        let named =
            gc_correct_with_seqs(&bins(["chr1", "chrM"]), &seqs, &GcMethod::Loess, 0.0, None)
                .unwrap();
        let bare =
            gc_correct_with_seqs(&bins(["1", "MT"]), &seqs, &GcMethod::Loess, 0.0, None).unwrap();
        let values = |o: &GcCorrectOutcome| o.bins.iter().map(|b| b.log2_ratio).collect::<Vec<_>>();
        assert_eq!(values(&named), values(&bare));
    }
}
