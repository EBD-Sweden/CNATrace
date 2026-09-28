/// Step 3 – Circular Binary Segmentation (CBS).
///
/// This is a pure-Rust implementation of the core CBS idea:
///   • Work chromosome by chromosome.
///   • Recursively find the single split that minimises within-segment variance
///     (equivalent to the t-statistic used in classic CBS).
///   • Stop when no split produces a t-statistic above the threshold, or the
///     remaining segment has fewer than min_bins bins.
///
/// B1 (2026-06-06): t_threshold and min_bins are now caller-supplied rather
/// than hard-coded. Use the public defaults (DEFAULT_T_THRESHOLD / DEFAULT_MIN_BINS)
/// when no assay-aware override is needed. Typical guidance:
///   WGS (high depth, fine segments wanted)  → t=3.0, min_bins=5  (default)
///   ATAC / ChIP (sparse, avoid over-seg)    → t=4.0, min_bins=8
use anyhow::Result;

use crate::gc_correct::GaussianHmm;
use crate::io::{BinStatus, CallStatus, CorrectedBin, Segment};

pub const DEFAULT_T_THRESHOLD: f64 = 3.0;
pub const DEFAULT_MIN_BINS: usize = 5;

fn mean(v: &[f64]) -> f64 {
    if v.is_empty() {
        return 0.0;
    }
    v.iter().sum::<f64>() / v.len() as f64
}

/// Compute the t-statistic for splitting slice at index `i` (left=[0..i], right=[i..n]).
fn t_stat(v: &[f64], i: usize) -> f64 {
    if i == 0 || i >= v.len() {
        return 0.0;
    }
    let left = &v[..i];
    let right = &v[i..];
    let n1 = left.len() as f64;
    let n2 = right.len() as f64;
    let m1 = mean(left);
    let m2 = mean(right);

    let var1: f64 = left.iter().map(|&x| (x - m1).powi(2)).sum::<f64>();
    let var2: f64 = right.iter().map(|&x| (x - m2).powi(2)).sum::<f64>();
    let s2 = (var1 + var2) / (n1 + n2 - 2.0).max(1.0);
    let se = (s2 * (1.0 / n1 + 1.0 / n2)).sqrt();
    if se < 1e-12 {
        return 0.0;
    }
    ((m1 - m2) / se).abs()
}

fn best_split(v: &[f64], min_bins: usize) -> (usize, f64) {
    let n = v.len();
    let mut best_i = 0;
    let mut best_t = 0.0_f64;
    for i in min_bins..(n.saturating_sub(min_bins - 1)) {
        let t = t_stat(v, i);
        if t > best_t {
            best_t = t;
            best_i = i;
        }
    }
    (best_i, best_t)
}

fn cbs_recurse(
    v: &[f64],
    offset: usize,
    breakpoints: &mut Vec<usize>,
    t_threshold: f64,
    min_bins: usize,
) {
    if v.len() < 2 * min_bins {
        return;
    }
    let (split, t) = best_split(v, min_bins);
    if t < t_threshold || split == 0 {
        return;
    }
    breakpoints.push(offset + split);
    cbs_recurse(&v[..split], offset, breakpoints, t_threshold, min_bins);
    cbs_recurse(
        &v[split..],
        offset + split,
        breakpoints,
        t_threshold,
        min_bins,
    );
}

/// Default cut length: a run of this many excluded bins splits the segmentation.
///
/// 10 bins is 500 kb at the 50 kb default and 250 kb at 25 kb — long enough to be a
/// real feature of the assembly rather than noise, short enough to catch every
/// centromere and blacklist block. Shorter runs stay inside their segment, as before.
pub const DEFAULT_MIN_GAP_BINS: usize = 10;

pub fn segment(
    bins: &[CorrectedBin],
    t_threshold: f64,
    min_bins: usize,
    min_gap_bins: usize,
) -> Result<Vec<Segment>> {
    // Validate params here so every caller (run/segment/benchmark) is covered.
    // min_bins==0 would underflow `n.saturating_sub(min_bins - 1)` in best_split.
    anyhow::ensure!(min_bins >= 1, "--min-bins must be >= 1 (got {min_bins})");
    anyhow::ensure!(
        t_threshold.is_finite() && t_threshold >= 0.0,
        "--t-threshold must be a finite value >= 0 (got {t_threshold})"
    );

    let mut chroms: Vec<String> = Vec::new();
    for b in bins {
        if chroms
            .last()
            .map(|c: &String| c != &b.chrom)
            .unwrap_or(true)
        {
            chroms.push(b.chrom.clone());
        }
    }

    let mut segments: Vec<Segment> = Vec::new();

    for chrom in &chroms {
        let chrom_bins: Vec<&CorrectedBin> = bins.iter().filter(|b| &b.chrom == chrom).collect();
        if chrom_bins.is_empty() {
            continue;
        }
        let excluded = |b: &CorrectedBin| !b.status.is_usable() || b.log2_ratio <= -5.0;

        // CBS runs over every usable bin on the chromosome, exactly as before, so
        // breakpoints and segment means do not depend on what was masked elsewhere.
        // Masking a centromere must not change the call on the far arm — segmenting
        // each side independently moved ~1.5% of the genome between CN 2 and CN 3 on
        // both test samples, in blocks megabases away from any mask.
        let usable: Vec<&CorrectedBin> = chrom_bins
            .iter()
            .copied()
            .filter(|b| !excluded(b))
            .collect();
        if usable.is_empty() {
            // Nothing to call. The excluded span is still reported below.
            if min_gap_bins > 0 {
                emit_gaps(&chrom_bins, min_gap_bins, chrom, &mut segments);
            }
            continue;
        }
        let values: Vec<f64> = usable.iter().map(|b| b.log2_ratio).collect();
        let mut breakpoints: Vec<usize> = vec![0, usable.len()];
        cbs_recurse(&values, 0, &mut breakpoints, t_threshold, min_bins);
        breakpoints.sort_unstable();
        breakpoints.dedup();

        // Level per usable bin, so the walk below can group by it.
        let mut level = vec![(0usize, 0.0f64); usable.len()];
        for (id, w) in breakpoints.windows(2).enumerate() {
            let m = mean(&values[w[0]..w[1]]);
            for l in level[w[0]..w[1]].iter_mut() {
                *l = (id, m);
            }
        }
        let mut level_of: std::collections::HashMap<(u64, u64), (usize, f64)> =
            std::collections::HashMap::with_capacity(usable.len());
        for (b, l) in usable.iter().zip(level.iter()) {
            level_of.insert((b.start, b.end), *l);
        }

        // Walk every bin in order. A segment ends where its CBS level changes or
        // where a long excluded run cuts it; a short excluded run is absorbed, as
        // before, because the depth floor alone zeroes ~10% of bins and cutting at
        // each would shatter every segment.
        let mut i = 0usize;
        let mut run: Vec<&CorrectedBin> = Vec::new();
        let mut run_level: Option<(usize, f64)> = None;
        fn flush(
            out: &mut Vec<Segment>,
            chrom: &str,
            run: &mut Vec<&CorrectedBin>,
            lvl: &mut Option<(usize, f64)>,
        ) {
            if let (Some((_, m)), false) = (*lvl, run.is_empty()) {
                out.push(Segment {
                    chrom: chrom.to_string(),
                    start: run[0].start,
                    end: run[run.len() - 1].end,
                    log2_ratio: m,
                    num_bins: run.len(),
                    status: CallStatus::Called,
                });
            }
            run.clear();
            *lvl = None;
        }
        while i < chrom_bins.len() {
            let bin = chrom_bins[i];
            if !excluded(bin) {
                let lvl = level_of[&(bin.start, bin.end)];
                if run_level.map(|(id, _)| id) != Some(lvl.0) {
                    flush(&mut segments, chrom, &mut run, &mut run_level);
                    run_level = Some(lvl);
                }
                run.push(bin);
                i += 1;
                continue;
            }
            let start = i;
            while i < chrom_bins.len() && excluded(chrom_bins[i]) {
                i += 1;
            }
            let gap = &chrom_bins[start..i];
            let cut_eligible = gap.iter().filter(|b| cuts_segment(b)).count();
            if min_gap_bins > 0 && cut_eligible >= min_gap_bins {
                flush(&mut segments, chrom, &mut run, &mut run_level);
                emit_gap_rows(gap, chrom, &mut segments);
            }
            // a short run is skipped but does not cut the segment
        }
        flush(&mut segments, chrom, &mut run, &mut run_level);
    }

    Ok(segments)
}

/// Does this excluded bin justify cutting a segment?
///
/// Masked and no-coverage bins do. A depth-floored bin does not: it is excluded from
/// the evidence but absorbed, as in 0.7.2-dev. The floor is sample-relative, so the
/// same --min-bin-depth-fraction removes different regions in a 10M- and a 200M-read
/// library, and cut points that moved with sequencing depth would not be comparable
/// across an atlas.
///
/// `Ok` counts because of where it comes from: a pre-v0.7.3 `cn_bins.tsv` has no
/// status column, so every bin in it reads as `Ok` and a no-coverage bin is only
/// recognisable by its sentinel. In a fresh run a zero-read bin is labelled `Nocov`,
/// so an `Ok` bin never reaches the sentinel and this arm is never taken.
fn cuts_segment(b: &CorrectedBin) -> bool {
    matches!(
        b.status,
        BinStatus::Masked | BinStatus::Nocov | BinStatus::Ok
    )
}

/// Emit a cut region as one row per reason, splitting where the reason changes.
///
/// A blacklist interval often overlaps a genuine assembly gap, and the two are
/// different claims: "you declared this not-evidence" and "there was nothing here".
/// Reporting the union under whichever label happened to win would lose that.
/// Depth-floored stretches get no row — they are absorbed, as in 0.7.2-dev.
fn emit_gap_rows(gap: &[&CorrectedBin], chrom: &str, out: &mut Vec<Segment>) {
    let reason = |b: &CorrectedBin| match b.status {
        BinStatus::Masked => Some(CallStatus::Masked),
        BinStatus::Nocov => Some(CallStatus::Nocov),
        // Ok with the sentinel: a pre-v0.7.3 cn_bins.tsv, which carries no status
        // column. It meant no coverage.
        BinStatus::Ok => Some(CallStatus::Nocov),
        BinStatus::Lowdepth => None,
    };
    let mut i = 0usize;
    while i < gap.len() {
        let r = reason(gap[i]);
        let start = i;
        while i < gap.len() && reason(gap[i]) == r {
            i += 1;
        }
        if let Some(status) = r {
            out.push(Segment {
                chrom: chrom.to_string(),
                start: gap[start].start,
                end: gap[i - 1].end,
                // The sentinel is deliberate: every existing reader treats
                // log2 < -3.5 as uncalled, so an old reader cannot mistake this row
                // for a homozygous deletion.
                log2_ratio: -5.0,
                num_bins: i - start,
                status,
            });
        }
    }
}

/// Report the long excluded runs on a chromosome that has no usable bins at all —
/// an absent chrY, a fully masked contig. Without this they would vanish from the
/// profile rather than being declared.
fn emit_gaps(bins: &[&CorrectedBin], min_gap_bins: usize, chrom: &str, out: &mut Vec<Segment>) {
    let excluded = |b: &CorrectedBin| !b.status.is_usable() || b.log2_ratio <= -5.0;
    let mut i = 0usize;
    while i < bins.len() {
        if !excluded(bins[i]) {
            i += 1;
            continue;
        }
        let start = i;
        while i < bins.len() && excluded(bins[i]) {
            i += 1;
        }
        let gap = &bins[start..i];
        let cut_eligible = gap.iter().filter(|b| cuts_segment(b)).count();
        if cut_eligible >= min_gap_bins {
            emit_gap_rows(gap, chrom, out);
        }
    }
}

/// Segment with a Gaussian HMM instead of CBS.
///
/// This is the HMM's proper home. It used to sit in the GC-correction stage,
/// where it divided each bin by its own state's mean — and since a run of
/// elevated depth *is* an amplification, that removed the copy-number signal it
/// was meant to preserve (8% of the chr5/chr15 amplitude survived on a test ChIP
/// sample). Here the same model does the job it is actually suited to: grouping
/// neighbouring bins into constant-level runs.
///
/// Unlike CBS, which recursively tests for the single best split, the HMM assigns
/// every bin to one of `n_states` levels with sticky transitions, then merges
/// consecutive bins sharing a state. Levels are global, so the same log2 level is
/// labelled consistently across a chromosome; CBS decides each split locally.
///
/// GC correction still happens first — run it after `--gc-method loess`, never
/// instead of it.
pub fn segment_hmm(
    bins: &[CorrectedBin],
    n_states: usize,
    iters: usize,
    self_trans: f64,
) -> Result<Vec<Segment>> {
    anyhow::ensure!(n_states >= 2, "--hmm-states must be >= 2 (got {n_states})");
    anyhow::ensure!(
        (0.0..1.0).contains(&self_trans),
        "--hmm-self-trans must be in [0, 1) (got {self_trans})"
    );

    let mut chroms: Vec<String> = Vec::new();
    for b in bins {
        if chroms
            .last()
            .map(|c: &String| c != &b.chrom)
            .unwrap_or(true)
        {
            chroms.push(b.chrom.clone());
        }
    }

    // Fit once genome-wide so a state means the same log2 level on every
    // chromosome; decode per chromosome so runs never span a boundary.
    let all: Vec<f64> = bins
        .iter()
        .filter(|b| b.log2_ratio > -5.0)
        .map(|b| b.log2_ratio)
        .collect();
    if all.is_empty() {
        return Ok(Vec::new());
    }
    let mut hmm = GaussianHmm::new_with_trans(n_states, &all, self_trans);
    hmm.baum_welch(&all, iters);

    let mut segments: Vec<Segment> = Vec::new();
    for chrom in &chroms {
        let chrom_bins: Vec<&CorrectedBin> = bins
            .iter()
            .filter(|b| &b.chrom == chrom && b.log2_ratio > -5.0)
            .collect();
        if chrom_bins.is_empty() {
            continue;
        }
        let values: Vec<f64> = chrom_bins.iter().map(|b| b.log2_ratio).collect();
        let path = hmm.viterbi(&values);

        let mut i = 0usize;
        while i < path.len() {
            let mut j = i + 1;
            while j < path.len() && path[j] == path[i] {
                j += 1;
            }
            let seg_vals = &values[i..j];
            segments.push(Segment {
                chrom: chrom.clone(),
                start: chrom_bins[i].start,
                end: chrom_bins[j - 1].end,
                // Report the observed mean, not the state mean, so the value
                // reflects the data rather than the model's grid.
                log2_ratio: mean(seg_vals),
                num_bins: seg_vals.len(),
                status: CallStatus::Called,
            });
            i = j;
        }
    }
    Ok(segments)
}

#[cfg(test)]
mod tests {
    /// The HMM belongs at segmentation, not GC correction. Its whole purpose here
    /// is to keep a step in the data as a step — the failure mode we are guarding
    /// against is the one that put it in the wrong stage, where an amplified run
    /// got normalised away.
    #[test]
    fn hmm_segmenter_preserves_a_step() {
        let mut bins = Vec::new();
        for i in 0..80u64 {
            // flat baseline, then a clear +1.0 block, then baseline again
            let v = if (30..55).contains(&i) { 1.0 } else { 0.0 };
            let jitter = ((i % 5) as f64 - 2.0) * 0.02;
            bins.push(CorrectedBin {
                chrom: "chr1".into(),
                start: i * 1000,
                end: i * 1000 + 1000,
                log2_ratio: v + jitter,
                status: BinStatus::Ok,
            });
        }
        let segs = segment_hmm(&bins, 4, 20, 0.999).unwrap();
        assert!(!segs.is_empty(), "no segments produced");
        let hi = segs
            .iter()
            .filter(|s| s.start >= 30_000 && s.end <= 55_000)
            .map(|s| s.log2_ratio)
            .fold(f64::MIN, f64::max);
        let lo = segs
            .iter()
            .filter(|s| s.end <= 30_000)
            .map(|s| s.log2_ratio)
            .fold(f64::MAX, f64::min);
        assert!(
            hi - lo > 0.8,
            "elevated block was flattened: hi={hi:.3} lo={lo:.3}"
        );
    }

    #[test]
    fn hmm_segmenter_rejects_bad_params() {
        let bins = vec![CorrectedBin {
            chrom: "chr1".into(),
            start: 0,
            end: 100,
            log2_ratio: 0.0,
            status: BinStatus::Ok,
        }];
        assert!(
            segment_hmm(&bins, 1, 10, 0.9).is_err(),
            "n_states=1 must error"
        );
        assert!(
            segment_hmm(&bins, 4, 10, 1.0).is_err(),
            "self_trans=1.0 must error"
        );
    }

    /// Segments must never span a chromosome boundary.
    #[test]
    fn hmm_segmenter_does_not_cross_chromosomes() {
        let mut bins = Vec::new();
        for (c, off) in [("chr1", 0u64), ("chr2", 0u64)] {
            for i in 0..30u64 {
                bins.push(CorrectedBin {
                    chrom: c.into(),
                    start: off + i * 1000,
                    end: off + i * 1000 + 1000,
                    log2_ratio: 0.0,
                    status: BinStatus::Ok,
                });
            }
        }
        let segs = segment_hmm(&bins, 3, 10, 0.999).unwrap();
        assert!(segs.iter().any(|s| s.chrom == "chr1"));
        assert!(segs.iter().any(|s| s.chrom == "chr2"));
    }

    use super::*;

    fn make_bins(values: &[f64]) -> Vec<CorrectedBin> {
        values
            .iter()
            .enumerate()
            .map(|(i, &log2_ratio)| CorrectedBin {
                chrom: "chr1".to_string(),
                start: (i as u64) * 50,
                end: ((i as u64) + 1) * 50,
                log2_ratio,
                status: BinStatus::Ok,
            })
            .collect()
    }

    #[test]
    fn flat_signal_stays_as_one_segment() {
        let bins = make_bins(&[0.0; 12]);
        let segments = segment(
            &bins,
            DEFAULT_T_THRESHOLD,
            DEFAULT_MIN_BINS,
            DEFAULT_MIN_GAP_BINS,
        )
        .unwrap();

        assert_eq!(segments.len(), 1);
        assert_eq!(segments[0].start, 0);
        assert_eq!(segments[0].end, 600);
        assert_eq!(segments[0].num_bins, 12);
    }

    #[test]
    fn strong_shift_creates_two_segments() {
        let mut values = vec![0.0; 6];
        values.extend(vec![2.0; 6]);
        let bins = make_bins(&values);
        let segments = segment(
            &bins,
            DEFAULT_T_THRESHOLD,
            DEFAULT_MIN_BINS,
            DEFAULT_MIN_GAP_BINS,
        )
        .unwrap();

        assert_eq!(segments.len(), 2);
        assert_eq!(segments[0].start, 0);
        assert!(segments[0].end >= 250 && segments[0].end <= 300);
        assert_eq!(segments[1].start, segments[0].end);
        assert_eq!(segments[1].end, 600);
        assert!(segments[0].log2_ratio < segments[1].log2_ratio);
    }

    #[test]
    fn higher_threshold_prevents_weak_split() {
        // A mild shift (t < 4.0) that would split at default t=3.0 but not at t=4.0
        let mut values = vec![0.0f64; 8];
        values.extend(vec![0.3f64; 8]); // small shift
        let bins = make_bins(&values);

        let segs_default = segment(
            &bins,
            DEFAULT_T_THRESHOLD,
            DEFAULT_MIN_BINS,
            DEFAULT_MIN_GAP_BINS,
        )
        .unwrap();
        let segs_strict = segment(&bins, 4.0, DEFAULT_MIN_BINS, DEFAULT_MIN_GAP_BINS).unwrap();
        // At default t=3.0 we may or may not split; at t=4.0 the shift should stay unsplit
        assert!(
            segs_strict.len() <= segs_default.len(),
            "Stricter threshold must produce ≤ segments"
        );
    }
}
