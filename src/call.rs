/// Step 4 – Assign discrete CN states to segments.
///
/// Default thresholds (diploid baseline = log2(1) = 0):
///
///   log2_ratio < -1.10  → CN 0  (homozygous deletion)
///   log2_ratio < -0.40  → CN 1  (heterozygous deletion)
///   log2_ratio ≤  0.30  → CN 2  (neutral / diploid)
///   log2_ratio ≤  0.85  → CN 3  (single copy gain)
///   log2_ratio ≤  1.30  → CN 4  (two-copy gain)
///   log2_ratio >  1.30  → CN 5+ (high-level amplification, capped at 5)
///
/// These are the CNVkit defaults, reasonable starting point.
use anyhow::Result;

use crate::io::{CnCall, Segment};

fn log2_to_cn(log2_ratio: f64) -> i32 {
    if log2_ratio < -1.10 {
        0
    } else if log2_ratio < -0.40 {
        1
    } else if log2_ratio <= 0.30 {
        2
    } else if log2_ratio <= 0.85 {
        3
    } else if log2_ratio <= 1.30 {
        4
    } else {
        5
    }
}

pub fn call_cn(segments: &[Segment]) -> Result<Vec<CnCall>> {
    let calls = segments
        .iter()
        .map(|s| CnCall {
            chrom: s.chrom.clone(),
            start: s.start,
            end: s.end,
            log2_ratio: (s.log2_ratio * 1000.0).round() / 1000.0,
            cn_state: log2_to_cn(s.log2_ratio),
        })
        .collect();
    Ok(calls)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn segment(log2_ratio: f64) -> Segment {
        Segment {
            chrom: "chr1".to_string(),
            start: 0,
            end: 50_000,
            log2_ratio,
            num_bins: 1,
        }
    }

    #[test]
    fn cn_thresholds_follow_expected_boundaries() {
        assert_eq!(log2_to_cn(-1.11), 0);
        assert_eq!(log2_to_cn(-1.10), 1);
        assert_eq!(log2_to_cn(-0.41), 1);
        assert_eq!(log2_to_cn(-0.40), 2);
        assert_eq!(log2_to_cn(0.30), 2);
        assert_eq!(log2_to_cn(0.31), 3);
        assert_eq!(log2_to_cn(0.85), 3);
        assert_eq!(log2_to_cn(0.86), 4);
        assert_eq!(log2_to_cn(1.30), 4);
        assert_eq!(log2_to_cn(1.31), 5);
    }

    #[test]
    fn call_cn_rounds_log2_ratio_to_three_decimals() {
        let calls = call_cn(&[segment(0.12349)]).unwrap();
        assert_eq!(calls[0].log2_ratio, 0.123);
        assert_eq!(calls[0].cn_state, 2);
    }
}
